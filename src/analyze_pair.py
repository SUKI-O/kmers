"""Build two paired count matrices, then run the standalone table generator."""
import argparse
from array import array
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from pair_statistics import METHODS, generate_tables

ROOT = Path(__file__).resolve().parents[1]
PAIR = {'healthy': ('S0516.564', 'healthy control'), 'cancer': ('S0470.548', 'colon')}


def validate_labels(path):
    patients = set()
    with path.open(encoding='utf-8-sig', newline='') as stream:
        rows = list(csv.DictReader(stream))
    for sample, status in PAIR.values():
        matches = [r for r in rows if (r.get('sample_name') or r.get('sdfsd') or '')
                   .strip().removesuffix('_comb') == sample]
        if len(matches) != 1:
            raise ValueError(f'Expected one row for {sample}, found {len(matches)}')
        row = matches[0]
        if row['Cancer_Status'].strip().lower() != status:
            raise ValueError(f'Unexpected Cancer_Status for {sample}')
        patient = row['Patient'].strip().casefold()
        if not patient or patient in patients:
            raise ValueError('Expected two distinct nonempty patient IDs')
        patients.add(patient)


PROGRESS_INTERVAL = 1_000_000


def extract(bam, args, emit, canonical, syncmers, report):
    accepted = 0
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        if not seq or len(seq) < args.k:
            continue
        seq = seq.upper()
        positions = read.get_reference_positions(full_length=True)
        accepted += 1
        for method, records in zip(METHODS, (canonical(seq, args.k, positions),
                                            syncmers(seq, args.k, args.s, positions))):
            for _, key, _ in records:
                emit(method, key)
        if accepted % PROGRESS_INTERVAL == 0:
            report(accepted)
    if not accepted or accepted % PROGRESS_INTERVAL:
        report(accepted)
    return accepted


def stage(bam, group, work, args):
    import numpy as np
    import pyarrow as pa
    import pyarrow.parquet as pq
    from stream_canonical_kmers import iter_canonical_kmers, iter_closed_syncmers

    buffers = {m: array('Q') for m in METHODS}
    totals = dict.fromkeys(METHODS, 0)

    def flush(method):
        buf = buffers[method]
        if not buf:
            return
        keys, counts = np.unique(np.frombuffer(buf, dtype=np.uint64), return_counts=True)
        table = pa.table({'encoded_kmer': keys, 'n': counts,
                          'is_healthy': np.full(len(keys), group == 'healthy')})
        pq.write_table(table, work / method / f'{group}_{totals[method]}.parquet',
                       compression='zstd')
        totals[method] += len(buf)
        buffers[method] = array('Q')

    def emit(method, key):
        buffers[method].append(key)
        if len(buffers[method]) >= args.batch_size:
            flush(method)

    def report(accepted):
        counts = ', '.join(f'{m}={totals[m] + len(buffers[m]):,}' for m in METHODS)
        print(f'[{group}] {accepted:,} accepted reads | cumulative occurrences | {counts}',
              flush=True)

    reads = extract(bam, args, emit, iter_canonical_kmers, iter_closed_syncmers, report)
    for method in METHODS:
        flush(method)
    return {'accepted_reads': reads, 'occurrences': totals}


def reduce_matrix(con, source, destination, partitions):
    # Partition both samples together. Only one bucket's groups are live at a time.
    import pyarrow as pa
    import pyarrow.parquet as pq

    schema = pa.schema([(name, pa.uint64()) for name in
                        ('encoded_kmer', 'healthy_count', 'cancer_count')])
    with pq.ParquetWriter(destination, schema, compression='zstd') as writer:
        if not any(source.glob('*.parquet')):
            return
        parts = source / 'parts'
        con.read_parquet(str(source / '*.parquet')).create_view('partial_counts', replace=True)
        quoted = str(parts).replace("'", "''")
        con.execute(f"""COPY (
            SELECT *, hash(encoded_kmer) % {partitions} AS bucket FROM partial_counts
        ) TO '{quoted}' (FORMAT PARQUET, PARTITION_BY (bucket), COMPRESSION ZSTD)""")
        con.execute('DROP VIEW partial_counts')
        for path in source.glob('*.parquet'):
            path.unlink()
        for bucket in sorted(parts.glob('bucket=*')):
            reader = con.execute("""
                SELECT encoded_kmer,
                    CAST(sum(CASE WHEN is_healthy THEN n ELSE 0 END) AS UBIGINT) AS healthy_count,
                    CAST(sum(CASE WHEN is_healthy THEN 0 ELSE n END) AS UBIGINT) AS cancer_count
                FROM read_parquet(?) GROUP BY encoded_kmer
            """, [str(bucket / '*.parquet')]).fetch_record_batch(250_000)
            for batch in reader:
                writer.write_batch(batch)
            for path in bucket.glob('*.parquet'):
                path.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--labels', type=Path, default=ROOT.parent / 'data/sample_labels.csv')
    parser.add_argument('--bam-dir', type=Path, default=ROOT.parent / 'bams')
    parser.add_argument('--suffix', default='.hg38.RG.bam')
    for group in PAIR:
        parser.add_argument(f'--{group}-bam', type=Path)
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'results/pair')
    parser.add_argument('--scratch', type=Path)
    parser.add_argument('--k', type=int, default=21)
    parser.add_argument('--s', type=int, default=11)
    parser.add_argument('--batch-size', type=int, default=1_000_000)
    parser.add_argument('--partitions', type=int, default=64)
    parser.add_argument('--memory-limit', default='4GB')
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--min-count', type=int, default=1)
    args = parser.parse_args()
    if not 1 <= args.s <= args.k <= 32 or min(args.batch_size, args.partitions, args.threads, args.min_count) < 1:
        parser.error('Require 1 <= s <= k <= 32 and positive batch size, partitions and threads')
    validate_labels(args.labels)
    paths = {g: (getattr(args, g + '_bam') or args.bam_dir / (sample + args.suffix)).resolve()
             for g, (sample, _) in PAIR.items()}
    if paths['healthy'].samefile(paths['cancer']):
        parser.error('BAM files must be distinct')
    import duckdb
    import pysam
    import pyarrow.parquet as pq
    import shutil

    for path in paths.values():
        with pysam.AlignmentFile(str(path), 'rb'):
            pass
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    scratch = args.scratch or out
    scratch.mkdir(parents=True, exist_ok=True)
    print(f'Scratch space available: {shutil.disk_usage(scratch).free / 2**30:.1f} GiB')
    manifest = {'k': args.k, 's': args.s, 'samples': {}, 'contiguous_mapping': True,
                'min_mapq': 0, 'skip_duplicates': False, 'status': 'building'}
    manifest_path = out / 'manifest.json'
    with TemporaryDirectory(dir=scratch) as temp, duckdb.connect() as con:
        work = Path(temp)
        con.execute('SET memory_limit = ?', [args.memory_limit])
        con.execute('SET threads = ?', [args.threads])
        con.execute('SET temp_directory = ?', [str(work / 'spill')])
        con.execute('SET preserve_insertion_order = false')
        for method in METHODS:
            (work / method).mkdir()
            (out / method).mkdir()
        for group, path in paths.items():
            print(f'Processing {group} {path}', flush=True)
            with pysam.AlignmentFile(str(path), 'rb') as bam:
                stats = stage(bam, group, work, args)
            manifest['samples'][group] = dict(stats, sample_id=PAIR[group][0], bam=str(path))
            manifest_path.write_text(json.dumps(manifest, indent=2))
        for method in METHODS:
            print(f'Reducing {method}', flush=True)
            dest = out / method / 'counts.parquet'
            reduce_matrix(con, work / method, dest, args.partitions)
            print(f'{pq.ParquetFile(dest).metadata.num_rows:,} distinct keys')
    manifest['status'] = 'matrices_ready'
    manifest_path.write_text(json.dumps(manifest, indent=2))
    generate_tables(out, min_count=args.min_count, workers=min(2, args.threads))
    print(out / 'comparison.csv')


if __name__ == '__main__':
    main()
