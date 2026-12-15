"""Build independent canonical and closed-syncmer indexes for one pair member."""
import argparse
from contextlib import contextmanager
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from analyze_pair import METHODS, PAIR, ROOT, stage

DEFAULT_ROOT = ROOT / 'results/pair_split'


def add_storage_options(parser):
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT,
                        help='Shared parent for healthy, cancer and merged outputs')
    parser.add_argument('--scratch', type=Path)
    parser.add_argument('--memory-limit', default='4GB')
    parser.add_argument('--threads', type=int, default=4)


@contextmanager
def workspace(args, name):
    """Publish only complete directories. Each job has private scratch space."""
    import duckdb

    root = args.root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    target = root / name
    if target.exists():
        raise FileExistsError(f'{target} already exists. Choose a new --root.')
    scratch = args.scratch or root
    scratch.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root, prefix=f'.{name}-') as tmp:
        out = Path(tmp)
        with TemporaryDirectory(dir=scratch, prefix=f'{name}-') as temp:
            work = Path(temp)
            with duckdb.connect(config={'threads': args.threads, 'memory_limit': args.memory_limit,
                                        'temp_directory': str(work / 'spill'),
                                        'preserve_insertion_order': False}) as con:
                yield out, work, con
        out.rename(target)
    print(f'Saved to {target}', flush=True)


def validate_sample(labels, group):
    sample, status = PAIR[group]
    with labels.open(encoding='utf-8-sig', newline='') as stream:
        rows = [r for r in csv.DictReader(stream)
                if (r.get('sample_name') or r.get('sdfsd') or '').strip().removesuffix('_comb') == sample]
    if len(rows) != 1 or rows[0]['Cancer_Status'].strip().lower() != status:
        raise ValueError(f'Expected one {status} row for {sample}')
    patient = rows[0]['Patient'].strip().casefold()
    if not patient:
        raise ValueError(f'Missing Patient for {sample}')
    return patient


def write_index(con, source, dest, expected):
    if expected:
        con.read_parquet(str(source / '*.parquet')).create_view('partials', replace=True)
        query = 'SELECT encoded_kmer, SUM(n)::UBIGINT AS count FROM partials GROUP BY encoded_kmer'
    else:
        query = 'SELECT 0::UBIGINT AS encoded_kmer, 0::UBIGINT AS count WHERE false'
    con.sql(query).write_parquet(str(dest), compression='zstd')
    distinct, total = con.execute(
        'SELECT count(*), coalesce(sum(count), 0) FROM read_parquet(?)', [str(dest)]
    ).fetchone()
    if total != expected:
        raise ValueError(f'{dest.name}: expected {expected} occurrences, found {total}')
    print(f'{dest.name}: {distinct:,} distinct keys', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_storage_options(parser)
    parser.add_argument('--group', required=True, choices=PAIR)
    parser.add_argument('--labels', type=Path, default=ROOT.parent / 'data/sample_labels.csv')
    parser.add_argument('--bam-dir', type=Path, default=ROOT.parent / 'bams')
    parser.add_argument('--bam', type=Path, help='Override the selected BAM path')
    parser.add_argument('--k', type=int, default=21)
    parser.add_argument('--s', type=int, default=11)
    parser.add_argument('--batch-size', type=int, default=1_000_000)
    args = parser.parse_args()
    if not 1 <= args.s <= args.k <= 32 or min(args.threads, args.batch_size) < 1:
        parser.error('Require 1 <= s <= k <= 32 and positive threads and batch size')
    group = args.group
    sample = PAIR[group][0]
    patient = validate_sample(args.labels, group)
    path = (args.bam or args.bam_dir / f'{sample}.hg38.RG.bam').resolve()
    if not path.is_file():
        parser.error(f'Missing BAM: {path}')
    import pysam

    with workspace(args, group) as (out, work, con):
        for method in METHODS:
            (work / method).mkdir()
        print(f'Processing {group} {path}', flush=True)
        with pysam.AlignmentFile(str(path), 'rb') as bam:
            stats = stage(bam, group, work, args)
        for method in METHODS:
            write_index(con, work / method, out / f'{method}_counts.parquet',
                        stats['occurrences'][method])
        stats.update(sample_id=sample, bam=str(path))
        manifest = dict(group=group, patient=patient, sample=stats, status='complete',
                        settings=dict(k=args.k, s=args.s, contiguous_mapping=True,
                                      min_mapq=0, skip_duplicates=False))
        (out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    main()
