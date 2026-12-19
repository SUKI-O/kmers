"""Run the strict syncmer/minimizer/super-mer/CQF pipeline for one BAM."""
import argparse
import csv
import subprocess
import re
import json
import pickle
import sys
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from uuid import uuid4

from bin_syncmers import bin_bam, retain_bins
from pipeline_workers import peak_rss_mib
from process_cqf import process_cqf_bins


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--bam', type=Path)
    inputs.add_argument('--samples-csv', type=Path)
    parser.add_argument('--bam-dir', type=Path, default=Path('bams'))
    parser.add_argument('--bam-suffix', default='.hg38.RG.bam')
    parser.add_argument('--sample-id-column', default='sdfsd')
    parser.add_argument('--sample-index', type=int)
    parser.add_argument('--max-samples', type=int)
    parser.add_argument('--sample-id')
    parser.add_argument('--keep-bins', action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument('--output-dir', type=Path, default=None)
    parser.add_argument('--k', type=int, default=21)
    parser.add_argument('--s', type=int, default=11)
    parser.add_argument('--m', type=int, default=9)
    parser.add_argument('--q', type=int, default=20)
    parser.add_argument('--prefix-bits', type=int, default=6)
    parser.add_argument('--batch-size', type=int, default=100_000,
                        help='syncmer batch size used by the independent BAM validator')
    parser.add_argument('--read-batch-size', type=int, default=25_000,
                        help='maximum whole alignments in one binning task')
    parser.add_argument('--bam-threads', type=int, default=4,
                        help='threads used by htslib for BAM decompression')
    parser.add_argument('--bin-workers', type=int, default=1)
    parser.add_argument(
        '--bin-worker-max-tasks',
        type=int,
        default=50,
        help='recycle binning workers after this many batches each (0 disables recycling)',
    )
    parser.add_argument('--cqf-workers', type=int, default=1)
    parser.add_argument('--scratch-dir', type=Path,
                        help='existing directory for temporary bin shards (default: run directory)')
    parser.add_argument('--min-mapq', type=int, default=0)
    parser.add_argument('--skip-duplicates', action='store_true')
    parser.add_argument(
        '--require-contiguous-mapping',
        action=argparse.BooleanOptionalAction,
        default=True,
        help='exclude k-mers crossing alignment gaps/indels; disable to avoid reference-position lists',
    )
    args = parser.parse_args()
    if not (1 <= args.s <= args.k <= 31 and 1 <= args.m <= args.k):
        parser.error('Require 1 <= s,m <= k <= 31')
    if not (1 <= args.prefix_bits <= 2 * args.m and 1 <= args.q < 64
            and args.batch_size > 0 and 0 <= args.min_mapq <= 255):
        parser.error('Invalid prefix-bits, q, batch-size or min-mapq')
    if min(args.read_batch_size, args.bam_threads,
           args.bin_workers, args.cqf_workers) < 1:
        parser.error('read-batch-size and thread/worker counts must be positive')
    if args.bin_worker_max_tasks < 0:
        parser.error('bin-worker-max-tasks must be nonnegative')
    if args.scratch_dir is not None and not args.scratch_dir.is_dir():
        parser.error(f'Scratch directory not found: {args.scratch_dir}')
    if args.samples_csv:
        run_samples(args, parser)
        return
    if not args.bam.is_file():
        parser.error(f'BAM not found: {args.bam}')
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    run_dir = args.output_dir or Path('results') / f'{args.bam.stem}_{stamp}_{uuid4().hex[:8]}'
    run_dir.mkdir(parents=True, exist_ok=False)
    bin_dir = run_dir / 'bins'
    output_path = run_dir / 'kmer_counts.pkl'
    metrics = {
        'status': 'running', 'sample_id': args.sample_id or args.bam.stem, 'bam': str(args.bam.resolve()),
        'input_bytes': args.bam.stat().st_size,
        'k': args.k, 's': args.s, 'm': args.m, 'q': args.q,
        'prefix_bits': args.prefix_bits, 'max_gap': 0,
        'batch_size': args.batch_size, 'min_mapq': args.min_mapq,
        'read_batch_size': args.read_batch_size, 'bam_threads': args.bam_threads,
        'bin_workers': args.bin_workers,
        'bin_worker_max_tasks': args.bin_worker_max_tasks,
        'cqf_workers': args.cqf_workers, 'peak_binning_process_rss_mib': 0.0,
        'skip_duplicates': args.skip_duplicates,
        'require_contiguous_mapping': args.require_contiguous_mapping,
        'selected_syncmers': 0,
    }
    start = perf_counter()
    print(f'Run directory: {run_dir}', flush=True)
    try:
        with TemporaryDirectory(prefix='bin-shards-', dir=args.scratch_dir or run_dir) as scratch:
            stage = perf_counter()
            shards = bin_bam(
                args.bam, Path(scratch), k=args.k, s=args.s, m=args.m,
                prefix_bits=args.prefix_bits, min_mapq=args.min_mapq,
                skip_duplicates=args.skip_duplicates, workers=args.bin_workers,
                read_batch_size=args.read_batch_size,
                worker_max_tasks=args.bin_worker_max_tasks or None,
                bam_threads=args.bam_threads,
                require_contiguous_mapping=args.require_contiguous_mapping,
                metrics=metrics,
            )
            metrics['preprocessing_and_binning_seconds'] = perf_counter() - stage
            metrics['peak_rss_after_binning_mib'] = peak_rss_mib()
            metrics['nonempty_bins'] = len(shards)
            metrics['bin_bytes'] = sum(path.stat().st_size for paths in shards.values() for path in paths)

            stage = perf_counter()
            counts = process_cqf_bins(
                bin_shards=shards, k=args.k, q=args.q, metrics=metrics,
                integer_keys=True, cqf_dir=run_dir / 'cqf', workers=args.cqf_workers,
            )
            metrics['cqf_seconds'] = perf_counter() - stage
            metrics['peak_rss_after_cqf_mib'] = peak_rss_mib()
            if args.keep_bins:
                stage = perf_counter()
                retain_bins(shards, bin_dir)
                metrics['bin_retention_seconds'] = perf_counter() - stage
        metrics['supermer_reduction_pct'] = 100 * (1 - metrics['total_supermers'] / metrics['selected_syncmers']) if metrics['selected_syncmers'] else 0.0
        metrics['distinct_kmers'] = len(counts)
        metrics['recovered_occurrences'] = sum(counts.values())
        if metrics['recovered_occurrences'] != metrics['selected_syncmers']:
            raise ValueError('End-to-end occurrence-count mismatch')
        stage = perf_counter()
        integer_counts = dict(counts)
        del counts
        with output_path.open('xb') as f:
            pickle.dump(integer_counts, f, protocol=pickle.HIGHEST_PROTOCOL)
        metrics['serialization_seconds'] = perf_counter() - stage
        metrics['output_bytes'] = output_path.stat().st_size
        metrics['bins_retained'] = args.keep_bins
        metrics['status'] = 'success'
        print(f'Final counts saved: {output_path}', flush=True)
    except BaseException as exc:
        metrics['status'] = 'failed'
        metrics['error'] = f'{type(exc).__name__}: {exc}'
        raise
    finally:
        metrics['total_seconds'] = perf_counter() - start
        metrics['peak_rss_mib'] = peak_rss_mib()
        metrics['peak_rss_scope'] = 'parent process only; stage process peaks are not aggregate job RSS'
        with (run_dir / 'metrics.json').open('x') as f:
            json.dump(metrics, f, indent=2)
        print(json.dumps(metrics, indent=2), flush=True)



def run_samples(args, parser):
    """Run each CSV row in a fresh process for independent peak RSS."""
    with args.samples_csv.open(newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        if args.sample_id_column not in (reader.fieldnames or []):
            parser.error(f'Missing CSV column: {args.sample_id_column}')
        samples = []
        seen = set()
        for row in reader:
            sid = (row.get(args.sample_id_column) or '').strip().replace('_comb.', '.')
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', sid):
                parser.error(f'Invalid sample ID at CSV line {reader.line_num}')
            if sid in seen:
                parser.error(f'Duplicate normalized sample ID: {sid}')
            seen.add(sid)
            samples.append((sid, args.bam_dir / (sid + args.bam_suffix)))
    if args.sample_index is not None:
        if not 0 <= args.sample_index < len(samples):
            parser.error('sample-index outside CSV row range (zero-based)')
        samples = [samples[args.sample_index]]
    if args.max_samples is not None:
        if args.max_samples < 1:
            parser.error('max-samples must be positive')
        samples = samples[:args.max_samples]
    if not samples:
        parser.error('No samples selected')
    for sid, bam in samples:
        if not bam.is_file():
            parser.error(f'BAM not found for {sid}: {bam}')
    root = args.output_dir or Path('results') / f'combined_{uuid4().hex[:8]}'
    root.mkdir(parents=True, exist_ok=True)
    for sid, _ in samples:
        if (root / sid).exists():
            parser.error(f'Sample output already exists: {root / sid}')
    failed = False
    for sid, bam in samples:
        cmd = [sys.executable, '-u', str(Path(__file__).resolve()), '--bam', str(bam),
               '--sample-id', sid, '--output-dir', str(root / sid)]
        for name in ('k', 's', 'm', 'q', 'prefix_bits', 'batch_size', 'min_mapq',
                     'read_batch_size', 'bam_threads', 'bin_workers',
                     'bin_worker_max_tasks',
                     'cqf_workers', 'scratch_dir'):
            if getattr(args, name) is None:
                continue
            cmd.extend(['--' + name.replace('_', '-'), str(getattr(args, name))])
        if args.skip_duplicates:
            cmd.append('--skip-duplicates')
        if not args.require_contiguous_mapping:
            cmd.append('--no-require-contiguous-mapping')
        if not args.keep_bins:
            cmd.append('--no-keep-bins')
        result = subprocess.run(cmd)
        if result.returncode:
            failed = True
            print(f'Sample {sid} failed (exit {result.returncode})', file=sys.stderr)
    if failed:
        raise SystemExit(1)

if __name__ == '__main__':
    main()
