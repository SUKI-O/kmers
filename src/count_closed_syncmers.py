"""Stream closed syncmers from one BAM and time selection. Optionally save keys."""
import argparse
from array import array
from contextlib import nullcontext
from pathlib import Path
import pickle
import sys
from time import perf_counter

DEFAULT_BAM = Path(__file__).resolve().parents[2] / 'bams/S0515.530.hg38.RG.bam'
PROGRESS_INTERVAL = 1_000_000


def report(stage, accepted, selected, start):
    elapsed = perf_counter() - start
    print(f'{stage} | accepted reads={accepted:,} | selected k-mers={selected:,} '
          f'| elapsed={elapsed:,.3f} s ({elapsed / 60:.2f} min)', flush=True)


def write_keys(keys, output):
    if sys.byteorder == 'big':
        keys.byteswap()
    keys.tofile(output)
    del keys[:]


def count_reads(reads, k, s, start, output=None, *, index=None):
    from stream_canonical_kmers import iter_closed_syncmers

    accepted = selected = 0
    keys = array('Q')
    for read in reads:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        if not seq or len(seq) < k:
            continue
        accepted += 1
        positions = read.get_reference_positions(full_length=True)
        records = iter_closed_syncmers(seq.upper(), k, s, positions)
        if index is not None:
            for _, key, _ in records:
                index[key] = index.get(key, 0) + 1
                selected += 1
        elif output is None:
            selected += sum(1 for _ in records)
        else:
            before = len(keys)
            keys.extend(key for _, key, _ in records)
            selected += len(keys) - before
            if len(keys) >= 1_000_000:
                write_keys(keys, output)
        if accepted % PROGRESS_INTERVAL == 0:
            report('Progress', accepted, selected, start)
    if keys:
        write_keys(keys, output)
    return accepted, selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bam', type=Path, default=DEFAULT_BAM)
    parser.add_argument('--k', type=int, default=21)
    parser.add_argument('--s', type=int, default=11)
    parser.add_argument('--output', type=Path,
                        help='New .pkl file for encoded key counts or .bin for raw uint64 occurrences')
    args = parser.parse_args()
    if not 1 <= args.s <= args.k <= 32:
        parser.error('Require 1 <= s <= k <= 32')
    if not args.bam.is_file():
        parser.error(f'BAM not found: {args.bam}')
    import pysam

    print(f'BAM={args.bam} | k={args.k} | s={args.s} | output={args.output or "count only"}',
          flush=True)
    index = {} if args.output and args.output.suffix.lower() == '.pkl' else None
    start = perf_counter()
    with pysam.AlignmentFile(str(args.bam), 'rb') as bam:
        with (args.output.open('xb') if args.output else nullcontext()) as output:
            accepted, selected = count_reads(
                bam.fetch(until_eof=True), args.k, args.s, start,
                output if index is None else None, index=index)
            if index is not None:
                print(f'Saving {len(index):,} distinct k-mers to {args.output}', flush=True)
                pickle.dump(index, output, protocol=pickle.HIGHEST_PROTOCOL)
    report('Finished', accepted, selected, start)


if __name__ == '__main__':
    main()
