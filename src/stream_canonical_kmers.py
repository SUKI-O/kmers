#!/usr/bin/env python3
"""Stream batches of preprocessed canonical k-mers from one (or more) BAM files.

Pipeline: 
    BAM files -> stream reads -> generate k-mers -> canonicalize -> filter -> yield batches

Output is a stream of lists of canonical k-mers, which can be consumed by the syncmer module.
"""

from __future__ import annotations

import argparse
from bisect import bisect_right
from functools import lru_cache
from pathlib import Path
from typing import Iterable, Iterator, List, Sequence, Union

import pysam

# ENCODE_BLACKLIST_FILE = Path(__file__).parent.parent / "data" / "encBlacklist.bb"
ENCODE_BLACKLIST_FILE = Path(__file__).parent.parent / "data" / "hg38.blacklist.v2.bed"
GRC_EXCLUDE_FILE = Path(__file__).parent.parent / "data" / "grcExclusions.bb"
_RC_TABLE = str.maketrans("ACGT", "TGCA")
_BASE_BITS = {"A": 0, "C": 1, "G": 2, "T": 3}


def reverse_complement(seq: str) -> str:
    """Return reverse complement of an uppercase DNA sequence."""
    return seq.translate(_RC_TABLE)[::-1]


def canonical_kmer(kmer: str) -> str:
    """Return lexicographically smaller of k-mer and reverse complement."""
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def load_bam_paths(path_file: Union[str, Path]) -> List[str]:
    """Load one BAM path per line, ignoring blank lines and # comments."""
    with open(path_file, "r") as fh:
        return [
            line.strip()
            for line in fh
            if line.strip() and not line.lstrip().startswith("#")
        ]


def _is_contiguous_reference_kmer(reference_positions: Sequence[int | None]) -> bool:
    """True when all k query bases map contiguously on the reference, i.e. no gaps or indels."""
    if any(pos is None for pos in reference_positions):
        return False

    return all(
        abs(b - a) == 1
        for a, b in zip(reference_positions, reference_positions[1:])
    )

@lru_cache(maxsize=None)
def _encode_blacklist_intervals(reference_name: str) -> tuple[tuple[int, ...], tuple[int, ...]]:
    if ENCODE_BLACKLIST_FILE.suffix.lower() == ".bed":
        intervals = []
        with ENCODE_BLACKLIST_FILE.open("r") as blacklist:
            for line in blacklist:
                if not line.strip() or line.lstrip().startswith(("#", "track", "browser")):
                    continue
                fields = line.split()
                if len(fields) < 3 or fields[0] != reference_name:
                    continue
                try:
                    intervals.append((int(fields[1]), int(fields[2])))
                except ValueError:
                    continue
        intervals.sort()
    else:
        try:
            import pyBigWig
        except ImportError as exc:
            raise RuntimeError("pyBigWig is required to read the ENCODE blacklist") from exc

        with pyBigWig.open(str(ENCODE_BLACKLIST_FILE)) as blacklist:
            intervals = blacklist.entries(reference_name) or ()

    merged: list[list[int]] = []
    for start, end, *_ in intervals:
        if merged and start <= merged[-1][1]:
            if end > merged[-1][1]:
                merged[-1][1] = end
        else:
            merged.append([start, end])

    return tuple(interval[0] for interval in merged), tuple(
        interval[1] for interval in merged
    )


def _is_ENCODE_blacklisted(
    reference_positions: Sequence[int | None], reference_name: str | None = None
) -> bool:
    """True when any k query bases map to the ENCODE blacklist regions.
    ENCODE blacklist regions may be provided as a BED or BigWig file.
    """
    if reference_name is None or not reference_positions:
        return False

    starts, ends = _encode_blacklist_intervals(reference_name)
    for position in reference_positions:
        if position is None:
            continue
        interval_index = bisect_right(starts, position) - 1
        if interval_index >= 0 and position < ends[interval_index]:
            return True
    return False

@lru_cache(maxsize=1)
def _grc_excluded_intervals() -> tuple[tuple[int, ...], tuple[int, ...]]:
    try:
        import pyBigWig
    except ImportError as exc:
        raise RuntimeError("pyBigWig is required to read the GRC exclusions") from exc

    with pyBigWig.open(str(GRC_EXCLUDE_FILE)) as exclusions:
        intervals = sorted(
            (start, end)
            for reference_name in exclusions.chroms()
            for start, end, *_ in (exclusions.intervals(reference_name) or ())
        )

    merged: list[list[int]] = []
    for start, end in intervals:
        if merged and start <= merged[-1][1]:
            if end > merged[-1][1]:
                merged[-1][1] = end
        else:
            merged.append([start, end])

    return tuple(interval[0] for interval in merged), tuple(
        interval[1] for interval in merged
    )


def _is_GRC_excluded(reference_positions: Sequence[int | None]) -> bool:
    """True when any k query bases map to the GRC excluded regions.
    GRC excluded regions are defined in the GRC_exclusions.bb file.
    """
    if not reference_positions:
        return False

    starts, ends = _grc_excluded_intervals()
    for position in reference_positions:
        if position is None:
            continue
        interval_index = bisect_right(starts, position) - 1
        if interval_index >= 0 and position < ends[interval_index]:
            return True
    return False

def stream_canonical_kmer_batches(
    bam_paths: Iterable[Union[str, Path]],
    k: int = 21,
    batch_size: int = 1_000_000,
    min_mapq: int = 0,
    skip_duplicates: bool = False,
    require_contiguous_mapping: bool = True,
    remove_ENCODE_blacklist: bool = False,
    remove_GRC_excluded: bool = False,
    progress_every_reads: int = 5_000_000,
) -> Iterator[List[int]]:
    """Yield batches of 2-bit canonical k-mer integers from BAM files.

    A, C, G, and T map to 0, 1, 2, and 3, with the first base in
    the highest pair of bits. Keep k to recover leading A bases.

    Parameters
    ----------
    bam_paths
        Iterable of BAM file path(s).
    k
        k-mer length.
    batch_size
        Number of canonical k-mers yielded per batch.  This bounds the main
        output-buffer memory rather than batching by reads.
    min_mapq
        Minimum mapping quality for a read to be processed.
    skip_duplicates
        Skip BAM records marked as PCR/optical duplicates.
    require_contiguous_mapping
        If True, only emit k-mers whose query bases map contiguously to the
        reference. This matches the preprocessing in the reference script.
        Set False if you only care about the read sequence itself; doing so is
        substantially faster because get_reference_positions() is avoided.
    progress_every_reads
        Print progress every N accepted reads. Set <=0 to disable.

    Yields
    ------
    list[int]
        A batch of encoded canonical k-mers. Duplicate k-mers are intentionally kept;
        the downstream syncmer/counting stage can decide how to aggregate them.
    """
    if k < 1:
        raise ValueError("k must be >= 1")
    if batch_size < 1:
        raise ValueError("batch_size must be >= 1")

    batch: List[int] = []
    mask = (1 << (2 * k)) - 1
    reverse_shift = 2 * (k - 1)
    accepted_reads = 0
    emitted_kmers = 0
    next_report = progress_every_reads if progress_every_reads > 0 else None

    for bam_path in bam_paths:
        bam_path = str(bam_path)
        print(f"Processing: {bam_path}", flush=True)

        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for read in bam.fetch(until_eof=True):
                if read.is_unmapped:
                    continue
                if read.is_secondary or read.is_supplementary:
                    continue
                if skip_duplicates and read.is_duplicate:
                    continue
                if read.mapping_quality < min_mapq:
                    continue

                seq = read.query_sequence
                if seq is None or len(seq) < k:
                    continue

                seq = seq.upper()
                accepted_reads += 1

                reference_positions = None
                if require_contiguous_mapping:
                    reference_positions = read.get_reference_positions(full_length=True)
                    if remove_ENCODE_blacklist and _is_ENCODE_blacklisted(
                        reference_positions, read.reference_name
                    ):
                        continue
                    if remove_GRC_excluded and _is_GRC_excluded(reference_positions):
                        continue

                forward = reverse = valid_bases = 0
                for end, base in enumerate(seq, start=1):
                    bits = _BASE_BITS.get(base)
                    if bits is None:
                        forward = reverse = valid_bases = 0
                        continue
                    forward = ((forward << 2) | bits) & mask
                    reverse = (reverse >> 2) | ((bits ^ 3) << reverse_shift)
                    valid_bases += 1
                    if valid_bases < k:
                        continue

                    if require_contiguous_mapping:
                        positions = reference_positions[end - k : end]
                        if not _is_contiguous_reference_kmer(positions):
                            continue

                    batch.append(min(forward, reverse))
                    emitted_kmers += 1

                    if len(batch) >= batch_size:
                        yield batch
                        batch = []

                if next_report is not None and accepted_reads >= next_report:
                    print(
                        f"Processed {accepted_reads:,} reads; "
                        f"emitted {emitted_kmers:,} canonical k-mers",
                        flush=True,
                    )
                    next_report += progress_every_reads

    if batch:
        yield batch

    print(
        f"Finished: {accepted_reads:,} reads; "
        f"emitted {emitted_kmers:,} canonical k-mers",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Stream batches of preprocessed canonical k-mers from BAM files"
    )
    parser.add_argument(
        "--bam-list",
        required=True,
        help="Text file containing one BAM path per line",
    )
    parser.add_argument("-k", type=int, default=21, help="k-mer length")
    parser.add_argument(
        "--batch-size",
        type=int,
        default=1_000_000,
        help="canonical k-mers yielded per batch",
    )
    parser.add_argument("--min-mapq", type=int, default=30)
    parser.add_argument("--skip-duplicates", action="store_true")
    parser.add_argument(
        "--allow-noncontiguous",
        action="store_true",
        help=(
            "Do not require each k-mer to map contiguously to the reference; "
            "faster when only read sequence is needed"
        ),
    )
    parser.add_argument(
        "--remove-ENCODE-blacklist",
        action="store_true",
        help="Remove k-mers that are in the ENCODE blacklist",
    )
    parser.add_argument(
        "--remove-GRC-excluded",
        action="store_true",
        help="Remove k-mers that are in the GRC excluded regions",
    )
    args = parser.parse_args()

    bam_paths = load_bam_paths(args.bam_list)
    print(f"Loaded {len(bam_paths):,} BAM paths", flush=True)

    # Example consumer. Replace this loop body with the syncmer module call.
    for batch_number, kmers in enumerate(
        stream_canonical_kmer_batches(
            bam_paths=bam_paths,
            k=args.k,
            batch_size=args.batch_size,
            min_mapq=args.min_mapq,
            skip_duplicates=args.skip_duplicates,
            require_contiguous_mapping=not args.allow_noncontiguous,
            remove_ENCODE_blacklist=args.remove_ENCODE_blacklist,
            remove_GRC_excluded=args.remove_GRC_excluded,
        ),
        start=1,
    ):
        print(
            f"batch {batch_number:,}: {len(kmers):,} canonical k-mers",
            flush=True,
        )
        # TODO: Pass the batch of canonical k-mers to the syncmer module for further processing.
        # selected = syncmer.select_batch(kmers)
        # minimizers = minicompute_minimizers(selected)


if __name__ == "__main__":
    main()
