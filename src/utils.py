from __future__ import annotations

import pickle
from bisect import bisect_right
from collections.abc import Callable, Iterable, Sequence
from functools import lru_cache
from pathlib import Path

from constants import (
    ENCODE_BLACKLIST_FILE,
    GRC_EXCLUDE_FILE,
    REVERSE_COMPLEMENT_TABLE,
)


IntervalIndex = tuple[tuple[int, ...], tuple[int, ...]]


def reverse_complement(seq):
    return seq.translate(REVERSE_COMPLEMENT_TABLE)[::-1]


def canonical_kmer(kmer):
    rc = reverse_complement(kmer)
    return min(kmer, rc)


def chromosome_arm(chromosome, position, centromeres):
    """Return p/q/centromere arm label for a 0-based reference position."""
    interval = centromeres.get(chromosome)
    if interval is None:
        return "NA"
    centromere_start, centromere_end = interval
    if position < centromere_start:
        return f"{chromosome}p"
    if position >= centromere_end:
        return f"{chromosome}q"
    return f"{chromosome}_centromere"


def write_counts(counts, output_path, save_as):
    if save_as == "csv":
        with open(output_path, "w") as out:
            out.write("kmer,count\n")

            for kmer, count in counts.items():
                # CSV coordinates are inclusive and 1-based for readability.
                out.write(f"{kmer},{count}\n")
    elif save_as == "pickle":
        with open(output_path, "wb") as out:
            pickle.dump(counts, out)


def log_record(
    output_path, exc_time, size, file_path="../data/logs/kmer_build_time.txt"
):
    with open(file_path, "a") as f:
        f.write(f"{output_path} : time={exc_time:.2f}, size={size:.2f}\n")


def is_contiguous_reference_kmer(reference_positions: Sequence[int | None]) -> bool:
    """Return whether every query base maps to adjacent reference positions."""
    if any(position is None for position in reference_positions):
        return False
    return all(
        abs(b - a) == 1 for a, b in zip(reference_positions, reference_positions[1:])
    )


def _index_intervals(intervals: Iterable[tuple[int, int]]) -> IntervalIndex:
    """Sort and merge half-open intervals for binary-search membership tests."""
    starts: list[int] = []
    ends: list[int] = []
    for start, end in sorted(intervals):
        if ends and start <= ends[-1]:
            ends[-1] = max(ends[-1], end)
        else:
            starts.append(start)
            ends.append(end)
    return tuple(starts), tuple(ends)


def _binary_intervals(path: Path, chromosome: str) -> IntervalIndex:
    import pyBigWig

    with pyBigWig.open(str(path)) as regions:
        length = regions.chroms(chromosome)
        if length is None:
            return (), ()
        if regions.isBigBed():
            entries = regions.entries(chromosome, 0, length)
        else:
            entries = regions.intervals(chromosome)
        return _index_intervals((start, end) for start, end, *_ in entries or ())


@lru_cache(maxsize=None)
def encode_blacklist_intervals(chromosome: str) -> IntervalIndex:
    if ENCODE_BLACKLIST_FILE.suffix.lower() != ".bed":
        return _binary_intervals(ENCODE_BLACKLIST_FILE, chromosome)

    intervals = []
    with ENCODE_BLACKLIST_FILE.open() as blacklist:
        for line in blacklist:
            if line.lstrip().startswith(("#", "track", "browser")):
                continue
            fields = line.split()
            if len(fields) < 3 or fields[0] != chromosome:
                continue
            try:
                intervals.append((int(fields[1]), int(fields[2])))
            except ValueError:
                continue
    return _index_intervals(intervals)


@lru_cache(maxsize=None)
def grc_excluded_intervals(chromosome: str) -> IntervalIndex:
    return _binary_intervals(GRC_EXCLUDE_FILE, chromosome)


def overlaps_excluded_region(
    reference_positions: Sequence[int | None],
    chromosome: str | None,
    load_intervals: Callable[[str], IntervalIndex],
) -> bool:
    """Return whether any mapped query base overlaps the supplied region set."""
    if chromosome is None or not reference_positions:
        return False

    starts, ends = load_intervals(chromosome)
    if not starts:
        return False
    for position in reference_positions:
        if position is None:
            continue
        index = bisect_right(starts, position) - 1
        if index >= 0 and position < ends[index]:
            return True
    return False
