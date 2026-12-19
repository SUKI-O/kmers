"""Inspect or validate partitioned KCT1 files produced by the C++ pipeline."""

import argparse
import pickle
import struct
from pathlib import Path

_HEADER = struct.Struct(">4sIQ")
_RECORD = struct.Struct(">QQ")


def iter_count_file(path: Path):
    """Yield integer k-mer/count pairs from one KCT1 file."""
    with path.open("rb") as source:
        header = source.read(_HEADER.size)
        if len(header) != _HEADER.size:
            raise ValueError(f"Truncated count header: {path}")
        magic, k, record_count = _HEADER.unpack(header)
        if magic != b"KCT1" or not 1 <= k <= 31:
            raise ValueError(f"Invalid KCT1 header: {path}")
        for _ in range(record_count):
            record = source.read(_RECORD.size)
            if len(record) != _RECORD.size:
                raise ValueError(f"Truncated count record: {path}")
            yield k, *_RECORD.unpack(record)
        if source.read(1):
            raise ValueError(f"Trailing data in count file: {path}")


def load_count_directory(path: Path) -> tuple[int, dict[int, int]]:
    """Load all count partitions, rejecting duplicate k-mers across bins."""
    counts: dict[int, int] = {}
    expected_k = None
    files = sorted(path.glob("bin_*.kct"))
    if not files:
        raise FileNotFoundError(f"No bin_*.kct files found in {path}")
    for count_file in files:
        for k, encoded, count in iter_count_file(count_file):
            if expected_k is None:
                expected_k = k
            elif k != expected_k:
                raise ValueError("Inconsistent k across count partitions")
            if encoded in counts:
                raise ValueError(f"K-mer occurs in multiple partitions: {encoded}")
            counts[encoded] = count
    return expected_k, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts-dir", type=Path, required=True)
    parser.add_argument("--compare-pickle", type=Path)
    args = parser.parse_args()

    files = sorted(args.counts_dir.glob("bin_*.kct"))
    if not files:
        raise FileNotFoundError(f"No bin_*.kct files found in {args.counts_dir}")
    expected_k = None
    distinct = occurrences = 0
    for count_file in files:
        for k, _, count in iter_count_file(count_file):
            if expected_k is None:
                expected_k = k
            elif k != expected_k:
                raise ValueError("Inconsistent k across count partitions")
            distinct += 1
            occurrences += count

    print(f"k: {expected_k}")
    print(f"Partitions: {len(files):,}")
    print(f"Distinct k-mers: {distinct:,}")
    print(f"Total occurrences: {occurrences:,}")

    if args.compare_pickle is not None:
        _, counts = load_count_directory(args.counts_dir)
        with args.compare_pickle.open("rb") as source:
            expected = pickle.load(source)
        if counts != expected:
            missing = len(expected.keys() - counts.keys())
            unexpected = len(counts.keys() - expected.keys())
            differing = sum(
                counts[key] != expected[key] for key in counts.keys() & expected.keys()
            )
            raise AssertionError(
                f"Count mismatch: {missing:,} missing, {unexpected:,} unexpected, "
                f"{differing:,} differing frequencies"
            )
        print("Python pickle comparison: PASS")


if __name__ == "__main__":
    main()
