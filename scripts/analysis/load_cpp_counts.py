"""Inspect or validate partitioned KCT1 files produced by the C++ pipeline."""

import argparse
import json
import pickle
import struct
import sys
from heapq import heappush, heappushpop
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from minimizer import allocate_bin, compute_minimizer, splitmix64

_HEADER = struct.Struct(">4sIQ")
_RECORD = struct.Struct(">QQ")


def _read_header(source, path):
    header = source.read(_HEADER.size)
    if len(header) != _HEADER.size:
        raise ValueError(f"Truncated count header: {path}")
    magic, k, record_count = _HEADER.unpack(header)
    if magic != b"KCT1" or not 1 <= k <= 31:
        raise ValueError(f"Invalid KCT1 header: {path}")
    return k, record_count


def _read_sized_header(source, path):
    k, records = _read_header(source, path)
    if source.seek(0, 2) != _HEADER.size + _RECORD.size * records:
        raise ValueError(f"Count file size doesn't match its header: {path}")
    return k, records


def check_completed_run(counts_dir: Path, bam: Path) -> None:
    """Require a successful C++ run for this BAM with all count records present."""
    run_dir = counts_dir.parent
    metrics = json.loads((run_dir / "metrics.json").read_text())
    if metrics.get("implementation") != "cpp" or metrics.get("status") != "success":
        raise ValueError(f"No successful C++ run recorded in {run_dir}")
    if Path(metrics["bam"]).resolve() != bam.resolve():
        raise ValueError(f"{run_dir} contains results for a different BAM: {metrics['bam']}")
    if metrics["selected_syncmers"] != metrics["total_occurrences"]:
        raise ValueError(f"Occurrence totals disagree in {run_dir}/metrics.json")
    if not counts_dir.is_dir():
        raise FileNotFoundError(f"Count directory not found: {counts_dir}")

    records = 0
    for path in counts_dir.glob("bin_*.kct"):
        with path.open("rb") as source:
            k, file_records = _read_sized_header(source, path)
        if k != metrics["k"]:
            raise ValueError(f"K-mer length differs from run metadata: {path}")
        records += file_records

    if records != metrics["distinct_kmers"]:
        raise ValueError(
            f"Expected {metrics['distinct_kmers']:,} distinct k-mers in {counts_dir}, "
            f"found {records:,} in count headers"
        )


def iter_count_file(path: Path):
    """Yield integer k-mer/count pairs from one KCT1 file."""
    with path.open("rb") as source:
        k, record_count = _read_header(source, path)
        for _ in range(record_count):
            record = source.read(_RECORD.size)
            if len(record) != _RECORD.size:
                raise ValueError(f"Truncated count record: {path}")
            yield k, *_RECORD.unpack(record)
        if source.read(1):
            raise ValueError(f"Trailing data in count file: {path}")


def top_kmers(counts_dir: Path, limit: int = 20, *, chunk_records: int = 262_144):
    """Return the highest (count, key, k) tuples from sorted KCT1 partitions."""
    if limit < 1 or chunk_records < 1:
        raise ValueError("limit and chunk_records must be positive")

    import numpy as np

    paths = sorted(Path(counts_dir).glob("bin_*.kct"))
    if not paths:
        raise FileNotFoundError(f"No bin_*.kct files found in {counts_dir}")

    dtype = np.dtype([("key", ">u8"), ("count", ">u8")])
    winners = []
    expected_k = None
    for path in paths:
        with path.open("rb") as source:
            k, remaining = _read_sized_header(source, path)
            if expected_k is not None and k != expected_k:
                raise ValueError("Inconsistent k across count partitions")
            expected_k = k
            source.seek(_HEADER.size)

            while remaining:
                size = min(remaining, chunk_records)
                block = np.fromfile(source, dtype=dtype, count=size)
                if len(block) != size:
                    raise ValueError(f"Truncated count record: {path}")
                remaining -= size
                scores = block["count"]
                if len(winners) == limit and int(scores.max()) < winners[0][0]:
                    continue

                if size <= limit:
                    indices = range(size)
                else:
                    boundary = size - limit
                    cutoff = np.partition(scores, boundary)[boundary]
                    above = np.flatnonzero(scores > cutoff)
                    # KCT1 records are sorted by key. Break ties by choosing the
                    # highest keys, matching nlargest on (count, key, k).
                    tied = np.flatnonzero(scores == cutoff)[-(limit - len(above)):]
                    indices = np.concatenate((above, tied))

                for i in indices:
                    entry = (int(scores[i]), int(block["key"][i]), k)
                    if len(winners) < limit:
                        heappush(winners, entry)
                    else:
                        heappushpop(winners, entry)
    return sorted(winners, reverse=True)


def decode_kmer(key: int, k: int) -> str:
    return "".join("ACGT"[(key >> shift) & 3] for shift in range(2 * (k - 1), -1, -2))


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


def canonical_dna(dna: str, k: int) -> str:
    """Normalize a DNA k-mer to the canonical orientation."""
    dna = dna.upper()
    if len(dna) != k or set(dna) - set("ACGT"):
        raise ValueError(f"Enter exactly {k} bases using A, C, G, or T")
    reverse = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return min(dna, reverse)


def lookup_kmer(counts_dir: Path, dna: str) -> int:
    """Route a sequence using the run's partition settings and search one file."""
    params = json.loads((counts_dir.parent / "metrics.json").read_text())
    k = params["k"]
    prefix = params["prefix_bits"]
    key = int(canonical_dna(dna, k).translate(str.maketrans("ACGT", "0123")), 4)

    partition = params.get("partition", "minimizer")
    if partition == "minimizer":
        m = params["m"]
        bin_id = allocate_bin(compute_minimizer(key, k, m), m, prefix)
    elif partition == "canonical-hash":
        bin_id = splitmix64(key) & ((1 << prefix) - 1)
    else:
        raise ValueError(f"Unknown partition mode: {partition}")

    path = counts_dir / f"bin_{bin_id:03d}.kct"
    if not counts_dir.is_dir():
        raise FileNotFoundError(f"Count directory not found: {counts_dir}")
    if not path.exists():
        return 0
    with path.open("rb") as source:
        file_k, hi = _read_sized_header(source, path)
        if file_k != k:
            raise ValueError(f"K-mer length differs from run metadata: {path}")
        lo = 0
        while lo < hi:
            mid = (lo + hi) // 2
            source.seek(_HEADER.size + _RECORD.size * mid)
            stored_key, count = _RECORD.unpack(source.read(_RECORD.size))
            if stored_key == key:
                return count
            if stored_key < key:
                lo = mid + 1
            else:
                hi = mid
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts-dir", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--compare-pickle", type=Path)
    mode.add_argument("--kmer", metavar="DNA", help="look up one k-mer using the run's metrics.json")
    mode.add_argument("--top", type=int, metavar="N", help="print the N most abundant k-mers")
    mode.add_argument(
        "--check-complete", metavar="BAM", type=Path,
        help="check whether this output directory has a completed run for BAM",
    )
    args = parser.parse_args()
    if args.check_complete is not None:
        try:
            check_completed_run(args.counts_dir, args.check_complete)
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
            parser.exit(1, f"Cannot skip {args.counts_dir.parent}: {exc}\n")
        print(f"Skipping completed BAM: {args.check_complete} ({args.counts_dir.parent})")
        return

    if args.kmer is not None:
        try:
            count = lookup_kmer(args.counts_dir, args.kmer)
        except (OSError, ValueError, KeyError) as exc:
            parser.error(str(exc))
        print(f"{args.kmer.upper()}\t{count}")
        return

    if args.top is not None:
        try:
            entries = top_kmers(args.counts_dir, args.top)
        except ImportError:
            parser.error("--top requires NumPy")
        except (OSError, ValueError) as exc:
            parser.error(str(exc))
        print("kmer\tcount")
        for count, key, k in entries:
            print(f"{decode_kmer(key, k)}\t{count}")
        return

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
