import argparse
import gzip
import pickle
from collections import Counter
from time import perf_counter
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from stream_canonical_kmers import stream_canonical_kmer_batches


def validate_pipeline(run_dir, bam_path=None):

    run_dir = Path(run_dir)

    with open(run_dir / "metrics.json") as f:
        metrics = json.load(f)

    with open(run_dir / "kmer_counts.pkl", "rb") as f:
        expected = pickle.load(f)

    # Validate persisted CQFs
    cqf_files = sorted(
        (run_dir / "cqf").glob("*.pkl.gz")
    )

    assert len(cqf_files) == metrics["cqf_files"]

    recovered = Counter()
    start = perf_counter()

    for path in cqf_files:
        with gzip.open(path, "rb") as f:
            cqf = pickle.load(f)

        for bits, count in cqf.kmer_counts().items():
            recovered[int(bits, 2)] += count

        del cqf

    elapsed = perf_counter() - start

    assert recovered == expected, "CQF frequency mismatch"

    print("Persisted CQF validation: PASS")
    print(f"CQFs loaded: {len(cqf_files):,}")
    print(f"Distinct k-mers: {len(recovered):,}")
    print(f"Total occurrences: {sum(recovered.values()):,}")
    print(f"CQF reload and recovery: {elapsed:.3f} seconds")

    # Validate against original BAM
    if bam_path is not None:

        direct_counts = Counter()
        start = perf_counter()

        batches = stream_canonical_kmer_batches(
            bam_paths=[bam_path],
            k=metrics["k"],
            s=metrics["s"],
            batch_size=metrics["batch_size"],
            min_mapq=metrics["min_mapq"],
            skip_duplicates=metrics["skip_duplicates"],
            require_contiguous_mapping=metrics[
                "require_contiguous_mapping"
            ]
        )

        for batch, metadata in batches:
            direct_counts.update(batch)

        elapsed = perf_counter() - start

        assert direct_counts == expected, \
            "End-to-end frequency mismatch"

        print("End-to-end BAM validation: PASS")
        print(f"Direct counting time: {elapsed:.3f} seconds")


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Validate combined k-mer pipeline outputs"
    )

    parser.add_argument(
        "--run-dir",
        type=Path,
        required=True
    )

    parser.add_argument(
        "--bam",
        type=Path,
        default=None
    )

    args = parser.parse_args()

    validate_pipeline(args.run_dir, args.bam)