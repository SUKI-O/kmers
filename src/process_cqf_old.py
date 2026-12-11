from pathlib import Path
from collections import Counter
from time import perf_counter

from supermer_cqf import SupermerCQF, split_supermer


def process_cqf_bins(bin_dir, k=21, q=20):

    global_counts = Counter()
    total_supermers = 0
    total_fragments = 0
    total_distinct_fragments = 0
    expected_kmers = 0

    start = perf_counter()

    bin_paths = sorted(Path(bin_dir).glob("bin_*.txt"))

    if not bin_paths:
        raise FileNotFoundError(f"No bins found in {bin_dir}")

    for bin_path in bin_paths:

        cqf = SupermerCQF(k=k, q=q)

        bin_supermers = 0
        bin_expected = 0

        with open(bin_path) as f:
            for line in f:

                supermer = line.strip()

                bin_supermers += 1
                bin_expected += len(supermer) // 2 - k + 1

                for fragment in split_supermer(supermer, k=k):
                    cqf.insert(fragment)
                    total_fragments += 1

        bin_counts = cqf.kmer_counts()
        bin_recovered = sum(bin_counts.values())

        assert bin_expected == bin_recovered, (
            f"Count mismatch in {bin_path.name}"
        )

        global_counts.update(bin_counts)

        total_supermers += bin_supermers
        total_distinct_fragments += cqf.size
        expected_kmers += bin_expected

        print(
            f"{bin_path.name} | "
            f"Super-mers: {bin_supermers:,} | "
            f"Distinct fragments: {cqf.size:,} | "
            f"Load: {cqf.size / cqf.capacity:.2%} | "
            f"Validation: PASS",
            flush=True
        )

        del cqf
        del bin_counts

    recovered_kmers = sum(global_counts.values())

    print("\nFinal CQF metrics:")
    print(f"Bins processed: {len(bin_paths)}")
    print(f"Total super-mers: {total_supermers:,}")
    print(f"Total fragments: {total_fragments:,}")
    print(f"Distinct fragments across bins: {total_distinct_fragments:,}")
    print(f"Distinct canonical k-mers: {len(global_counts):,}")
    print(f"Expected k-mers: {expected_kmers:,}")
    print(f"Recovered k-mers: {recovered_kmers:,}")
    print(f"Runtime: {perf_counter() - start:.2f} seconds")

    assert expected_kmers == recovered_kmers

    print("Global occurrence-count validation: PASS")

    return global_counts


if __name__ == "__main__":

    counts = process_cqf_bins(
        bin_dir="results/combined_bins_splitmix64",
        k=21,
        q=20
    )