import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from time import perf_counter
from collections import Counter
from minimizer import iter_packed_supermers
from supermer_cqf import SupermerCQF, split_packed_supermer, canonical

parser = argparse.ArgumentParser(description="Validate CQF counting for one bin")
parser.add_argument("--bin", type=Path, required=True)
parser.add_argument("--k", type=int, default=21)
parser.add_argument("--q", type=int, default=20)
args = parser.parse_args()
k, q = args.k, args.q
bin_path = args.bin

cqf = SupermerCQF(k=k, q=q)

total_supermers = 0
total_fragments = 0
expected_kmers = 0

start = perf_counter()

for supermer, length in iter_packed_supermers(bin_path):
    total_supermers += 1
    expected_kmers += length - k + 1

    for fragment in split_packed_supermer(supermer, length, k=k):
        cqf.insert(fragment)
        total_fragments += 1

insertion_time = perf_counter() - start

start = perf_counter()

kmer_counts = cqf.kmer_counts()

recovery_time = perf_counter() - start

recovered_kmers = sum(kmer_counts.values())

print(f"Bin: {bin_path.name}")
print(f"Total super-mers: {total_supermers:,}")
print(f"Total fragments: {total_fragments:,}")
print(f"Distinct fragments: {cqf.size:,}")
print(f"CQF capacity: {cqf.capacity:,}")
print(f"CQF load factor: {cqf.size / cqf.capacity:.2%}")
print(f"Distinct k-mers: {len(kmer_counts):,}")
print(f"Expected k-mers: {expected_kmers:,}")
print(f"Recovered k-mers: {recovered_kmers:,}")
print(f"Insertion time: {insertion_time:.2f} seconds")
print(f"Recovery time: {recovery_time:.2f} seconds")

assert expected_kmers == recovered_kmers

print("Occurrence-count validation: PASS")


direct_counts = Counter()

for supermer, length in iter_packed_supermers(bin_path):
    encoded = format(supermer, f"0{2 * length}b")
    for i in range(0, len(encoded) - 2 * k + 1, 2):
        kmer = encoded[i:i + 2 * k]
        direct_counts[canonical(kmer)] += 1

assert direct_counts == kmer_counts, "Frequency mismatch"

print("Individual k-mer frequency validation: PASS")
