from collections import Counter
from minimizer_updated import compute_minimizer

m = 9
minimizer_counts = Counter()

# with open("results/combined_bins/bin_000.txt") as f:
with open("results/combined_bins/bin_037.txt") as f:
    for line in f:
        encoded = line.strip()

        bits = int(encoded, 2)
        length = len(encoded) // 2

        minimizer = compute_minimizer(bits, length, m)

        minimizer_counts[minimizer] += 1

total = sum(minimizer_counts.values())

print(f"Total super-mers: {total:,}")
print(f"Distinct minimizers: {len(minimizer_counts):,}")

print("\nTop 10 minimizers:")

for minimizer, count in minimizer_counts.most_common(10):
    print(
        f"Minimizer: {minimizer:6d} | "
        f"Count: {count:10,} | "
        f"Percentage: {100 * count / total:.2f}%"
    )