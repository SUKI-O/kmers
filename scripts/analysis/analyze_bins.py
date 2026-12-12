import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from collections import Counter
from minimizer import compute_minimizer

parser = argparse.ArgumentParser(description="Analyze minimizer frequencies in one bin")
parser.add_argument("--bin", type=Path, required=True)
parser.add_argument("--m", type=int, default=9)
parser.add_argument("--top", type=int, default=10)
args = parser.parse_args()
m = args.m
minimizer_counts = Counter()

with open(args.bin) as f:
    for line in f:
        encoded = line.strip()

        bits = int(encoded, 2)
        length = len(encoded) // 2

        minimizer = compute_minimizer(bits, length, m)

        minimizer_counts[minimizer] += 1

total = sum(minimizer_counts.values())

print(f"Total super-mers: {total:,}")
print(f"Distinct minimizers: {len(minimizer_counts):,}")

print(f"\nTop {args.top} minimizers:")

for minimizer, count in minimizer_counts.most_common(args.top):
    print(
        f"Minimizer: {minimizer:6d} | "
        f"Count: {count:10,} | "
        f"Percentage: {100 * count / total:.2f}%"
    )