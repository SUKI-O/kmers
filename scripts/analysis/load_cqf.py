import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import gzip
import pickle

parser = argparse.ArgumentParser(description="Load a trusted serialized CQF")
parser.add_argument("--cqf", type=Path, required=True)
args = parser.parse_args()

with gzip.open(args.cqf, "rb") as f:
    cqf = pickle.load(f)

# Retrieve fragment frequencies
for fragment, count in cqf.items():
    print(fragment, count)

# Recover canonical k-mer frequencies
kmer_counts = cqf.kmer_counts()
print(f"Distinct k-mers: {len(kmer_counts):,}")
print(f"Total occurrences: {sum(kmer_counts.values()):,}")
