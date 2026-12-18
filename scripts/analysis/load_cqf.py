import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

import gzip
import pickle

_BITS_TO_BASE = {"00": "A", "01": "C", "10": "G", "11": "T"}


def bits_to_dna(bits: str) -> str:
    """Convert a two-bit encoded DNA fragment to an ACGT string."""
    if len(bits) % 2:
        raise ValueError("Encoded fragment must contain an even number of bits")
    try:
        return "".join(_BITS_TO_BASE[bits[i : i + 2]] for i in range(0, len(bits), 2))
    except KeyError as exc:
        raise ValueError(f"Invalid two-bit DNA encoding: {exc.args[0]!r}") from exc


parser = argparse.ArgumentParser(description="Load a trusted serialized CQF")
parser.add_argument("--cqf", type=Path, required=True)
parser.add_argument(
    "--print-fragments",
    action="store_true",
    help="Print kmer fragments as ACGT string instead of binary",
)
args = parser.parse_args()

with gzip.open(args.cqf, "rb") as f:
    cqf = pickle.load(f)

# Retrieve fragment frequencies
for fragment, count in cqf.items():
    if args.print_fragments:
        fragment = bits_to_dna(fragment)
    print(fragment, count)

# Recover canonical k-mer frequencies
kmer_counts = cqf.kmer_counts()
print(f"Distinct k-mers: {len(kmer_counts):,}")
print(f"Total occurrences: {sum(kmer_counts.values()):,}")
