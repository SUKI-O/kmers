import gzip
import pickle

with gzip.open("cqf/cqf_000.pkl.gz", "rb") as f:
    cqf = pickle.load(f)

# Retrieve fragment frequencies
for fragment, count in cqf.items():
    print(fragment, count)

# Recover canonical k-mer frequencies
kmer_counts = cqf.kmer_counts()