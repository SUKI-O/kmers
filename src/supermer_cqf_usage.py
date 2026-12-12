from supermer_cqf import SupermerCQF, split_supermer

cqf = SupermerCQF(k=21, q=20)

# simulate supermer for testing
def encode_2bit(seq):
    mapping = {"A": "00", "C": "01", "G": "10", "T": "11"}
    return "".join(mapping[base] for base in seq)

supermers = [
    "ACGTACGTACGTACGTACGTA",              # 21 bases
    "ACGTACGTACGTACGTACGTACGT",           # 24 bases
    "ACGTACGTACGTACGTACGTACGTACGT",       # 28 bases
    "ACGTACGTACGTACGTACGTA",              # duplicate
    "AACGTACGTACGTACGTACGT",              # leading A's
    "ACGTACGTACGTACGTACGTACGTACGTACGTA",  # 33 bases, needs splitting
]

encoded_supermers = [
    encode_2bit(s) for s in supermers
]

print("encoded_supermers: ", encoded_supermers)

for supermer in encoded_supermers:
    for fragment in split_supermer(supermer, k=21):
        cqf.insert(fragment)

# Retrieve super-mers and their counts
for supermer, count in cqf.items():
    print(supermer, count)

# Recover individual k-mer counts
kmer_counts = cqf.kmer_counts()
print(kmer_counts)