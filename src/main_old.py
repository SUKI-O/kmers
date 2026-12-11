from pathlib import Path
from stream_canonical_kmers import stream_canonical_kmer_batches
from minimizer_updated import process_syncmers
from process_cqf import process_cqf_bins
import pickle

def reverse_complement(bits: int, k: int) -> int:
    reverse = 0

    for _ in range(k):
        reverse = (reverse << 2) | ((bits & 3) ^ 3)
        bits >>= 2

    return reverse

def adapt_syncmer_batches(syncmer_batches, k):

    for batch, metadata in syncmer_batches:

        records = []

        for bits, (read_id, position, is_reversed) in zip(
            batch, metadata, strict=True
        ):
            forward_bits = (
                reverse_complement(bits, k)
                if is_reversed else bits
            )

            records.append(
                (read_id, position, forward_bits)
            )

        yield records

def main():

    # Configuration
    bam_path = Path("test_1M.bam")
    k = 21
    s = 11
    m = 9
    q = 20
    max_gap = 0
    prefix_bits = 6
    batch_size = 100_000

    bin_dir = Path("results/combined_pipeline/bins")
    # output_path = Path("results/combined_pipeline/kmer_counts.tsv")
    output_path = Path(
        "results/combined_pipeline/kmer_counts.pkl"
    )

    run_dir = Path("results/combined_pipeline_v2")

    bin_dir = run_dir / "bins"
    output_path = run_dir / "kmer_counts.pkl"

    # Stage 1: Preprocessing and syncmer selection
    syncmer_batches = stream_canonical_kmer_batches(
        bam_paths=[bam_path],
        k=k,
        s=s,
        batch_size=batch_size,
        min_mapq=0,
        require_contiguous_mapping=True
    )

    # Stage 2: Minimizers, super-mers and partitioning
    try:
        adapted_batches = adapt_syncmer_batches(
            syncmer_batches, k
        )

        bin_paths = process_syncmers(
            adapted_batches,
            k=k,
            m=m,
            max_gap=max_gap,
            prefix_bits=prefix_bits,
            bin_files=True,
            output_dir=bin_dir
        )

        print(f"Number of nonempty bins: {len(bin_paths)}")

        for bin_id, path in bin_paths.items():
            print(f"Bin {bin_id}: {path}")

    finally:
        syncmer_batches.close()

    # Stage 3: CQF counting and k-mer recovery
    kmer_counts = process_cqf_bins(
        bin_dir=bin_dir,
        k=k,
        q=q
    )

    # Stage 4: Save final k-mer frequencies
    with open(output_path, "x") as f:
        f.write("kmer\tcount\n")

        for kmer, count in kmer_counts.items():
            f.write(f"{kmer}\t{count}\n")

    # Save as pickle for easier loading in Python
    integer_counts = {
        int(bits, 2): count
        for bits, count in kmer_counts.items()
    }

    with open(output_path, "xb") as f:
        pickle.dump(
            integer_counts,
            f,
            protocol=pickle.HIGHEST_PROTOCOL
        )

    print(f"Final counts saved: {output_path}")

if __name__ == "__main__":
    main()