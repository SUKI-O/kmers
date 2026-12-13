conda activate kmer

PYTHONPATH=src python -u - <<'PY'
import json
import pickle
import resource
import sys
from collections import Counter
from pathlib import Path
from time import perf_counter

from generate_kmer_count_v0 import count_kmers_from_bam, write_counts

bam = Path(
    "/groups/ludwigcenterprojects1/cdouvil1/RealSeqS/pipeline/"
    "S0515/fastqs/S0515.530.hg38.RG.bam"
)
sample_id = "S0515.530"
run_dir = Path("results/direct_v0") / sample_id
k = 21
min_mapq = 0
skip_duplicates = False
batch_size = 100_000

if not bam.is_file():
    raise FileNotFoundError(bam)
run_dir.mkdir(parents=True, exist_ok=False)
output_path = run_dir / "kmer_counts.pkl"

digits = str.maketrans("ACGT", "0123")
bases = frozenset("ACGT")
counts = Counter()
batches = 0
expected_occurrences = 0
encoding_and_merge_seconds = 0.0


def peak_rss_mib():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (1024**2 if sys.platform == "darwin" else 1024)


start = perf_counter()

for batch in count_kmers_from_bam(
    str(bam),
    k=k,
    min_mapq=min_mapq,
    skip_duplicates=skip_duplicates,
    n_jobs=1,
    batch_size=batch_size,
):
    merge_start = perf_counter()
    expected_occurrences += sum(batch.values())

    for seq, count in batch.items():
        # Preserve non-ACGT strings if v0 emits any.
        key = int(seq.translate(digits), 4) if bases.issuperset(seq) else seq
        counts[key] += count

    encoding_and_merge_seconds += perf_counter() - merge_start
    batches += 1
    print(f"Batch {batches:,} | occurrences so far: {expected_occurrences:,}")

counting_and_merge_seconds = perf_counter() - start
peak_rss_after_counting_mib = peak_rss_mib()
total_occurrences = sum(counts.values())

if total_occurrences != expected_occurrences:
    raise RuntimeError("Global occurrence count differs from the sum of batch counts")

serialize_start = perf_counter()
write_counts(dict(counts), output_path, save_as="pickle")
serialization_seconds = perf_counter() - serialize_start
total_seconds = perf_counter() - start

metrics = {
    "status": "success",
    "sample_id": sample_id,
    "method": "generate_kmer_count_v0",
    "selection": "all eligible canonical k-mer windows",
    "bam": str(bam),
    "input_bytes": bam.stat().st_size,
    "k": k,
    "min_mapq": min_mapq,
    "skip_duplicates": skip_duplicates,
    "require_contiguous_mapping": True,
    "batch_size": batch_size,
    "batch_unit": "reads",
    "worker_jobs": 1,
    "batches": batches,
    "distinct_kmers": len(counts),
    "distinct_non_acgt_kmers": sum(isinstance(key, str) for key in counts),
    "expected_occurrences_from_batches": expected_occurrences,
    "total_occurrences": total_occurrences,
    "global_occurrence_count_validation": "PASS",
    "counting_and_merge_seconds": counting_and_merge_seconds,
    "encoding_and_merge_seconds": encoding_and_merge_seconds,
    "serialization_seconds": serialization_seconds,
    "total_seconds": total_seconds,
    "peak_rss_after_counting_mib": peak_rss_after_counting_mib,
    "peak_rss_mib": peak_rss_mib(),
    "output_bytes": output_path.stat().st_size,
    "output_file": str(output_path),
}

with (run_dir / "metrics.json").open("x") as handle:
    json.dump(metrics, handle, indent=2)
    handle.write("\n")

print("\nFinal Direct v0 metrics")
print(f"Batches processed: {batches:,}")
print(f"Distinct canonical k-mers: {len(counts):,}")
print(f"Expected occurrences from batches: {expected_occurrences:,}")
print(f"Occurrences in merged counts: {total_occurrences:,}")
print("Global occurrence-count validation: PASS")
print(f"Runtime: {total_seconds:.2f} seconds")
print(f"Peak RSS: {metrics['peak_rss_mib']:.2f} MiB")
print(f"Final counts saved: {output_path}")
print(f"Metrics saved: {run_dir / 'metrics.json'}")
print(json.dumps(metrics, indent=2))
PY