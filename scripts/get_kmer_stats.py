from pathlib import Path
import gc
import json
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.sparse import load_npz
from scipy.stats import ttest_ind
from tqdm.auto import tqdm


# Resolve paths whether this notebook is launched from the repository root or notebook/.
ROOT_CANDIDATES = [Path("../results/CSR_batched"), Path("../../results/CSR_batched")]
ROOT = next((path for path in ROOT_CANDIDATES if (path / "manifest.json").is_file()), ROOT_CANDIDATES[0])
LABEL_CANDIDATES = [
    Path("../../data/20261026.labels.csv"),
    Path("../../data/20261026.labels.csv"),
    Path.home() / "Downloads" / "20261026.labels.csv",
]
LABEL_FILE = next(
    (
        path for path in LABEL_CANDIDATES
        if path.is_file() and "correction_factor" in pd.read_csv(path, nrows=0).columns
    ),
    next((path for path in LABEL_CANDIDATES if path.is_file()), LABEL_CANDIDATES[0]),
)
OUTPUT = ROOT / "analysis_distribution_patterns"

BAM_STATS_FILE = Path("../../data/bam_stats.csv")
if not BAM_STATS_FILE.is_file():
    raise FileNotFoundError(f"BAM stats file not found: {BAM_STATS_FILE}")
else:
    BAM_STATS = pd.read_csv(BAM_STATS_FILE)
    # generate a sample_id column from "File Name" column by stripping the ".hg38.RG.bam" suffix and any trailing whitespace
    BAM_STATS["sample_id"] = BAM_STATS["File Name"].str.replace(".hg38.RG.bam", "", regex=False).str.strip()
    # join the BAM_STATS with LABEL_FILE on the 'sdfsd' column with the 'sample_id' column to filter out any samples that are not present in the LABEL_FILE
    LABELS = pd.read_csv(LABEL_FILE)
    LABELS["sample_id"] = LABELS["sdfsd"].str.replace("_comb", "", regex=False).str.strip()
    BAM_STATS = BAM_STATS.merge(LABELS[["sample_id"]], on="sample_id", how="inner")

# PARAM to adjust
BATCH_SIZE = 50_000
MIN_COUNT = 2
MIN_TARGET_PREVALENCE = 0.10
MIN_DELTA_PREVALENCE = 0.10
MIN_TARGET_SAMPLES = 5
MIN_ABUNDANCE_SUPPORT = 5
MIN_ABS_LOG2_CORRECTED_FOLD_CHANGE = 2.0
CORRECTED_COUNT_PSEUDOCOUNT = 0.1
SIGNIFICANCE_ALPHA = 0.05
SIGNIFICANCE_BATCH_SIZE = 10_000
VOLCANO_BACKGROUND_N = 20_000
TOP_SIGNIFICANT_N = 50

CANDIDATE_FILE = OUTPUT / "candidate_kmers.parquet"
SUMMARY_FILE = OUTPUT / "analysis_summary.json"
SIGNIFICANCE_FILE = OUTPUT / "significant_kmers_welch.parquet"
SIGNIFICANCE_SUMMARY_FILE = OUTPUT / "significance_summary.json"



def csr_row_sum(values, indptr):
    """Sum each CSR row, including empty rows, without densifying the matrix."""
    dtype = np.float64 if np.issubdtype(values.dtype, np.floating) else np.uint64
    cumulative = np.empty(values.size + 1, dtype=dtype)
    cumulative[0] = 0
    np.cumsum(values, dtype=dtype, out=cumulative[1:])
    return cumulative[indptr[1:]] - cumulative[indptr[:-1]]


def top_kmer_corrected_matrix(X, candidates, correction_factor, n_top, metric="abs_delta_abandance"):
    """Return corrected counts for the top k-mers by metric."""
    if not isinstance(n_top, (int, np.integer)) or isinstance(n_top, (bool, np.bool_)) or n_top < 0:
        raise ValueError("n_top must be a non-negative integer.")
    if X.format != "csr":
        raise ValueError("X must be a CSR matrix.")
    required_columns = {"row_idx", metric}
    if not required_columns.issubset(candidates.columns):
        raise ValueError(f"candidates must contain columns: {sorted(required_columns)}")
    if n_top > len(candidates):
        raise ValueError("n_top cannot exceed the number of candidate k-mers.")

    scores = pd.to_numeric(candidates[metric], errors="raise")
    if not np.all(np.isfinite(scores.to_numpy(dtype=np.float64))):
        raise ValueError(f"{metric} values must be finite.")
    factors = np.asarray(correction_factor, dtype=np.float64)
    if (factors.ndim != 1 or factors.size != X.shape[1]
            or np.any(~np.isfinite(factors)) or np.any(factors <= 0)):
        raise ValueError("correction_factor must contain one finite positive value per sample.")

    ranked_candidates = candidates.assign(_abs_delta=scores).nlargest(n_top, "_abs_delta")
    top_rows = ranked_candidates["row_idx"].to_numpy(dtype=np.int64)
    if np.any((top_rows < 0) | (top_rows >= X.shape[0])):
        raise ValueError("Candidate row_idx values must be valid rows of X.")
    raw_counts = X[top_rows].toarray().astype(np.float64, copy=False)
    return raw_counts / factors[np.newaxis, :]


def load_and_align_samples(root, label_file, n_samples):
    samples = pd.read_parquet(root / "sample_index.parquet")
    labels = pd.read_csv(label_file)
    required_label_columns = {"sdfsd", "Cancer_Status", "correction_factor"}
    missing = required_label_columns.difference(labels.columns)
    if missing:
        raise ValueError(f"Missing label columns: {sorted(missing)}")

    labels["sample_name"] = (
        labels["sdfsd"].astype("string")
        .str.replace("_comb", "", regex=False)
        .str.strip()
    )
    labels["correction_factor"] = pd.to_numeric(labels["correction_factor"], errors="raise")
    factors_array = labels["correction_factor"].to_numpy(dtype=np.float64)
    if np.any(~np.isfinite(factors_array)) or np.any(factors_array <= 0):
        raise ValueError("correction_factor values must be finite and greater than zero.")
    status = labels["Cancer_Status"].astype("string").str.strip().str.lower()
    if status.isna().any():
        raise ValueError("Cancer_Status contains missing values.")
    labels["y"] = (status != "healthy control").astype(np.int8)

    samples["sample_name"] = (
        samples["sample_id"].astype("string")
        .str.replace(r"\.hg38\.RG$", "", regex=True)
    )
    samples = samples.merge(
        labels[["sample_name", "y", "correction_factor"]],
        on="sample_name",
        how="left",
        validate="one_to_one",
    ).sort_values("col_idx").reset_index(drop=True)

    if (len(samples) != n_samples or samples["y"].isna().any()
            or samples["correction_factor"].isna().any()):
        raise ValueError("Sample labels/correction factors do not align with CSR matrix columns.")
    if not np.array_equal(samples["col_idx"].to_numpy(), np.arange(n_samples)):
        raise ValueError("sample_index.parquet col_idx must be 0..n_samples-1.")

    y = samples["y"].to_numpy(dtype=np.int8)
    n_healthy = int(np.count_nonzero(y == 0))
    n_cancer = int(np.count_nonzero(y == 1))
    if not n_healthy or not n_cancer:
        raise ValueError("Both healthy and cancer samples are required.")
    correction_factor = samples["correction_factor"].to_numpy(dtype=np.float64)
    if np.any(~np.isfinite(correction_factor)) or np.any(correction_factor <= 0):
        raise ValueError("correction_factor values must be finite and greater than zero.")
    return samples, y, n_healthy, n_cancer, correction_factor


if not (ROOT / "manifest.json").is_file():
    raise FileNotFoundError(f"CSR manifest not found: {ROOT / 'manifest.json'}")
if not LABEL_FILE.is_file():
    raise FileNotFoundError(f"Label file not found: {LABEL_FILE}")

print(f"CSR input: {ROOT.resolve()}")
print(f"Labels:    {LABEL_FILE.resolve()}")
print(f"Output:    {OUTPUT.resolve()}")

# get the median total_reads from the BAM_STATS
median_total_reads = BAM_STATS["Total Reads"].median()
print(f"Median total reads: {median_total_reads}")
# make sure the order of samples in BAM_STATS matches the order of samples in LABELS
if not BAM_STATS["sample_id"].equals(LABELS["sample_id"]):
    # reorder BAM_STATS to match LABELS
    BAM_STATS = BAM_STATS.set_index("sample_id").reindex(LABELS["sample_id"]).reset_index()


with (ROOT / "manifest.json").open() as stream:
    metadata = json.load(stream)
if metadata.get("sharded"):
    raise ValueError("expects the unsharded CSR layout.")

n_kmers, n_samples = map(int, metadata["shape"])
expected_nnz = int(metadata["nnz"])
index_file = ROOT / "kmer_index.parquet"
index_reader = pq.ParquetFile(index_file)
matrix_file = ROOT / "kmer_counts_csr.npz"
for path in (index_file, matrix_file, ROOT / "sample_index.parquet"):
    if not path.is_file():
        raise FileNotFoundError(f"CSR input missing: {path}")
OUTPUT.mkdir(parents=True, exist_ok=True)

samples, y, N_H, N_C, correction_factor = load_and_align_samples(
    ROOT, LABEL_FILE, n_samples
)
healthy_columns = y == 0
cancer_columns = y == 1

print(f"Features: {n_kmers:,}; samples: {n_samples:,}; stored counts: {expected_nnz:,}")
print(f"Healthy: {N_H:,}; cancer: {N_C:,}")
print(f"Correction factors aligned: {len(correction_factor):,}")
print(f"Group sizes: healthy={N_H}, cancer={N_C}")

X = load_npz(matrix_file)
if X.format != "csr" or X.shape != (n_kmers, n_samples) or X.nnz != expected_nnz:
    raise ValueError("Loaded CSR matrix failed.")

csr_gib = (X.data.nbytes + X.indices.nbytes + X.indptr.nbytes) / 1024**3
print(f"Loaded CSR memory: {csr_gib:.2f} GB; dtype: {X.dtype}")

candidate_schema = pa.schema([
    ("row_idx", pa.int64()),
    ("kmer", pa.string()),
    ("n_healthy", pa.int32()),
    ("n_cancer", pa.int32()),
    ("prevalence_healthy", pa.float32()),
    ("prevalence_cancer", pa.float32()),
    ("delta_prevalence_cancer_minus_healthy", pa.float32()),
    ("raw_count_healthy", pa.float64()),
    ("raw_total_reads_healthy", pa.float64()),
    ("mean_raw_count_healthy", pa.float64()),
    ("raw_count_cancer", pa.float64()),
    ("raw_total_reads_cancer", pa.float64()),
    ("mean_raw_count_cancer", pa.float64()),
    ("mean_corrected_count_healthy", pa.float32()),
    ("mean_corrected_count_cancer", pa.float32()),
    ("abs_delta_abandance", pa.float64()),
    ("log2_corrected_count_fold_change_cancer_vs_healthy", pa.float32()),
    ("cancer_prevalence_candidate", pa.bool_()),
    ("healthy_prevalence_candidate", pa.bool_()),
    ("abundance_candidate", pa.bool_()),
    ("pattern", pa.string()),
])

summary = {
    "n_kmers": n_kmers,
    "n_samples": n_samples,
    "n_healthy": N_H,
    "n_cancer": N_C,
    "min_count": MIN_COUNT,
    "min_target_prevalence": MIN_TARGET_PREVALENCE,
    "min_delta_prevalence": MIN_DELTA_PREVALENCE,
    "min_target_samples": MIN_TARGET_SAMPLES,
    "min_abs_log2_corrected_count_fold_change": MIN_ABS_LOG2_CORRECTED_FOLD_CHANGE,
    "correction_factor_source": str(LABEL_FILE),
    "correction_factor_min": float(correction_factor.min()),
    "correction_factor_max": float(correction_factor.max()),
    "features_present_healthy": 0,
    "features_present_cancer": 0,
    "features_present_both": 0,
    "cancer_prevalence_candidates": 0,
    "healthy_prevalence_candidates": 0,
    "abundance_candidates": 0,
    "candidate_rows_written": 0,
}

index_reader = pq.ParquetFile(index_file)
if index_reader.metadata.num_rows != n_kmers:
    raise ValueError("kmer_index.parquet row count does not match manifest.")

start = 0
with pq.ParquetWriter(CANDIDATE_FILE, candidate_schema, compression="zstd") as writer:
    for batch in tqdm(
        index_reader.iter_batches(batch_size=BATCH_SIZE, columns=["row_idx", "kmer"]),
        total=(n_kmers + BATCH_SIZE - 1) // BATCH_SIZE,
        desc="Scanning k-mers",
        unit="batch",
    ):
        batch_n = batch.num_rows
        end = start + batch_n
        row_ids = batch.column(0).to_numpy(zero_copy_only=False)
        if not np.array_equal(row_ids, np.arange(start, end)):
            raise ValueError(f"K-mer index rows are not contiguous at row {start}.")

        lo, hi = int(X.indptr[start]), int(X.indptr[end])
        indptr = X.indptr[start:end + 1] - lo
        cols = X.indices[lo:hi]
        counts = X.data[lo:hi]
        sample_is_healthy = healthy_columns[cols]
        sample_is_cancer = cancer_columns[cols]
        present = counts >= MIN_COUNT

        n_h = csr_row_sum(sample_is_healthy & present, indptr).astype(np.int32)
        n_c = csr_row_sum(sample_is_cancer & present, indptr).astype(np.int32)
        p_h = n_h.astype(np.float64) / N_H
        p_c = n_c.astype(np.float64) / N_C
        delta = p_c - p_h

        corrected_counts = (
            counts.astype(np.float64, copy=False)
            / correction_factor[cols]
        )
        raw_count_healthy = csr_row_sum(counts * (sample_is_healthy & present), indptr)
        raw_count_cancer = csr_row_sum(counts * (sample_is_cancer & present), indptr)
        raw_total_reads = get_total_reads_for_sample_filter(sample_is_healthy & present)
        raw_total_reads_cancer = get_total_reads_for_sample_filter(sample_is_cancer & present)

        mean_raw_h = raw_total_reads / N_H
        mean_raw_c = raw_total_reads_cancer / N_C

        mean_corrected_h = csr_row_sum(
            corrected_counts * (sample_is_healthy & present), indptr
        ) / N_H
        mean_corrected_c = csr_row_sum(
            corrected_counts * (sample_is_cancer & present), indptr
        ) / N_C
        abs_delta_abandance = np.abs(mean_corrected_c - mean_corrected_h)
        log2_corrected_fc = np.log2(
            (mean_corrected_c + CORRECTED_COUNT_PSEUDOCOUNT)
            / (mean_corrected_h + CORRECTED_COUNT_PSEUDOCOUNT)
        )

        cancer_prevalence = (
            (n_c >= MIN_TARGET_SAMPLES)
            & (p_c >= MIN_TARGET_PREVALENCE)
            & (delta >= MIN_DELTA_PREVALENCE)
        )
        healthy_prevalence = (
            (n_h >= MIN_TARGET_SAMPLES)
            & (p_h >= MIN_TARGET_PREVALENCE)
            & (delta <= -MIN_DELTA_PREVALENCE)
        )
        abundance_candidate = (
            (np.maximum(n_h, n_c) >= MIN_ABUNDANCE_SUPPORT)
            & (np.abs(log2_corrected_fc) >= MIN_ABS_LOG2_CORRECTED_FOLD_CHANGE)
        )
        selected = cancer_prevalence | healthy_prevalence | abundance_candidate

        summary["features_present_healthy"] += int(np.count_nonzero(n_h))
        summary["features_present_cancer"] += int(np.count_nonzero(n_c))
        summary["features_present_both"] += int(np.count_nonzero((n_h > 0) & (n_c > 0)))
        summary["cancer_prevalence_candidates"] += int(cancer_prevalence.sum())
        summary["healthy_prevalence_candidates"] += int(healthy_prevalence.sum())
        summary["abundance_candidates"] += int(abundance_candidate.sum())

        if np.any(selected):
            selected_idx = np.flatnonzero(selected)
            pattern = np.where(
                cancer_prevalence[selected_idx],
                "cancer_prevalence_enriched",
                np.where(
                    healthy_prevalence[selected_idx],
                    "healthy_prevalence_enriched",
                    np.where(log2_corrected_fc[selected_idx] > 0,
                             "cancer_abundance_enriched",
                             "healthy_abundance_enriched"),
                ),
            )
            table = pa.Table.from_pydict({
                "row_idx": row_ids[selected_idx],
                "kmer": batch.column(1).take(pa.array(selected_idx, type=pa.int64())),
                "n_healthy": n_h[selected_idx],
                "n_cancer": n_c[selected_idx],
                "prevalence_healthy": p_h[selected_idx].astype(np.float32),
                "prevalence_cancer": p_c[selected_idx].astype(np.float32),
                "delta_prevalence_cancer_minus_healthy": delta[selected_idx].astype(np.float32),
                "raw_total_reads_healthy": raw_total_reads[selected_idx].astype(np.float64),
                "raw_total_reads_cancer": raw_total_reads_cancer[selected_idx].astype(np.float64),
                "raw_count_healthy": raw_count_healthy[selected_idx],
                "mean_raw_count_healthy": mean_raw_h[selected_idx],
                "raw_count_cancer": raw_count_cancer[selected_idx],
                "mean_raw_count_cancer": mean_raw_c[selected_idx],
                "mean_corrected_count_healthy": mean_corrected_h[selected_idx].astype(np.float32),
                "mean_corrected_count_cancer": mean_corrected_c[selected_idx].astype(np.float32),
                "abs_delta_abandance": abs_delta_abandance[selected_idx],
                "log2_corrected_count_fold_change_cancer_vs_healthy": log2_corrected_fc[selected_idx].astype(np.float32),
                "cancer_prevalence_candidate": cancer_prevalence[selected_idx],
                "healthy_prevalence_candidate": healthy_prevalence[selected_idx],
                "abundance_candidate": abundance_candidate[selected_idx],
                "pattern": pattern,
            }, schema=candidate_schema)
            writer.write_table(table)
            summary["candidate_rows_written"] += len(selected_idx)

        start = end
        if start % (BATCH_SIZE * 20) == 0:
            gc.collect()

if start != n_kmers:
    raise ValueError(f"Processed {start:,} of {n_kmers:,} k-mer rows.")

with SUMMARY_FILE.open("w") as stream:
    json.dump(summary, stream, indent=2)

print(f"\nCandidate k-mers: {summary['candidate_rows_written']:,}")
print(f"  Cancer prevalence enriched: {summary['cancer_prevalence_candidates']:,}")
print(f"  Healthy prevalence enriched: {summary['healthy_prevalence_candidates']:,}")
print(f"  Abundance candidates: {summary['abundance_candidates']:,}")
print(f"Candidate table: {CANDIDATE_FILE}")
print(f"Run summary:     {SUMMARY_FILE}")