# function to check the location (chromosome arm, start location of the reads that contains a given kmer
# in a .bam found at a bam_path. then loop over many bam files to compile a table of the result
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pysam
from pathlib import Path
import gc
import json
import os

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.sparse import load_npz
from scipy.stats import ttest_ind
from tqdm.auto import tqdm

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



# load the top_by_abundance from the saved csv
top_by_abundance = pd.read_csv("../data/top_by_abandance.csv")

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

# PARAM to adjust
BATCH_SIZE = 50_000
MIN_COUNT = 2
MIN_TARGET_PREVALENCE = 0.10
MIN_DELTA_PREVALENCE = 0.15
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


def load_cytobands(path):
    table = pd.read_csv(
        path, sep="\t", header=None,
        names=["chrom", "start", "end", "band", "stain"],
    )
    index = {}
    for chrom, group in table.groupby("chrom", sort=False):
        group = group.sort_values("start")
        index[chrom.removeprefix("chr")] = (
            group["start"].tolist(),
            list(zip(group["end"], group["band"], group["stain"])),
        )
    return index


def chromosome_arm(chrom, start, cytobands):
    chrom_key = chrom.removeprefix("chr")
    if chrom_key not in cytobands:
        return None

    starts, bands = cytobands[chrom_key]
    i = bisect_right(starts, start) - 1
    if i < 0:
        return None

    end, band, stain = bands[i]
    if start >= end:
        return None
    if stain == "acen":
        return "centromere"
    if isinstance(band, str) and band.startswith(("p", "q")):
        return f"chr{chrom_key}{band[0]}"
    return None


import csv
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from threading import Lock

RC_TABLE = str.maketrans("ACGT", "TGCA")


def find_kmers_in_bam(bam_path, patterns, cytobands, min_mapq=30):
    """Yield one row per primary alignment and matching k-mer."""
    bam_name = Path(bam_path).name

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            mapq = read.mapping_quality
            if mapq < min_mapq:
                continue

            seq = read.query_sequence
            if not seq:
                continue

            for kmer, rc in patterns:
                if kmer in seq or rc in seq:
                    start = read.reference_start
                    yield (
                        bam_name, kmer,
                        chromosome_arm(read.reference_name, start, cytobands),
                        start, "-" if read.is_reverse else "+", mapq,
                    )


cytobands = load_cytobands("../data/cytoBand.txt.gz")
bam_paths = sorted(Path("../../bams/").glob("*.bam"))[3:4]
if not bam_paths:
    raise FileNotFoundError("No BAM files found under ../../bams/")

kmers = list(dict.fromkeys(k.upper() for k in top_by_abundance["kmer"].head(1000)))
if any(not k or set(k) - set("ACGT") for k in kmers):
    raise ValueError("Each k-mer must contain only A, C, G, and T")

patterns = [(k, k.translate(RC_TABLE)[::-1]) for k in kmers]
columns = ["bam", "kmer", "chromosome_arm", "read_start", "strand", "mapq"]

output_path = Path("../results/kmer_read_locations_1000.tsv")
write_lock = Lock()

with output_path.open("w", encoding="utf-8", newline="") as output:
    writer = csv.writer(output, delimiter="\t")
    writer.writerow(columns)
    output.flush()

    def scan_and_write(bam_path):
        rows = find_kmers_in_bam(bam_path, patterns, cytobands, min_mapq=20)
        seen = set()
        while batch := list(islice(rows, 1000)):
            unique_rows = []
            for row in batch:
                if row not in seen:
                    seen.add(row)
                    unique_rows.append(row)
            if not unique_rows:
                continue
            with write_lock:
                writer.writerows(unique_rows)
                output.flush()

    with ThreadPoolExecutor(max_workers=32) as pool:
        for _ in pool.map(scan_and_write, bam_paths):
            pass
 