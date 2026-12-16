#!/usr/bin/env python3
"""Build the candidate k-mer table from an unsharded CSR count matrix."""

from __future__ import annotations

import argparse
import gc
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.sparse import load_npz
from tqdm.auto import tqdm


CANDIDATE_SCHEMA = pa.schema(
    [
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
        (
            "log2_corrected_count_fold_change_cancer_vs_healthy",
            pa.float32(),
        ),
        ("cancer_prevalence_candidate", pa.bool_()),
        ("healthy_prevalence_candidate", pa.bool_()),
        ("abundance_candidate", pa.bool_()),
        ("pattern", pa.string()),
    ]
)


def parse_args() -> argparse.Namespace:
    script_root = Path(__file__).resolve().parents[2]
    project_root = script_root.parent
    default_csr_root = script_root / "results" / "CSR_batched"
    default_output = (
        default_csr_root / "analysis_distribution_patterns" / "candidate_kmers.parquet"
    )

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csr-root", type=Path, default=default_csr_root)
    parser.add_argument(
        "--labels", type=Path, default=project_root / "data" / "20261026.labels.csv"
    )
    parser.add_argument(
        "--bam-stats", type=Path, default=project_root / "data" / "bam_stats.csv"
    )
    parser.add_argument("--output", type=Path, default=default_output)
    parser.add_argument(
        "--summary",
        type=Path,
        default=None,
        help="Default: analysis_summary.json next to --output.",
    )
    parser.add_argument("--batch-size", type=int, default=50_000)
    parser.add_argument("--min-count", type=int, default=2)
    parser.add_argument("--min-target-prevalence", type=float, default=0.10)
    parser.add_argument("--min-delta-prevalence", type=float, default=0.10)
    parser.add_argument("--min-target-samples", type=int, default=5)
    parser.add_argument("--min-abundance-support", type=int, default=5)
    parser.add_argument(
        "--min-abs-log2-corrected-fold-change", type=float, default=2.0
    )
    parser.add_argument("--corrected-count-pseudocount", type=float, default=0.1)
    return parser.parse_args()


def validate_args(args: argparse.Namespace) -> None:
    if args.batch_size <= 0:
        raise ValueError("--batch-size must be greater than zero.")
    if args.min_count < 0:
        raise ValueError("--min-count must be non-negative.")
    for name in ("min_target_prevalence", "min_delta_prevalence"):
        value = getattr(args, name)
        if not 0 <= value <= 1:
            raise ValueError(f"--{name.replace('_', '-')} must be between 0 and 1.")
    if args.min_target_samples < 1 or args.min_abundance_support < 1:
        raise ValueError("Sample-support thresholds must be at least one.")
    if args.min_abs_log2_corrected_fold_change < 0:
        raise ValueError("The absolute log2 fold-change threshold must be non-negative.")
    if args.corrected_count_pseudocount <= 0:
        raise ValueError("--corrected-count-pseudocount must be greater than zero.")


def csr_row_sum(values: np.ndarray, indptr: np.ndarray) -> np.ndarray:
    """Sum each CSR row, including empty rows, without densifying."""
    dtype = np.float64 if np.issubdtype(values.dtype, np.floating) else np.uint64
    cumulative = np.empty(values.size + 1, dtype=dtype)
    cumulative[0] = 0
    np.cumsum(values, dtype=dtype, out=cumulative[1:])
    return cumulative[indptr[1:]] - cumulative[indptr[:-1]]


def load_labels(path: Path) -> pd.DataFrame:
    labels = pd.read_csv(path)
    required = {"sdfsd", "Cancer_Status", "correction_factor"}
    missing = required.difference(labels.columns)
    if missing:
        raise ValueError(f"Missing label columns: {sorted(missing)}")

    labels["sample_name"] = (
        labels["sdfsd"].astype("string").str.replace("_comb", "", regex=False).str.strip()
    )
    if labels["sample_name"].isna().any() or labels["sample_name"].duplicated().any():
        raise ValueError("Label sample names must be present and unique.")

    status = labels["Cancer_Status"].astype("string").str.strip().str.lower()
    if status.isna().any():
        raise ValueError("Cancer_Status contains missing values.")
    labels["y"] = (status != "healthy control").astype(np.int8)
    labels["correction_factor"] = pd.to_numeric(
        labels["correction_factor"], errors="raise"
    )
    factors = labels["correction_factor"].to_numpy(dtype=np.float64)
    if np.any(~np.isfinite(factors)) or np.any(factors <= 0):
        raise ValueError("Correction factors must be finite and greater than zero.")
    return labels


def align_samples(
    csr_root: Path, labels_path: Path, bam_stats_path: Path, n_samples: int
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, np.ndarray]:
    samples = pd.read_parquet(csr_root / "sample_index.parquet")
    required_sample_columns = {"sample_id", "col_idx"}
    missing = required_sample_columns.difference(samples.columns)
    if missing:
        raise ValueError(f"Missing sample-index columns: {sorted(missing)}")
    if len(samples) != n_samples:
        raise ValueError("sample_index.parquet row count does not match the CSR matrix.")

    samples["sample_name"] = (
        samples["sample_id"]
        .astype("string")
        .str.replace(r"\.hg38\.RG$", "", regex=True)
        .str.strip()
    )
    if samples["sample_name"].isna().any() or samples["sample_name"].duplicated().any():
        raise ValueError("CSR sample names must be present and unique.")

    labels = load_labels(labels_path)
    samples = (
        samples.merge(
            labels[["sample_name", "y", "correction_factor"]],
            on="sample_name",
            how="left",
            validate="one_to_one",
        )
        .sort_values("col_idx")
        .reset_index(drop=True)
    )
    if not np.array_equal(samples["col_idx"].to_numpy(), np.arange(n_samples)):
        raise ValueError("sample_index.parquet col_idx must be exactly 0..n_samples-1.")
    if samples[["y", "correction_factor"]].isna().any().any():
        missing_names = samples.loc[samples["y"].isna(), "sample_name"].tolist()
        raise ValueError(f"Labels are missing CSR samples: {missing_names[:5]}")

    y = samples["y"].to_numpy(dtype=np.int8)
    if not np.isin(y, [0, 1]).all():
        raise ValueError("Aligned labels must contain only healthy=0 and cancer=1.")
    correction_factor = samples["correction_factor"].to_numpy(dtype=np.float64)

    bam_stats = pd.read_csv(bam_stats_path)
    required_bam_columns = {"File Name", "Total Reads"}
    missing = required_bam_columns.difference(bam_stats.columns)
    if missing:
        raise ValueError(f"Missing BAM-stat columns: {sorted(missing)}")
    bam_stats["sample_name"] = (
        bam_stats["File Name"]
        .astype("string")
        .str.replace(".hg38.RG.bam", "", regex=False)
        .str.strip()
    )
    if bam_stats["sample_name"].isna().any() or bam_stats["sample_name"].duplicated().any():
        raise ValueError("BAM-stat sample names must be present and unique.")
    bam_stats["Total Reads"] = pd.to_numeric(bam_stats["Total Reads"], errors="raise")

    bam_by_sample = bam_stats.set_index("sample_name")
    missing_bam = samples.loc[
        ~samples["sample_name"].isin(bam_by_sample.index), "sample_name"
    ].tolist()
    if missing_bam:
        raise ValueError(f"BAM stats are missing CSR samples: {missing_bam[:5]}")
    bam_total_reads = bam_by_sample.reindex(samples["sample_name"])[
        "Total Reads"
    ].to_numpy(dtype=np.float64)
    if np.any(~np.isfinite(bam_total_reads)) or np.any(bam_total_reads < 0):
        raise ValueError("BAM Total Reads must be finite and non-negative.")

    return samples, y, correction_factor, bam_total_reads


def build_candidate_table(args: argparse.Namespace) -> dict[str, object]:
    csr_root = args.csr_root.resolve()
    labels_path = args.labels.resolve()
    bam_stats_path = args.bam_stats.resolve()
    output_path = args.output.resolve()
    summary_path = (
        args.summary.resolve()
        if args.summary is not None
        else output_path.with_name("analysis_summary.json")
    )

    manifest_path = csr_root / "manifest.json"
    index_path = csr_root / "kmer_index.parquet"
    matrix_path = csr_root / "kmer_counts_csr.npz"
    sample_index_path = csr_root / "sample_index.parquet"
    for path in (
        manifest_path,
        index_path,
        matrix_path,
        sample_index_path,
        labels_path,
        bam_stats_path,
    ):
        if not path.is_file():
            raise FileNotFoundError(f"Required input not found: {path}")

    with manifest_path.open() as stream:
        metadata = json.load(stream)
    if metadata.get("sharded"):
        raise ValueError("This script requires the unsharded CSR layout.")
    n_kmers, n_samples = map(int, metadata["shape"])
    expected_nnz = int(metadata["nnz"])

    samples, y, correction_factor, bam_total_reads = align_samples(
        csr_root, labels_path, bam_stats_path, n_samples
    )
    healthy_columns = y == 0
    cancer_columns = y == 1
    n_healthy = int(healthy_columns.sum())
    n_cancer = int(cancer_columns.sum())
    if not n_healthy or not n_cancer:
        raise ValueError("Both healthy and cancer samples are required.")
    total_bam_reads_healthy = float(bam_total_reads[healthy_columns].sum())
    total_bam_reads_cancer = float(bam_total_reads[cancer_columns].sum())

    print(f"CSR input: {csr_root}", flush=True)
    print(f"Labels:    {labels_path}", flush=True)
    print(f"BAM stats: {bam_stats_path}", flush=True)
    print(f"Output:    {output_path}", flush=True)
    print(
        f"Features: {n_kmers:,}; samples: {n_samples:,}; stored counts: {expected_nnz:,}",
        flush=True,
    )
    print(f"Healthy: {n_healthy:,}; cancer: {n_cancer:,}", flush=True)

    matrix = load_npz(matrix_path)
    if (
        matrix.format != "csr"
        or matrix.shape != (n_kmers, n_samples)
        or matrix.nnz != expected_nnz
    ):
        raise ValueError("Loaded CSR matrix does not match the manifest.")
    if not matrix.has_canonical_format:
        raise ValueError(
            "CSR rows must contain sorted, unique sample columns; duplicate columns "
            "would count a sample's BAM reads more than once."
        )
    csr_gib = (matrix.data.nbytes + matrix.indices.nbytes + matrix.indptr.nbytes) / 1024**3
    print(f"Loaded CSR memory: {csr_gib:.2f} GiB; dtype: {matrix.dtype}", flush=True)

    index_reader = pq.ParquetFile(index_path)
    if index_reader.metadata.num_rows != n_kmers:
        raise ValueError("kmer_index.parquet row count does not match the manifest.")

    summary: dict[str, object] = {
        "n_kmers": n_kmers,
        "n_samples": n_samples,
        "n_healthy": n_healthy,
        "n_cancer": n_cancer,
        "min_count": args.min_count,
        "min_target_prevalence": args.min_target_prevalence,
        "min_delta_prevalence": args.min_delta_prevalence,
        "min_target_samples": args.min_target_samples,
        "min_abundance_support": args.min_abundance_support,
        "min_abs_log2_corrected_count_fold_change": (
            args.min_abs_log2_corrected_fold_change
        ),
        "corrected_count_pseudocount": args.corrected_count_pseudocount,
        "correction_factor_source": str(labels_path),
        "correction_factor_min": float(correction_factor.min()),
        "correction_factor_max": float(correction_factor.max()),
        "bam_total_reads_source": str(bam_stats_path),
        "raw_total_reads_semantics": (
            "sum of BAM Total Reads across samples where the k-mer count is at least min_count"
        ),
        "total_bam_reads_healthy": total_bam_reads_healthy,
        "total_bam_reads_cancer": total_bam_reads_cancer,
        "features_present_healthy": 0,
        "features_present_cancer": 0,
        "features_present_both": 0,
        "cancer_prevalence_candidates": 0,
        "healthy_prevalence_candidates": 0,
        "abundance_candidates": 0,
        "candidate_rows_written": 0,
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = output_path.with_name(f".{output_path.name}.tmp-{os.getpid()}")
    start = 0
    try:
        with pq.ParquetWriter(
            temporary_output, CANDIDATE_SCHEMA, compression="zstd"
        ) as writer:
            batches = index_reader.iter_batches(
                batch_size=args.batch_size, columns=["row_idx", "kmer"]
            )
            for batch in tqdm(
                batches,
                total=(n_kmers + args.batch_size - 1) // args.batch_size,
                desc="Scanning k-mers",
                unit="batch",
            ):
                batch_n = batch.num_rows
                end = start + batch_n
                row_ids = batch.column(0).to_numpy(zero_copy_only=False)
                if not np.array_equal(row_ids, np.arange(start, end)):
                    raise ValueError(f"K-mer index rows are not contiguous at row {start}.")

                lo, hi = int(matrix.indptr[start]), int(matrix.indptr[end])
                indptr = matrix.indptr[start : end + 1] - lo
                columns = matrix.indices[lo:hi]
                counts = matrix.data[lo:hi]
                present = counts >= args.min_count
                healthy_present = healthy_columns[columns] & present
                cancer_present = cancer_columns[columns] & present

                n_h = csr_row_sum(healthy_present, indptr).astype(np.int32)
                n_c = csr_row_sum(cancer_present, indptr).astype(np.int32)
                prevalence_h = n_h.astype(np.float64) / n_healthy
                prevalence_c = n_c.astype(np.float64) / n_cancer
                delta = prevalence_c - prevalence_h

                raw_count_h = csr_row_sum(counts * healthy_present, indptr)
                raw_count_c = csr_row_sum(counts * cancer_present, indptr)
                mean_raw_h = raw_count_h.astype(np.float64) / n_healthy
                mean_raw_c = raw_count_c.astype(np.float64) / n_cancer

                bam_reads_by_entry = bam_total_reads[columns]
                raw_total_reads_h = csr_row_sum(
                    bam_reads_by_entry * healthy_present, indptr
                )
                raw_total_reads_c = csr_row_sum(
                    bam_reads_by_entry * cancer_present, indptr
                )
                if (
                    np.any(raw_total_reads_h > total_bam_reads_healthy)
                    or np.any(raw_total_reads_c > total_bam_reads_cancer)
                    or np.any((n_h == 0) & (raw_total_reads_h != 0))
                    or np.any((n_c == 0) & (raw_total_reads_c != 0))
                ):
                    raise ValueError("Invalid per-k-mer BAM read totals detected.")

                corrected_counts = (
                    counts.astype(np.float64, copy=False) / correction_factor[columns]
                )
                mean_corrected_h = (
                    csr_row_sum(corrected_counts * healthy_present, indptr) / n_healthy
                )
                mean_corrected_c = (
                    csr_row_sum(corrected_counts * cancer_present, indptr) / n_cancer
                )
                abs_delta_abundance = np.abs(mean_corrected_c - mean_corrected_h)
                log2_corrected_fc = np.log2(
                    (mean_corrected_c + args.corrected_count_pseudocount)
                    / (mean_corrected_h + args.corrected_count_pseudocount)
                )

                cancer_prevalence = (
                    (n_c >= args.min_target_samples)
                    & (prevalence_c >= args.min_target_prevalence)
                    & (delta >= args.min_delta_prevalence)
                )
                healthy_prevalence = (
                    (n_h >= args.min_target_samples)
                    & (prevalence_h >= args.min_target_prevalence)
                    & (delta <= -args.min_delta_prevalence)
                )
                abundance_candidate = (
                    (np.maximum(n_h, n_c) >= args.min_abundance_support)
                    & (
                        np.abs(log2_corrected_fc)
                        >= args.min_abs_log2_corrected_fold_change
                    )
                )
                selected = cancer_prevalence | healthy_prevalence | abundance_candidate

                summary["features_present_healthy"] += int(np.count_nonzero(n_h))
                summary["features_present_cancer"] += int(np.count_nonzero(n_c))
                summary["features_present_both"] += int(
                    np.count_nonzero((n_h > 0) & (n_c > 0))
                )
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
                            np.where(
                                log2_corrected_fc[selected_idx] > 0,
                                "cancer_abundance_enriched",
                                "healthy_abundance_enriched",
                            ),
                        ),
                    )
                    table = pa.Table.from_pydict(
                        {
                            "row_idx": row_ids[selected_idx],
                            "kmer": batch.column(1).take(
                                pa.array(selected_idx, type=pa.int64())
                            ),
                            "n_healthy": n_h[selected_idx],
                            "n_cancer": n_c[selected_idx],
                            "prevalence_healthy": prevalence_h[selected_idx].astype(
                                np.float32
                            ),
                            "prevalence_cancer": prevalence_c[selected_idx].astype(
                                np.float32
                            ),
                            "delta_prevalence_cancer_minus_healthy": delta[
                                selected_idx
                            ].astype(np.float32),
                            "raw_count_healthy": raw_count_h[selected_idx].astype(
                                np.float64
                            ),
                            "raw_total_reads_healthy": raw_total_reads_h[selected_idx],
                            "mean_raw_count_healthy": mean_raw_h[selected_idx],
                            "raw_count_cancer": raw_count_c[selected_idx].astype(
                                np.float64
                            ),
                            "raw_total_reads_cancer": raw_total_reads_c[selected_idx],
                            "mean_raw_count_cancer": mean_raw_c[selected_idx],
                            "mean_corrected_count_healthy": mean_corrected_h[
                                selected_idx
                            ].astype(np.float32),
                            "mean_corrected_count_cancer": mean_corrected_c[
                                selected_idx
                            ].astype(np.float32),
                            "abs_delta_abandance": abs_delta_abundance[selected_idx],
                            "log2_corrected_count_fold_change_cancer_vs_healthy": (
                                log2_corrected_fc[selected_idx].astype(np.float32)
                            ),
                            "cancer_prevalence_candidate": cancer_prevalence[
                                selected_idx
                            ],
                            "healthy_prevalence_candidate": healthy_prevalence[
                                selected_idx
                            ],
                            "abundance_candidate": abundance_candidate[selected_idx],
                            "pattern": pattern,
                        },
                        schema=CANDIDATE_SCHEMA,
                    )
                    writer.write_table(table)
                    summary["candidate_rows_written"] += int(selected_idx.size)

                start = end
                if start % (args.batch_size * 20) == 0:
                    gc.collect()

        if start != n_kmers:
            raise ValueError(f"Processed {start:,} of {n_kmers:,} k-mer rows.")
        candidate_output = pq.ParquetFile(temporary_output)
        if not candidate_output.schema_arrow.equals(CANDIDATE_SCHEMA):
            raise ValueError("Candidate Parquet schema does not match the expected schema.")
        if candidate_output.metadata.num_rows != summary["candidate_rows_written"]:
            raise ValueError("Candidate Parquet row count does not match the run summary.")
        temporary_output.replace(output_path)
    finally:
        temporary_output.unlink(missing_ok=True)

    temporary_summary = summary_path.with_name(f".{summary_path.name}.tmp-{os.getpid()}")
    try:
        with temporary_summary.open("w") as stream:
            json.dump(summary, stream, indent=2)
            stream.write("\n")
        temporary_summary.replace(summary_path)
    finally:
        temporary_summary.unlink(missing_ok=True)
    # save summary as analysis_summary.json

    print(f"Candidate k-mers: {summary['candidate_rows_written']:,}", flush=True)
    print(f"Candidate table:  {output_path}", flush=True)
    print(f"Run summary:      {summary_path}", flush=True)
    return summary


def main() -> None:
    args = parse_args()
    validate_args(args)
    build_candidate_table(args)


if __name__ == "__main__":
    main()
