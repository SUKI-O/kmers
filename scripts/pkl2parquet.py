from pathlib import Path
import argparse
import gc
import os
import pickle

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from joblib import Parallel, delayed


def valid_parquet(path):
    """
    Return True if a Parquet file exists and its metadata can be read.
    """
    path = Path(path)

    if not path.exists():
        return False

    try:
        pf = pq.ParquetFile(path)
        _ = pf.metadata.num_rows
        return True
    except Exception:
        return False


def pickle_dict_to_parquet(
    pickle_path,
    parquet_path,
    batch_size=100_000,
    overwrite=False,
):
    """
    Convert one pickle Counter/dict of:
        {kmer: count, ...}

    into a Parquet file with columns:
        kmer, count

    Notes
    -----
    - The pickle dictionary itself must still be loaded into memory.
    - Parquet writing is performed in batches to reduce additional peak memory.
    - Output is first written to a temporary file and atomically renamed only
      after a successful write.
    """

    pickle_path = Path(pickle_path)
    parquet_path = Path(parquet_path)
    tmp_path = Path(str(parquet_path) + ".tmp")

    if not pickle_path.exists():
        return {
            "file_name": pickle_path.name,
            "kmer_count": None,
            "status": "input_file_missing",
        }

    if not overwrite and valid_parquet(parquet_path):
        pf = pq.ParquetFile(parquet_path)
        n_kmers = pf.metadata.num_rows

        print(
            f"SKIP: {parquet_path.name} already exists "
            f"({n_kmers:,} rows)",
            flush=True,
        )

        return {
            "file_name": pickle_path.name,
            "kmer_count": n_kmers,
            "status": "already_exists",
        }

    if overwrite and parquet_path.exists():
        parquet_path.unlink()

    if tmp_path.exists():
        tmp_path.unlink()

    count_dict = None
    writer = None

    try:
        print(f"Loading: {pickle_path.name}", flush=True)

        with open(pickle_path, "rb") as f:
            count_dict = pickle.load(f)

        n_kmers = len(count_dict)

        print(
            f"{pickle_path.name}: {n_kmers:,} distinct k-mers",
            flush=True,
        )

        schema = pa.schema([
            ("kmer", pa.string()),
            ("count", pa.int64()),
        ])

        writer = pq.ParquetWriter(
            tmp_path,
            schema=schema,
            compression="zstd",
        )

        kmers = []
        counts = []

        for kmer, count in count_dict.items():
            kmers.append(kmer)
            counts.append(count)

            if len(kmers) >= batch_size:
                table = pa.Table.from_arrays(
                    [
                        pa.array(kmers, type=pa.string()),
                        pa.array(counts, type=pa.int64()),
                    ],
                    schema=schema,
                )

                writer.write_table(table)

                del table
                kmers.clear()
                counts.clear()

        if kmers:
            table = pa.Table.from_arrays(
                [
                    pa.array(kmers, type=pa.string()),
                    pa.array(counts, type=pa.int64()),
                ],
                schema=schema,
            )

            writer.write_table(table)
            del table

        writer.close()
        writer = None

        # Atomic rename: incomplete jobs leave only the .tmp file.
        os.replace(tmp_path, parquet_path)

        print(
            f"FINISHED: {pickle_path.name}: {n_kmers:,} k-mers",
            flush=True,
        )

        return {
            "file_name": pickle_path.name,
            "kmer_count": n_kmers,
            "status": "success",
        }

    except Exception as e:
        print(
            f"FAILED: {pickle_path.name}: "
            f"{type(e).__name__}: {e}",
            flush=True,
        )

        if writer is not None:
            try:
                writer.close()
            except Exception:
                pass

        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except Exception:
                pass

        return {
            "file_name": pickle_path.name,
            "kmer_count": None,
            "status": f"failed: {type(e).__name__}: {e}",
        }

    finally:
        if count_dict is not None:
            del count_dict

        gc.collect()


def process_file(
    filename,
    cancer_status,
    input_dir,
    output_dir,
    batch_size=100_000,
    overwrite=False,
):
    """
    Convert one sample and attach the cancer/normal label to the result record.
    """
    input_path = Path(input_dir) / filename
    output_path = Path(output_dir) / f"{input_path.stem}.parquet"

    result = pickle_dict_to_parquet(
        input_path,
        output_path,
        batch_size=batch_size,
        overwrite=overwrite,
    )

    result["cancer_status"] = int(cancer_status)
    return result


def build_jobs_from_labels(
    labels_path,
    sample_column="sdfsd",
    status_column="Cancer_Status",
):
    """
    Build (pickle_filename, binary_status) jobs from the labels CSV.

    Healthy Control -> 0
    Everything else -> 1
    """
    labels = pd.read_csv(labels_path)

    labels[status_column] = (
        labels[status_column]
        .astype(str)
        .str.replace("Healthy control", "Healthy Control", regex=False)
        .str.strip()
    )

    labels["y"] = (
        labels[status_column] != "Healthy Control"
    ).astype(int)

    sample_names = (
        labels[sample_column]
        .astype(str)
        .str.replace("_comb", "", regex=False)
        .str.strip()
    )

    sample_dict_paths = sample_names + ".hg38.RG.pkl"

    jobs = list(
        zip(
            sample_dict_paths.tolist(),
            labels["y"].tolist(),
        )
    )

    return jobs


def choose_n_jobs(requested_n_jobs):
    """
    Choose worker count.

    If --n-jobs is provided, use it.
    Otherwise use SLURM_CPUS_PER_TASK when available, capped at 4 by default
    to avoid excessive memory usage for large pickle dictionaries.
    """
    if requested_n_jobs is not None:
        return requested_n_jobs

    slurm_cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", 4))
    return min(slurm_cpus, 4)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Convert large per-sample k-mer Counter pickle files "
            "to Parquet in parallel with conservative memory usage."
        )
    )

    parser.add_argument(
        "--labels",
        default="../data/20261026.labels.csv",
        help="CSV containing sample names and cancer status.",
    )

    parser.add_argument(
        "--input-dir",
        default="../data/counts_dict",
        help="Directory containing pickle Counter files.",
    )

    parser.add_argument(
        "--output-dir",
        default="../data/counts_parquet",
        help="Directory for Parquet output files.",
    )

    parser.add_argument(
        "--sample-column",
        default="sdfsd",
        help="Sample-name column in labels CSV.",
    )

    parser.add_argument(
        "--status-column",
        default="Cancer_Status",
        help="Cancer-status column in labels CSV.",
    )

    parser.add_argument(
        "--batch-size",
        type=int,
        default=100_000,
        help="Rows per Arrow/Parquet write batch.",
    )

    parser.add_argument(
        "--n-jobs",
        type=int,
        default=None,
        help="Number of parallel workers. Default: min(SLURM_CPUS_PER_TASK, 4).",
    )

    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite valid existing Parquet files.",
    )

    parser.add_argument(
        "--summary",
        default="pkl2parquet_results.csv",
        help="CSV file for conversion results.",
    )

    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    jobs = build_jobs_from_labels(
        args.labels,
        sample_column=args.sample_column,
        status_column=args.status_column,
    )

    n_jobs = choose_n_jobs(args.n_jobs)

    print(f"Total samples: {len(jobs):,}", flush=True)
    print(f"Workers: {n_jobs}", flush=True)
    print(f"Batch size: {args.batch_size:,}", flush=True)
    print(f"Input directory: {input_dir}", flush=True)
    print(f"Output directory: {output_dir}", flush=True)

    results = Parallel(
        n_jobs=n_jobs,
        backend="loky",
        verbose=10,
        pre_dispatch=n_jobs,
    )(
        delayed(process_file)(
            filename,
            status,
            input_dir,
            output_dir,
            batch_size=args.batch_size,
            overwrite=args.overwrite,
        )
        for filename, status in jobs
    )

    results_df = pd.DataFrame(results)

    summary_path = Path(args.summary)
    results_df.to_csv(summary_path, index=False)

    print("\nConversion summary:", flush=True)
    print(
        results_df["status"]
        .value_counts(dropna=False)
        .to_string(),
        flush=True,
    )

    print(
        f"\nResults written to: {summary_path}",
        flush=True,
    )


if __name__ == "__main__":
    main()
