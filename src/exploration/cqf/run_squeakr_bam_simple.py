
#!/usr/bin/env python3
"""Build an exact Squeakr CQF from a BAM file and record benchmark metrics.

Examples:
    python run_squeakr_bam_simple.py --bam bams/S0470.555.hg38.RG.bam
    python run_squeakr_bam_simple.py --sample-index 1

Requires samtools, GNU time, and conda environment 'squeakr-env'.
"""

import argparse
import csv
import fcntl
import os
import shutil
import subprocess
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent

COLUMNS = [
    "timestamp_utc", "sample", "k", "mode", "status", "bam_mib",
    "fastq_mib", "bam_to_fastq_sec", "cqf_build_sec",
    "cqf_peak_rss_mib", "cqf_index_mib",
    "slurm_job_id", "slurm_task_id", "error",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build an exact Squeakr CQF from one BAM file"
    )

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--bam", type=Path)
    group.add_argument("--sample-index", type=int)

    parser.add_argument(
        "--csv", type=Path,
        default=ROOT / "data/subset_bam_files.csv"
    )
    parser.add_argument(
        "--bam-dir", type=Path,
        default=ROOT / "bams"
    )
    parser.add_argument(
        "--outdir", type=Path,
        default=ROOT / "hliu227/output"
    )
    parser.add_argument(
        "--log", type=Path,
        default=ROOT / "hliu227/logs/cqf_metrics.csv"
    )
    parser.add_argument("--k", type=int, default=21)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--log-slots", type=int)
    parser.add_argument("--squeakr", help="Path to Squeakr executable")
    parser.add_argument("--overwrite", action="store_true")

    args = parser.parse_args()

    if args.threads < 1:
        parser.error("--threads must be at least 1")

    if args.threads > 1 and args.log_slots is None:
        parser.error("Multithreaded Squeakr requires --log-slots")

    if args.log_slots is not None and args.log_slots < 1:
        parser.error("--log-slots must be at least 1")

    if not 1 <= args.k <= 32:
        parser.error("Exact Squeakr supports k between 1 and 32")

    return args


def samples_from_csv(csv_path):
    """Read BAM filenames from the subset CSV."""
    filenames = []

    with csv_path.open(newline="") as fh:
        for row in csv.reader(fh):
            for field in reversed(row):
                name = field.strip()
                if name.lower().endswith(".bam"):
                    filenames.append(Path(name).name)
                    break

    return filenames


def get_bam(args):
    """Select the BAM file, either directly or from the sample list."""
    if args.sample_index is not None:
        names = samples_from_csv(args.csv)

        if not 1 <= args.sample_index <= len(names):
            raise ValueError(
                f"Sample index must be between 1 and {len(names)}"
            )

        bam = args.bam_dir / names[args.sample_index - 1]
    else:
        bam = args.bam
        if not bam.is_absolute():
            bam = ROOT / bam

    bam = bam.resolve()

    if not bam.is_file():
        raise FileNotFoundError(f"BAM file not found: {bam}")

    return bam


def get_squeakr(path=None):
    """Locate Squeakr in the existing conda environment."""
    if path:
        executable = Path(path).expanduser().resolve()
        if not executable.is_file():
            raise FileNotFoundError(f"Squeakr not found: {executable}")
        return str(executable)

    result = subprocess.run(
        ["conda", "run", "-n", "squeakr-env", "which", "squeakr"],
        check=True,
        capture_output=True,
        text=True,
    )

    return result.stdout.strip().splitlines()[-1]


def append_csv(path, row):
    """Append metrics to the shared CSV, locking it for Slurm array jobs."""
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("a", newline="") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            writer = csv.writer(fh)

            if os.fstat(fh.fileno()).st_size == 0:
                writer.writerow(COLUMNS)

            writer.writerow([row.get(col, "") for col in COLUMNS])
            fh.flush()
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def main():
    args = parse_args()
    bam = get_bam(args)
    sample = bam.name

    if shutil.which("samtools") is None:
        raise RuntimeError("samtools not found on PATH")

    if not Path("/usr/bin/time").is_file():
        raise RuntimeError("GNU /usr/bin/time is required")

    squeakr = get_squeakr(args.squeakr)

    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    index = outdir / f"{bam.stem}.k{args.k}.exact.squeakr"

    if index.exists():
        if not args.overwrite:
            raise FileExistsError(
                f"Index already exists: {index}. Use --overwrite."
            )
        index.unlink()

    # Record the sample and Slurm job information along with the measurements.
    row = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(
            timespec="seconds"
        ),
        "sample": sample,
        "k": args.k,
        "mode": "exact",
        "status": "failed",
        "bam_mib": round(bam.stat().st_size / (1024 ** 2), 3),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
        "slurm_task_id": os.environ.get("SLURM_ARRAY_TASK_ID", ""),
    }

    # Intermediate FASTQ files can be large. Prefer node-local Slurm
    # scratch space, which is automatically cleaned up when finished.
    scratch = os.environ.get("SLURM_TMPDIR") or None

    try:
        with tempfile.TemporaryDirectory(
            prefix="squeakr_", dir=scratch
        ) as tmpdir:

            fastq = Path(tmpdir) / f"{bam.stem}.fastq.gz"
            time_stats = Path(tmpdir) / "squeakr.time"

            # Convert BAM to FASTQ before counting k-mers.
            print(f"[{sample}] Converting BAM to FASTQ...", flush=True)
            start = time.perf_counter()

            subprocess.run(
                [
                    "samtools", "fastq",
                    "-F", "0xB04",
                    "-c", "1",
                    "-0", str(fastq),
                    "-o", str(fastq),
                    str(bam),
                ],
                stdout=subprocess.DEVNULL,
                check=True,
            )

            row["bam_to_fastq_sec"] = round(
                time.perf_counter() - start, 3
            )
            row["fastq_mib"] = round(
                fastq.stat().st_size / (1024 ** 2), 3
            )

            if fastq.stat().st_size == 0:
                raise RuntimeError("FASTQ output is empty")

            print(
                f"[{sample}] FASTQ ready "
                f"({row['fastq_mib']} MiB, "
                f"{row['bam_to_fastq_sec']}s)",
                flush=True,
            )

            # GNU time reports elapsed seconds (%e) and maximum RSS
            # in KiB (%M). This measures the Squeakr build process.
            print(
                f"[{sample}] Building CQF (k={args.k}, "
                f"threads={args.threads})...",
                flush=True,
            )

            cmd = [
                "/usr/bin/time", "-f", "%e %M",
                "-o", str(time_stats),
                squeakr, "count",
                "-e",
                "-k", str(args.k),
                "-t", str(args.threads),
            ]

            if args.log_slots is not None:
                cmd += ["-s", str(args.log_slots)]

            cmd += ["-o", str(index), str(fastq)]

            proc = subprocess.run(
                cmd,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )

            if proc.returncode != 0:
                raise RuntimeError(
                    f"Squeakr exited with code {proc.returncode}: "
                    f"{proc.stderr[-1500:]}"
                )

            if not index.is_file() or index.stat().st_size == 0:
                raise RuntimeError("Squeakr did not create an index")

            seconds, rss_kib = time_stats.read_text().strip().split()[-2:]

            row["cqf_build_sec"] = float(seconds)
            row["cqf_peak_rss_mib"] = round(int(rss_kib) / 1024, 3)
            row["cqf_index_mib"] = round(
                index.stat().st_size / (1024 ** 2), 3
            )
            row["status"] = "ok"

            print(
                f"[{sample}] Done: "
                f"{row['cqf_build_sec']}s, "
                f"peak RAM {row['cqf_peak_rss_mib']} MiB, "
                f"index {row['cqf_index_mib']} MiB",
                flush=True,
            )

    except Exception as exc:
        row["error"] = str(exc).replace("\n", " ")[:250]
        index.unlink(missing_ok=True)

        print(f"[{sample}] Failed: {exc}", flush=True)
        raise

    finally:
        # Keep a CSV record even when conversion or CQF construction fails.
        append_csv(args.log.resolve(), row)


if __name__ == "__main__":
    main()
