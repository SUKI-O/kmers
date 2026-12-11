#!/usr/bin/env python3
"""Build and benchmark an exact Squeakr CQF from a prefiltered FASTQ.gz.

This script does NOT reread the BAM or repeat filtering. It runs Squeakr's
native C++ count command, tracks elapsed time and peak RSS using GNU time,
and compares the resulting total with the preprocessing JSON (if present).
"""

import argparse
import csv
import fcntl
import json
import os
import re
import subprocess
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

DEFAULT_SQUEAKR = Path.home() / ".conda/envs/squeakr-env/bin/squeakr"

COLUMNS = [
    "timestamp_utc",
    "sample",
    "fastq",
    "k",
    "threads",
    "log_slots",
    "status",
    "expected_total",
    "observed_total",
    "distinct_elements",
    "build_seconds",
    "peak_rss_mib",
    "index_mib",
    "slurm_job_id",
    "error",
]


def append_metrics(path: Path, row: dict) -> None:
    """Write one metrics row safely when several Slurm jobs share a CSV."""
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("a", newline="", encoding="utf-8") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        try:
            writer = csv.DictWriter(handle, fieldnames=COLUMNS)

            if os.fstat(handle.fileno()).st_size == 0:
                writer.writeheader()

            writer.writerow({
                name: row.get(name, "") for name in COLUMNS
            })
            handle.flush()
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def sample_name(fastq: Path) -> str:
    """Recognize both current and original FASTQ naming conventions."""
    stem = fastq.name.removesuffix(".fastq.gz")
    return stem.split(".filtered.", 1)[0]


def read_expected_total(fastq: Path, k: int):
    """Read optional metadata created by prepare_filtered_reads.py."""
    summary = fastq.with_name(
        fastq.name.removesuffix(".fastq.gz") + ".summary.json"
    )

    if not summary.is_file():
        print(
            f"[CQF] WARNING: no matching summary JSON: {summary.name}",
            flush=True
        )
        return None

    meta = json.loads(summary.read_text(encoding="utf-8"))

    if int(meta["k"]) != k:
        raise ValueError(
            f"Summary k={meta['k']} != requested k={k}"
        )

    if meta.get("status") != "ok":
        raise ValueError(
            f"Preprocessing summary is not successful: {summary}"
        )

    expected = int(meta["eligible_kmer_occurrences"])

    print(
        f"[CQF] Expected total from preprocessing: {expected:,}",
        flush=True
    )

    return expected


def extract_info(raw: str):
    """Parse Squeakr info output."""
    total_match = re.search(
        r"\bTotal elements:\s*([0-9]+)", raw
    )

    distinct_match = re.search(
        r"\bDistinct elements:\s*([0-9]+)", raw
    )

    exact_match = re.search(
        r"\bIs Exact:\s*(YES|NO)", raw
    )

    if (
        total_match is None
        or distinct_match is None
        or exact_match is None
    ):
        raise RuntimeError(
            "Could not parse Squeakr info: missing metadata fields"
        )

    if exact_match.group(1) != "YES":
        raise RuntimeError("Squeakr index is not exact")

    return (
        int(total_match.group(1)),
        int(distinct_match.group(1)),
    )


def run():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--fastq",
        type=Path,
        required=True,
        help="Previously prepared .fastq.gz input"
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("output_filtered")
    )

    parser.add_argument(
        "--log",
        type=Path,
        default=Path("logs/cqf_filtered_metrics.csv")
    )

    parser.add_argument("--k", type=int, default=21)
    parser.add_argument("--threads", type=int, default=1)

    parser.add_argument(
        "--log-slots",
        type=int,
        help="Base-2 log of initial CQF slots; required for multi-thread runs"
    )

    parser.add_argument(
        "--squeakr",
        type=Path,
        default=DEFAULT_SQUEAKR
    )

    parser.add_argument(
        "--heartbeat",
        type=int,
        default=60,
        help="Print elapsed time at this interval in seconds"
    )

    parser.add_argument(
        "--overwrite",
        action="store_true"
    )

    args = parser.parse_args()

    fastq = args.fastq.expanduser().resolve()
    squeakr = args.squeakr.expanduser().resolve()

    # Validate inputs
    if not fastq.is_file() or not fastq.name.endswith(".fastq.gz"):
        parser.error(f"Input FASTQ.gz not found: {fastq}")

    if not squeakr.is_file() or not os.access(squeakr, os.X_OK):
        parser.error(
            f"Squeakr executable not found or not executable: {squeakr}"
        )

    if not Path("/usr/bin/time").is_file():
        parser.error("GNU /usr/bin/time is required")

    if not 1 <= args.k <= 32:
        parser.error("Squeakr exact counting requires 1 <= k <= 32")

    if args.threads < 1:
        parser.error("--threads must be positive")

    if args.threads > 1 and args.log_slots is None:
        parser.error(
            "--log-slots is required when --threads > 1"
        )

    if args.log_slots is not None and not 1 <= args.log_slots <= 62:
        parser.error("--log-slots must be between 1 and 62")

    if args.heartbeat < 1:
        parser.error("--heartbeat must be positive")

    # Prepare output
    outdir = args.outdir.expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    sample = sample_name(fastq)

    index = outdir / f"{sample}.k{args.k}.exact.squeakr"
    info_path = outdir / f"{sample}.k{args.k}.exact.info.txt"

    if index.exists() and not args.overwrite:
        parser.error(
            f"Output index already exists: {index} "
            "(use --overwrite to replace)"
        )

    # Read expected total from preprocessing
    expected = read_expected_total(fastq, args.k)

    row = {
        "timestamp_utc": datetime.now(
            timezone.utc
        ).isoformat(timespec="seconds"),
        "sample": sample,
        "fastq": str(fastq),
        "k": args.k,
        "threads": args.threads,
        "log_slots": (
            args.log_slots if args.log_slots is not None else ""
        ),
        "status": "failed",
        "expected_total": (
            expected if expected is not None else ""
        ),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
    }

    try:
        if args.overwrite:
            index.unlink(missing_ok=True)
            info_path.unlink(missing_ok=True)

        # Measure Squeakr runtime and memory
        with tempfile.TemporaryDirectory(
            prefix="squeakr_stats_"
        ) as temp:

            time_path = Path(temp) / "time.txt"

            command = [
                "/usr/bin/time",
                "-f",
                "elapsed_seconds=%e\\npeak_rss_kib=%M",
                "-o",
                str(time_path),
                str(squeakr),
                "count",
                "-e",
                "-k",
                str(args.k),
                "-t",
                str(args.threads),
            ]

            if args.log_slots is not None:
                command += ["-s", str(args.log_slots)]

            command += [
                "-o",
                str(index),
                str(fastq),
            ]

            print(
                f"[CQF] Input FASTQ: {fastq}",
                flush=True
            )

            print(
                f"[CQF] Building exact CQF: "
                f"k={args.k}, "
                f"threads={args.threads}, "
                f"log_slots={args.log_slots}",
                flush=True
            )

            print(
                f"[CQF] Output index: {index}",
                flush=True
            )

            start = time.monotonic()

            # Squeakr runs as a separate C++ process.
            # Its console output goes to the Slurm log.
            process = subprocess.Popen(
                command,
                stderr=subprocess.STDOUT
            )

            # Print a heartbeat periodically
            while True:
                try:
                    rc = process.wait(timeout=args.heartbeat)
                    break

                except subprocess.TimeoutExpired:
                    elapsed = time.monotonic() - start

                    print(
                        f"[CQF] Still running, "
                        f"elapsed={elapsed:.0f} sec",
                        flush=True
                    )

            if rc != 0:
                raise RuntimeError(
                    f"Squeakr count failed with exit code {rc}"
                )

            if not index.is_file() or index.stat().st_size == 0:
                raise RuntimeError(
                    "Squeakr exited successfully but index "
                    "is missing or empty"
                )

            # Read GNU time statistics
            stats = {}

            for line in time_path.read_text(
                encoding="utf-8"
            ).splitlines():
                if "=" in line:
                    key, value = line.split("=", 1)
                    stats[key.strip()] = value.strip()

            row["build_seconds"] = float(
                stats["elapsed_seconds"]
            )

            row["peak_rss_mib"] = round(
                int(stats["peak_rss_kib"]) / 1024,
                3
            )

            row["index_mib"] = round(
                index.stat().st_size / 1048576,
                3
            )

        # Inspect completed CQF
        result = subprocess.run(
            [
                str(squeakr),
                "info",
                "-f",
                str(index),
            ],
            capture_output=True,
            text=True,
            check=True,
        )

        # Squeakr may write info messages to stderr
        info_text = result.stdout + result.stderr

        info_path.write_text(
            info_text,
            encoding="utf-8"
        )

        total, distinct = extract_info(info_text)

        row["observed_total"] = total
        row["distinct_elements"] = distinct

        print(
            f"[CQF] Counted {total:,} occurrences "
            f"and {distinct:,} distinct k-mers",
            flush=True
        )

        # Validate against preprocessing total
        if expected is not None and total != expected:
            raise RuntimeError(
                f"K-mer total mismatch: "
                f"expected {expected:,}, got {total:,}"
            )

        row["status"] = "ok"

        print(
            f"[CQF] SUCCESS: "
            f"{row['build_seconds']} sec, "
            f"peak RSS {row['peak_rss_mib']} MiB, "
            f"index {row['index_mib']} MiB",
            flush=True
        )

        print(
            f"[CQF] Metadata saved: {info_path}",
            flush=True
        )

    except Exception as exc:
        row["error"] = str(exc)[:400]

        print(
            f"[CQF] FAILED: {exc}",
            flush=True
        )

        # Remove invalid or incomplete indexes.
        # Keep readable indexes with mismatched totals for debugging.
        if not row.get("observed_total"):
            index.unlink(missing_ok=True)

        raise

    finally:
        append_metrics(
            args.log.expanduser().resolve(),
            row
        )


if __name__ == "__main__":
    run()
