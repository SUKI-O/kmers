#!/usr/bin/env python3
"""Prepare alignment-contiguous k-mer segments from BAM for shared benchmarks.

- mapped, primary reads (no secondary/supplementary)
- MAPQ >= 30 by default
- duplicate and QC-failed reads retained
- read sequence length >= k
- k-mer contains no N
- all k bases map to a reference position, with adjacent positions differing by 1
"""

import argparse
import csv
import gzip
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

def find_completed_output(outdir, bam_path, k, min_mapq, skip_duplicates):
    import json
    from pathlib import Path

    outdir = Path(outdir)
    bam_path = Path(bam_path)
    stem = bam_path.stem

    # Support both existing output naming conventions.
    prefixes = [
        stem,
        f"{stem}.filtered.k{k}.mapq{min_mapq}",
    ]

    for prefix in prefixes:
        fastq = outdir / f"{prefix}.fastq.gz"
        summary_file = outdir / f"{prefix}.summary.json"

        if not (fastq.is_file() and summary_file.is_file()):
            continue

        try:
            with summary_file.open() as f:
                summary = json.load(f)

            valid = (
                summary.get("status") == "ok"
                and Path(summary.get("bam", "")).name == bam_path.name
                and summary.get("k") == k
                and summary.get("min_mapq") == min_mapq
                and summary.get("skip_duplicates") == skip_duplicates
                and fastq.stat().st_size > 0
                and Path(summary.get("output_fastq", "")).resolve()
                    == fastq.resolve()
            )

            if valid:
                return fastq

        except (OSError, ValueError, TypeError):
            continue

    return None

def bam_names_from_csv(csv_path: Path):
    """Read names, allowing CSVs with an index column and/or header."""
    names = []
    with csv_path.open(newline="") as handle:
        for row in csv.reader(handle):
            fields = [c.strip() for c in row if c.strip().lower().endswith(".bam")]
            if fields:
                names.append(Path(fields[-1]).name)
    if not names:
        raise ValueError(f"No .bam filenames found in {csv_path}")
    return names


def valid_segments(seq: str, positions, k: int):
    """Yield maximal segments, matching the teammate's valid-window rules.

    We split at an N, unmapped query position, or a reference-coordinate jump.
    Every length-k window remaining in the emitted segments is valid, and
    every window satisfying the teammate's rules occurs exactly once.
    """
    if len(seq) != len(positions):
        raise ValueError(
            f"BAM sequence and reference-position lengths differ: "
            f"{len(seq)} vs {len(positions)}"
        )

    start = None
    previous_pos = None
    for i, (base, pos) in enumerate(zip(seq, positions)):
        if base not in "ACGTN":
            raise ValueError(
                f"Unexpected base {base!r} at query offset {i}. "
                "Teammate's code filters N only; decide a shared "
                "policy for other ambiguity codes before continuing."
            )

        if base == "N" or pos is None:
            if start is not None and i - start >= k:
                yield seq[start:i]
            start = None
            previous_pos = None
            continue

        if start is None:
            start = i
        elif abs(pos - previous_pos) != 1:
            if i - start >= k:
                yield seq[start:i]
            start = i
        previous_pos = pos

    if start is not None and len(seq) - start >= k:
        yield seq[start:]


def preprocess(bam_path: Path, outdir: Path, k: int, min_mapq: int,
               report_every: int, overwrite: bool) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    base = f"{bam_path.stem}.filtered.k{k}.mapq{min_mapq}"
    target = outdir / f"{base}.fastq.gz"
    summary_path = outdir / f"{base}.summary.json"
    if not overwrite and (target.exists() or summary_path.exists()):
        raise FileExistsError(
            f"Output already exists ({target} or {summary_path}); "
            "pass --overwrite to replace it"
        )

    # Write in the output directory so an interrupted job cannot leave a
    # complete-looking FASTQ at the target path.
    temp_path = outdir / f".{base}.{os.getpid()}.partial.fastq.gz"
    counts = {
        "reads_examined": 0,
        "reads_passed_flags_mapq_length": 0,
        "reads_with_output_segments": 0,
        "fastq_segment_records": 0,
        "eligible_kmer_occurrences": 0,
        "skipped_unmapped": 0,
        "skipped_secondary_supplementary": 0,
        "skipped_mapq": 0,
        "skipped_short_or_no_sequence": 0,
    }
    start_time = time.perf_counter()
    next_report = report_every
    print(f"Processing {bam_path.name} (k={k}, min MAPQ={min_mapq})", flush=True)

    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam, \
                gzip.open(temp_path, "wt", compresslevel=1, encoding="ascii", newline="\n") as out:
            for read in bam.fetch(until_eof=True):
                counts["reads_examined"] += 1

                if read.is_unmapped:
                    counts["skipped_unmapped"] += 1
                    continue
                if read.is_secondary or read.is_supplementary:
                    counts["skipped_secondary_supplementary"] += 1
                    continue
                if read.mapping_quality < min_mapq:
                    counts["skipped_mapq"] += 1
                    continue

                seq = read.query_sequence
                if seq is None or len(seq) < k:
                    counts["skipped_short_or_no_sequence"] += 1
                    continue

                # Match teammate's valid read records (duplicates retained).
                counts["reads_passed_flags_mapq_length"] += 1
                seq = seq.upper()
                positions = read.get_reference_positions(full_length=True)
                read_had_output = False
                for segment in valid_segments(seq, positions, k):
                    counts["fastq_segment_records"] += 1
                    counts["eligible_kmer_occurrences"] += len(segment) - k + 1
                    record_id = counts["fastq_segment_records"]
                    out.write(f"@segment_{record_id}\n{segment}\n+\n{'I' * len(segment)}\n")
                    read_had_output = True

                if read_had_output:
                    counts["reads_with_output_segments"] += 1

                if counts["reads_passed_flags_mapq_length"] >= next_report:
                    print(
                        f"Processed {counts['reads_passed_flags_mapq_length']:,} "
                        f"reads; {counts['eligible_kmer_occurrences']:,} k-mers",
                        flush=True,
                    )
                    next_report = (
                        (counts["reads_passed_flags_mapq_length"] // report_every) + 1
                    ) * report_every

        elapsed = time.perf_counter() - start_time
        summary = {
            "slurm_job_id": os.getenv("SLURM_JOB_ID"),
            "slurm_array_task_id": os.getenv("SLURM_ARRAY_TASK_ID"),
            "status": "ok",
            "bam": str(bam_path),
            "output_fastq": str(target),
            "k": k,
            "min_mapq": min_mapq,
            "skip_duplicates": False,
            "filter_rule": "mapped primary, MAPQ >= threshold, no N, contiguous mapped positions",
            "fastq_note": "Synthetic quality 'I'; each record is a contiguous aligned segment",
            "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "elapsed_seconds": round(elapsed, 3),
            "original_bam_gb": round(
                bam_path.stat().st_size / 1e9, 3
            ),
            "filtered_fastq_gb": round(
                temp_path.stat().st_size / 1e9, 3
            ),
            "compressed_fastq_mib": round(temp_path.stat().st_size / (1024 * 1024), 3),
            **counts,
        }
        # Commit the data before recording success. An interrupted rename or
        # JSON write can be detected by a missing summary.
        os.replace(temp_path, target)
        summary_temp = summary_path.with_name(summary_path.name + f".{os.getpid()}.tmp")
        try:
            with summary_temp.open("w", encoding="utf-8") as handle:
                json.dump(summary, handle, indent=2)
                handle.write("\n")
            os.replace(summary_temp, summary_path)
        finally:
            summary_temp.unlink(missing_ok=True)

        print(
            f"Finished: {counts['reads_examined']:,} examined, "
            f"{counts['reads_passed_flags_mapq_length']:,} eligible reads, "
            f"{counts['fastq_segment_records']:,} FASTQ segments, "
            f"{counts['eligible_kmer_occurrences']:,} k-mer occurrences",
            flush=True,
        )
        print(f"Saved FASTQ: {target}", flush=True)
        print(f"Saved summary: {summary_path}", flush=True)
        print(f"Preprocessing time: {elapsed:.2f} sec", flush=True)
    finally:
        temp_path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(
        description="Prepare alignment-filtered FASTQ segments matching teammate's k-mer window filters"
    )
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--sample-index", type=int,
                           help="0-based row index in the list of BAM filenames (first sample is 0)")
    selection.add_argument("--bam", type=Path, help="Explicit BAM file")
    parser.add_argument("--csv", type=Path, default=ROOT / "data/subset_bam_files.csv")
    parser.add_argument("--bam-dir", type=Path, default=ROOT / "bams")
    parser.add_argument("--outdir", type=Path, default=HERE / "filtered_data")
    parser.add_argument("--k", type=int, default=21)
    parser.add_argument("--min-mapq", type=int, default=30)
    parser.add_argument("--report-every", type=int, default=100_000)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Skip samples with valid completed FASTQ and summary files",
    )
    args = parser.parse_args()

    if args.k < 1 or args.report_every < 1 or args.min_mapq < 0:
        parser.error("k and report-every must be >= 1; min-mapq must be >= 0")

    if args.sample_index is not None:
        names = bam_names_from_csv(args.csv)
        if not 0 <= args.sample_index < len(names):
            parser.error(
                f"--sample-index must be in 0..{len(names)-1}; got {args.sample_index}"
            )
        bam_path = args.bam_dir / names[args.sample_index]
        print(f"Selected CSV index {args.sample_index}: {names[args.sample_index]}", flush=True)
    else:
        bam_path = args.bam

    bam_path = bam_path.expanduser().resolve()

    if not bam_path.is_file():
        parser.error(f"BAM not found: {bam_path}")

    # Resolve output directory
    outdir = args.outdir.expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    # Skip successfully completed samples
    if args.skip_existing and not args.overwrite:
        completed = find_completed_output(
            outdir,
            bam_path,
            args.k,
            args.min_mapq,
            False,  # Keep duplicates
        )

        if completed is not None:
            print(f"[SKIP] Already completed: {bam_path.name}", flush=True)
            return

    # Existing preprocessing
    preprocess(
        bam_path,
        outdir,
        args.k,
        args.min_mapq,
        args.report_every,
        args.overwrite,
    )

if __name__ == "__main__":
    main()