"""Recover read and reference positions for selected k-mers in a C++ run."""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from load_cpp_counts import canonical_dna, lookup_kmer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True, help="directory with metrics.json and counts/")
    parser.add_argument("--targets", type=Path, required=True, help="text file with one DNA k-mer per line")
    parser.add_argument("--output", type=Path, required=True, help="new TSV path for validated locations")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--by-locus", dest="location_mode", action="store_const", const="--by-locus",
                      help="write one row per k-mer, contig, and reference start (default)")
    mode.add_argument("--per-read", dest="location_mode", action="store_const", const="--per-read",
                      help="write one row per k-mer occurrence with its read ID and offset")
    parser.set_defaults(location_mode="--by-locus")
    parser.add_argument("--bam", type=Path, help="path to the original BAM if it moved")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--bam-threads", type=int, default=4)
    parser.add_argument("--min-mapq", type=int, help="original filter setting for older results")
    parser.add_argument("--skip-duplicates", action=argparse.BooleanOptionalAction, default=None,
                        help="original duplicate filter setting for older results")
    parser.add_argument("--pipeline", type=Path,
                        default=Path(__file__).resolve().parents[2] / "cpp" / "kmer_pipeline")
    args = parser.parse_args()

    try:
        metrics = json.loads((args.run_dir / "metrics.json").read_text())
        if metrics["implementation"] != "cpp" or metrics["status"] != "success":
            raise ValueError("expected a completed C++ run")
        if min(args.threads, args.bam_threads) < 1:
            raise ValueError("thread counts must be positive")
        pipeline = args.pipeline.resolve()
        if not os.access(pipeline, os.X_OK) or not pipeline.is_file():
            raise ValueError(f"cannot run {pipeline}; build with make -C cpp")
        help_result = subprocess.run([str(pipeline), "--help"], stdout=subprocess.PIPE, text=True)
        if help_result.returncode:
            raise ValueError(f"could not run {pipeline} --help")
        supported_flags = set(help_result.stdout.split())
        for flag in ("--locate-targets", args.location_mode):
            if flag not in supported_flags:
                raise ValueError(f"{pipeline} does not support {flag}; rebuild with make -B -C cpp")
        if args.output.exists() or args.output.is_symlink():
            raise FileExistsError(f"output already exists: {args.output}")

        bam = args.bam if args.bam is not None else Path(metrics["bam"])
        if not bam.is_file():
            raise FileNotFoundError(f"BAM not found: {bam}; use --bam if it moved")
        filters = {}
        for name, default in (("min_mapq", 0), ("skip_duplicates", False)):
            override = getattr(args, name)
            if name in metrics and override is not None and override != metrics[name]:
                raise ValueError(f"{name} must match the run's metrics.json")
            filters[name] = metrics.get(name, default if override is None else override)
            if name not in metrics and override is None:
                print(f"Older metrics lack {name}; using {default}", file=sys.stderr)

        targets = {}
        with args.targets.open() as source:
            for lineno, line in enumerate(source, 1):
                dna = line.strip()
                if not dna or dna.startswith("#"):
                    continue
                try:
                    key = canonical_dna(dna, metrics["k"])
                except ValueError as exc:
                    raise ValueError(f"{args.targets}:{lineno}: {exc}") from exc
                if key not in targets:
                    targets[key] = lookup_kmer(args.run_dir / "counts", key)
        if not targets:
            raise ValueError("no target k-mers")

        args.output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".kmer-locations-", dir=args.output.parent) as temp:
            root = Path(temp)
            prepared = root / "targets.tsv"
            prepared.write_text("".join(f"{dna}\t{count}\n" for dna, count in targets.items()))
            work = root / "scan"
            command = [
                str(pipeline), "--bam", str(bam), "--output-dir", str(work),
                "--locate-targets", str(prepared), "--k", str(metrics["k"]),
                "--s", str(metrics["s"]), "--min-mapq", str(filters["min_mapq"]),
                "--threads", str(args.threads), "--bam-threads", str(args.bam_threads),
                args.location_mode,
            ]
            if filters["skip_duplicates"]:
                command.append("--skip-duplicates")
            if not metrics["require_contiguous_mapping"]:
                command.append("--no-require-contiguous-mapping")
            print(f"Scanning {bam} for {len(targets):,} canonical targets "
                  f"({sum(targets.values()):,} expected occurrences)", file=sys.stderr, flush=True)
            result = subprocess.run(command)
            if result.returncode:
                raise ValueError("location scan failed; see the C++ error above")
            os.link(work / "positions.tsv", args.output)
        print(f"Saved validated locations to {args.output}")
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"error: {exc}\n")


if __name__ == "__main__":
    main()
