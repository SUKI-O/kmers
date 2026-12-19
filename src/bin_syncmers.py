"""Build bin shards from bounded batches of whole BAM alignments."""

from collections import defaultdict
from itertools import islice
from os import getpid
from shutil import move
from time import perf_counter

import pysam

from minimizer import build_supermers, merge_packed_bins, write_bin_files
from pipeline_workers import format_duration, peak_rss_mib, progress_summary, run_tasks
from stream_canonical_kmers import iter_closed_syncmer_bits, iter_eligible_alignments


def _bin_batch(task):
    reads, scratch, k, s, m, prefix_bits = task
    selected = 0

    def records():
        nonlocal selected
        for alignment_id, (sequence, positions) in enumerate(reads):
            if s is None or s == 0:
                for position, forward, _ in iter_closed_syncmer_bits(sequence, k, s, positions):
                    selected += 1
                    yield alignment_id, position, forward
            else:
                for position, forward, _ in iter_closed_syncmer_bits(sequence, k, s, positions):
                    selected += 1
                    yield alignment_id, position, forward

    paths = write_bin_files(
        build_supermers(records(), k, m),
        scratch / f"worker_{getpid()}", m, prefix_bits, append=True,
    )
    return paths, selected, len(reads), peak_rss_mib()


def _estimated_mapped_reads(bam):
    """Read the mapped-alignment estimate from a BAM index, if available."""
    try:
        return sum(stat.mapped for stat in bam.get_index_statistics())
    except (OSError, ValueError):
        return None


def bin_bam(bam_path, scratch, *, k, s, m, prefix_bits, min_mapq,
            skip_duplicates, workers, read_batch_size, worker_max_tasks,
            bam_threads, require_contiguous_mapping, metrics):
    shards = defaultdict(set)
    reads_processed = 0
    next_report = 5_000_000
    start = perf_counter()
    with pysam.AlignmentFile(str(bam_path), "rb", threads=bam_threads) as bam:
        estimated_reads = _estimated_mapped_reads(bam)
        metrics["estimated_mapped_reads"] = estimated_reads
        if estimated_reads:
            print(f"Estimated mapped alignments: {estimated_reads:,}", flush=True)
        else:
            print("BAM index read estimate unavailable; ETA will not be shown", flush=True)
        reads = (
            (
                seq,
                read.get_reference_positions(full_length=True)
                if require_contiguous_mapping else None,
            )
            for read, seq in iter_eligible_alignments(bam, k, min_mapq, skip_duplicates)
        )

        def tasks():
            while batch := list(islice(reads, read_batch_size)):
                yield batch, scratch, k, s, m, prefix_bits

        for paths, selected, read_count, rss in run_tasks(
            _bin_batch,
            tasks(),
            workers,
            max_tasks_per_worker=worker_max_tasks,
            label="binning worker",
            process_start_method="spawn",
        ):
            metrics["selected_syncmers"] += selected
            metrics["peak_binning_process_rss_mib"] = max(metrics["peak_binning_process_rss_mib"], rss)
            for bin_id, path in paths.items():
                shards[bin_id].add(path)
            reads_processed += read_count
            if reads_processed >= next_report:
                progress = progress_summary(
                    reads_processed, estimated_reads or 0, perf_counter() - start
                )
                total = f" / ~{estimated_reads:,}" if estimated_reads else ""
                print(
                    f"Binning: {reads_processed:,}{total} eligible reads | {progress}",
                    flush=True,
                )
                next_report = (reads_processed // 5_000_000 + 1) * 5_000_000

    metrics["eligible_reads"] = reads_processed
    print(
        f"Binning complete: {reads_processed:,} eligible reads | "
        f"elapsed {format_duration(perf_counter() - start)}",
        flush=True,
    )
    return {bin_id: sorted(paths) for bin_id, paths in sorted(shards.items())}


def retain_bins(shards, output_dir):
    """Consolidate shards into the original flat bin format for analysis tools."""
    output_dir.mkdir()
    for bin_id, paths in shards.items():
        destination = output_dir / f"bin_{bin_id:03d}.bin"
        if len(paths) == 1:
            move(paths[0], destination)
            continue
        merge_packed_bins(paths, destination)
        for path in paths:
            path.unlink()
