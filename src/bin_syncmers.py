"""Build bin shards from bounded batches of whole BAM alignments."""

from collections import defaultdict
from itertools import islice
from os import getpid
from shutil import copyfileobj, move

import pysam

from minimizer import build_supermers, write_bin_files
from pipeline_workers import peak_rss_mib, run_tasks
from stream_canonical_kmers import iter_closed_syncmer_bits, iter_eligible_alignments


def _bin_batch(task):
    reads, scratch, k, s, m, prefix_bits = task
    selected = 0

    def records():
        nonlocal selected
        for alignment_id, (sequence, positions) in enumerate(reads):
            for position, forward, _ in iter_closed_syncmer_bits(sequence, k, s, positions):
                selected += 1
                yield alignment_id, position, forward

    paths = write_bin_files(
        build_supermers(records(), k, m),
        scratch / f"worker_{getpid()}", m, prefix_bits, append=True,
    )
    return paths, selected, len(reads), peak_rss_mib()


def bin_bam(bam_path, scratch, *, k, s, m, prefix_bits, min_mapq,
            skip_duplicates, workers, read_batch_size, metrics):
    shards = defaultdict(set)
    reads_processed = 0
    next_report = 5_000_000
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        reads = (
            (seq, read.get_reference_positions(full_length=True))
            for read, seq in iter_eligible_alignments(bam, k, min_mapq, skip_duplicates)
        )

        def tasks():
            while batch := list(islice(reads, read_batch_size)):
                yield batch, scratch, k, s, m, prefix_bits

        for paths, selected, read_count, rss in run_tasks(_bin_batch, tasks(), workers):
            metrics["selected_syncmers"] += selected
            metrics["peak_binning_process_rss_mib"] = max(metrics["peak_binning_process_rss_mib"], rss)
            for bin_id, path in paths.items():
                shards[bin_id].add(path)
            reads_processed += read_count
            if reads_processed >= next_report:
                print(f"Binned {reads_processed:,} reads", flush=True)
                next_report = (reads_processed // 5_000_000 + 1) * 5_000_000

    return {bin_id: sorted(paths) for bin_id, paths in sorted(shards.items())}


def retain_bins(shards, output_dir):
    """Consolidate shards into the original flat bin format for analysis tools."""
    output_dir.mkdir()
    for bin_id, paths in shards.items():
        destination = output_dir / f"bin_{bin_id:03d}.txt"
        if len(paths) == 1:
            move(paths[0], destination)
            continue
        with destination.open("xb") as output:
            for path in paths:
                with path.open("rb") as source:
                    copyfileobj(source, output, length=1024 * 1024)
                path.unlink()
