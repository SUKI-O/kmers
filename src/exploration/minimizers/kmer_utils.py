from collections import Counter, deque

from config import KmerConfig, FilterConfig
from data_utils import KmerFilter, BatchRead

import os
from time import perf_counter

from concurrent.futures import (
    ProcessPoolExecutor,
    wait,
    FIRST_COMPLETED
)

from config import ExecutionConfig

def process_batch(batch, kmer_config, filter_config):

    start = perf_counter()

    counter = BatchCounter(
        kmer_config,
        filter_config
    )

    local_bins, local_stats = counter.count_batch(batch)

    elapsed = perf_counter() - start

    return local_bins, local_stats, elapsed

class KmerEncoder:

    BASE_TO_BITS = {
        "A": 0,
        "C": 1,
        "G": 2,
        "T": 3
    }

    BITS_TO_BASE = "ACGT"

    def __init__(self, config: KmerConfig):

        self.k = config.k
        self.canonical = config.canonical

        if not 1 <= self.k <= 32:
            raise ValueError("k must be between 1 and 32")

        self.mask = (1 << (2 * self.k)) - 1
        self.reverse_shift = 2 * (self.k - 1)

    def generate_orientations(self, sequence: str):

        forward = 0
        reverse = 0

        for i, base in enumerate(sequence):

            bits = self.BASE_TO_BITS[base]

            forward = (
                (forward << 2) | bits
            ) & self.mask

            if self.canonical:
                reverse = (
                    (reverse >> 2)
                    | ((3 - bits) << self.reverse_shift)
                )

            if i >= self.k - 1:
                yield forward, reverse

    def generate_kmers(self, sequence: str):

        for forward, reverse in self.generate_orientations(sequence):

            if self.canonical:
                yield min(forward, reverse)
            else:
                yield forward

    def decode(self, encoded: int) -> str:

        bases = []

        for _ in range(self.k):

            bases.append(
                self.BITS_TO_BASE[encoded & 3]
            )

            encoded >>= 2

        return "".join(reversed(bases))


class RollingMinimizer:

    def __init__(self, config: KmerConfig):

        self.k = config.k
        self.m = config.m
        self.canonical = config.canonical

        if not 1 <= self.m <= self.k:
            raise ValueError("m must be between 1 and k")

        self.encoder = KmerEncoder(config)

        self.m_mask = (1 << (2 * self.m)) - 1
        self.window_size = self.k - self.m + 1
        self.reverse_shift = 2 * (self.k - self.m)

    def update_deque(self, queue, position, value):

        while queue and queue[-1][1] >= value:
            queue.pop()

        queue.append((position, value))

        while queue and queue[0][0] <= position - self.window_size:
            queue.popleft()

    def generate_pairs(self, sequence: str):

        forward_queue = deque()
        reverse_queue = deque()

        orientations = self.encoder.generate_orientations(sequence)

        for i, (forward, reverse) in enumerate(orientations):

            if i == 0:

                # Initialize minimizers for the first k-mer
                for j in range(self.window_size):

                    shift = 2 * (self.k - self.m - j)

                    forward_mmer = (
                        forward >> shift
                    ) & self.m_mask

                    self.update_deque(
                        forward_queue, j, forward_mmer
                    )

                    if self.canonical:

                        reverse_mmer = (
                            reverse >> (2 * j)
                        ) & self.m_mask

                        self.update_deque(
                            reverse_queue, j, reverse_mmer
                        )

            else:

                position = i + self.window_size - 1

                # Incoming forward m-mer
                forward_mmer = forward & self.m_mask

                self.update_deque(
                    forward_queue, position, forward_mmer
                )

                if self.canonical:

                    # Incoming reverse-complement m-mer
                    reverse_mmer = (
                        reverse >> self.reverse_shift
                    ) & self.m_mask

                    self.update_deque(
                        reverse_queue, position, reverse_mmer
                    )

            # Select the canonical orientation
            if self.canonical and reverse < forward:

                yield reverse, reverse_queue[0][1]

            else:

                yield forward, forward_queue[0][1]


class BinPartitioner:

    def __init__(self, config: KmerConfig):

        self.enable_minimizer = config.enable_minimizer
        self.num_bins = config.num_bins

        if self.num_bins < 1:
            raise ValueError("num_bins must be positive")

        if not self.enable_minimizer:
            self.num_bins = 1

    def get_bin(self, minimizer: int) -> int:

        if not self.enable_minimizer:
            return 0

        return minimizer % self.num_bins

class BatchCounter:

    def __init__(
        self,
        kmer_config: KmerConfig,
        filter_config: FilterConfig
    ):
        self.kmer_config = kmer_config

        self.kmer_filter = KmerFilter(
            filter_config, kmer_config.k
        )

        self.encoder = KmerEncoder(kmer_config)
        self.partitioner = BinPartitioner(kmer_config)

        self.minimizer = None

        if kmer_config.enable_minimizer:
            self.minimizer = RollingMinimizer(kmer_config)

    def count_batch(self, batch: list[BatchRead]):

        bins = [
            Counter()
            for _ in range(self.partitioner.num_bins)
        ]

        stats = Counter()
        segment_counts = Counter()

        stats["accepted_reads"] = len(batch)

        # Step 1: Filter and aggregate identical valid segments
        for read in batch:

            segments = self.kmer_filter.valid_segments(read)

            if not segments:
                stats["reads_without_valid_segments"] += 1
                continue

            stats["reads_with_valid_segments"] += 1
            stats["total_segments"] += len(segments)

            segment_counts.update(segments)

        # Step 2: Record segment aggregation statistics
        stats["distinct_segments_per_batch_sum"] = len(segment_counts)

        stats["redundant_segment_computations_avoided"] = (
            stats["total_segments"] - len(segment_counts)
        )

        # Step 3: Generate k-mers once per distinct segment
        for segment, frequency in segment_counts.items():

            if self.minimizer is not None:

                for kmer, mmer in self.minimizer.generate_pairs(segment):

                    bin_id = self.partitioner.get_bin(mmer)

                    bins[bin_id][kmer] += frequency

            else:

                for kmer in self.encoder.generate_kmers(segment):

                    bins[0][kmer] += frequency

        # Step 4: Calculate total k-mer occurrences
        stats["total_kmers"] = sum(
            sum(bin_counts.values())
            for bin_counts in bins
        )

        return bins, stats

class GlobalCounter:

    def __init__(self, config: KmerConfig):

        self.partitioner = BinPartitioner(config)

        self.bins = [
            Counter()
            for _ in range(self.partitioner.num_bins)
        ]

        self.stats = Counter()

    def merge(self, local_bins, local_stats):

        if len(local_bins) != len(self.bins):
            raise ValueError("Number of bins does not match")

        for bin_id, local_counts in enumerate(local_bins):

            self.bins[bin_id].update(local_counts)

        self.stats.update(local_stats)

    def total_kmers(self) -> int:

        return sum(
            sum(bin_counts.values())
            for bin_counts in self.bins
        )

    def distinct_kmers(self) -> int:

        return sum(
            len(bin_counts)
            for bin_counts in self.bins
        )

    def bin_statistics(self):

        return [
            {
                "bin_id": bin_id,
                "distinct_kmers": len(bin_counts),
                "total_kmers": sum(bin_counts.values())
            }
            for bin_id, bin_counts in enumerate(self.bins)
        ]


class ParallelCounter:

    def __init__(
        self,
        kmer_config: KmerConfig,
        filter_config: FilterConfig,
        execution_config: ExecutionConfig
    ):
        self.kmer_config = kmer_config
        self.filter_config = filter_config
        self.execution_config = execution_config

    def get_num_workers(self):

        if not self.execution_config.enable_parallel:
            return 1

        if self.execution_config.num_workers is not None:
            return self.execution_config.num_workers

        slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")

        if slurm_cpus:
            return int(slurm_cpus)

        return len(os.sched_getaffinity(0))

    def run(self, batch_reader, logger=None):

        global_counter = GlobalCounter(self.kmer_config)

        num_workers = self.get_num_workers()

        merge_seconds = 0
        worker_seconds = 0

        pipeline_start = perf_counter()
        progress_interval = self.execution_config.progress_interval
        next_progress = progress_interval

        def merge_result(result):

            nonlocal merge_seconds
            nonlocal worker_seconds
            nonlocal next_progress

            local_bins, local_stats, elapsed = result

            worker_seconds += elapsed

            start = perf_counter()

            global_counter.merge(local_bins, local_stats)

            merge_seconds += perf_counter() - start

            completed_reads = global_counter.stats["accepted_reads"]

            if (
                logger is not None
                and progress_interval > 0
                and completed_reads >= next_progress
            ):

                elapsed = perf_counter() - pipeline_start

                total_kmers = global_counter.stats["total_kmers"]

                throughput = (
                    total_kmers / elapsed
                    if elapsed > 0 else 0
                )

                logger.info(
                    f"BAM records scanned: "
                    f"{batch_reader.stats['total_reads']:,} | "
                    f"Accepted reads completed: "
                    f"{completed_reads:,} | "
                    f"K-mers: {total_kmers:,} | "
                    f"Throughput: {throughput:,.0f} k-mers/s | "
                    f"Elapsed: {elapsed / 60:.2f} minutes"
                )

                next_progress = (
                    (completed_reads // progress_interval) + 1
                ) * progress_interval

        if num_workers == 1:

            for batch in batch_reader.read_batches():

                result = process_batch(
                    batch,
                    self.kmer_config,
                    self.filter_config
                )

                merge_result(result)

        else:

            with ProcessPoolExecutor(
                max_workers=num_workers
            ) as executor:

                pending = set()

                for batch in batch_reader.read_batches():

                    future = executor.submit(
                        process_batch,
                        batch,
                        self.kmer_config,
                        self.filter_config
                    )

                    pending.add(future)

                    if len(pending) >= 2 * num_workers:

                        completed, pending = wait(
                            pending,
                            return_when=FIRST_COMPLETED
                        )

                        for future in completed:
                            merge_result(future.result())

                        completed.clear()

                while pending:

                    completed, pending = wait(
                        pending,
                        return_when=FIRST_COMPLETED
                    )

                    for future in completed:
                        merge_result(future.result())

                    completed.clear()

        metrics = {
            "num_workers": num_workers,
            "counting_pipeline_seconds":
                perf_counter() - pipeline_start,
            "worker_counting_seconds_sum": worker_seconds,
            "merge_seconds": merge_seconds
        }

        return global_counter, metrics