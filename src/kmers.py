from collections import Counter, deque

import pysam
from joblib import Parallel, delayed

from constants import GRCH38_CENTROMERES
from utils import (
    canonical_kmer,
    encode_blacklist_intervals,
    grc_excluded_intervals,
    is_contiguous_reference_kmer,
    overlaps_excluded_region,
)


class CanonicalKMer:
    def __init__(self, k, centromeres=None):
        self.k = k
        self.accepted_reads = 0
        if centromeres is not None:
            self.centromeres = centromeres
        else:
            self.centromeres = GRCH38_CENTROMERES

    def _count_kmer_batch(self, read_records):
        """Count canonical k-mers by sequence in a worker process."""
        counts = Counter()
        total_kmers = 0

        for seq, _, reference_positions in read_records:
            for i in range(len(seq) - self.k + 1):
                kmer = seq[i : i + self.k]
                if "N" in kmer:
                    continue
                if reference_positions is not None and not is_contiguous_reference_kmer(
                    reference_positions[i : i + self.k]
                ):
                    continue

                counts[canonical_kmer(kmer)] += 1
                total_kmers += 1

        return counts, len(read_records), total_kmers

    def sequence_batches(
        self,
        bam_path,
        min_mapq,
        skip_duplicates,
        batch_size,
        require_contiguous_mapping=True,
        remove_encode_blacklist=False,
        remove_grc_excluded=False,
    ):
        """Yield sequence, chromosome, and query-to-reference mapping batches."""
        batch = []
        interval_loaders = []
        if remove_encode_blacklist:
            interval_loaders.append(encode_blacklist_intervals)
        if remove_grc_excluded:
            interval_loaders.append(grc_excluded_intervals)

        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for read in bam.fetch(until_eof=True):
                if read.is_unmapped:
                    continue
                if read.is_secondary or read.is_supplementary:
                    continue
                if skip_duplicates and read.is_duplicate:
                    continue
                if read.mapping_quality < min_mapq:
                    continue

                seq = read.query_sequence
                if seq is None or len(seq) < self.k:
                    continue

                chromosome = read.reference_name
                reference_positions = None
                if require_contiguous_mapping or interval_loaders:
                    reference_positions = read.get_reference_positions(full_length=True)
                    if any(
                        overlaps_excluded_region(
                            reference_positions, chromosome, loader
                        )
                        for loader in interval_loaders
                    ):
                        continue

                self.accepted_reads += 1
                batch.append(
                    (
                        seq.upper(),
                        chromosome,
                        reference_positions if require_contiguous_mapping else None,
                    )
                )
                if len(batch) >= batch_size:
                    yield batch
                    batch = []

        if batch:
            yield batch

    def count_kmers_from_bam(
        self,
        bam_path,
        min_mapq=0,
        skip_duplicates=False,
        n_jobs=32,
        batch_size=20_000,
        log_path=None,
        *,
        require_contiguous_mapping=True,
        remove_encode_blacklist=False,
        remove_grc_excluded=False,
    ):
        """Count canonical k-mers with process-parallel sequence batches.

        Keys are canonical sequences. By default, windows must map contiguously.
        Optional region filters discard reads overlapping an excluded interval.
        Set n_jobs=1 for serial execution or -1 for all CPUs.
        """
        if self.k < 1:
            raise ValueError("k must be at least 1")
        if batch_size < 1:
            raise ValueError("batch_size must be at least 1")

        batches = self.sequence_batches(
            bam_path,
            min_mapq,
            skip_duplicates,
            batch_size,
            require_contiguous_mapping=require_contiguous_mapping,
            remove_encode_blacklist=remove_encode_blacklist,
            remove_grc_excluded=remove_grc_excluded,
        )
        results = Parallel(
            n_jobs=n_jobs,
            backend="loky",
            return_as="generator",
            pre_dispatch="2*n_jobs",
        )(delayed(self._count_kmer_batch)(batch) for batch in batches)

        counts = Counter()
        total_reads = 0
        total_kmers = 0
        next_report = 100_000
        for batch_counts, batch_reads, batch_kmers in results:
            counts.update(batch_counts)
            total_reads += batch_reads
            total_kmers += batch_kmers
            if total_reads >= next_report:
                message = (
                    f"{bam_path}: processed {total_reads:,} reads, "
                    f"{total_kmers:,} k-mers"
                )
                print(message, flush=True)

                if log_path is not None:
                    with open(log_path, "a", encoding="utf-8") as log_file:
                        log_file.write(f"{message}\n")

                next_report = ((total_reads // 100_000) + 1) * 100_000

        return counts


class SyncMers(CanonicalKMer):
    def __init__(self, k, s, centromeres=None):
        super().__init__(k, centromeres)
        if not (1 <= s <= k):
            raise ValueError("Require 1 <= s <= k")
        self.s = s

    def _count_kmer_batch(self, read_records):
        """Count canonical closed syncmers by sequence in a worker process."""
        counts = Counter()
        total_kmers = 0

        for seq, _, reference_positions in read_records:
            dq = deque()
            for i in range(len(seq) - self.s + 1):
                smer = seq[i : i + self.s]
                canon_smer = canonical_kmer(smer) if "N" not in smer else "N"
                left = i - (self.k - self.s)

                while dq and dq[0][0] < left:
                    dq.popleft()
                while dq and dq[-1][1] > canon_smer:
                    dq.pop()
                dq.append((i, canon_smer))

                if left < 0:
                    continue
                min_position, min_smer = dq[0]

                if min_position == left or canon_smer == min_smer:
                    k_mer = seq[left : left + self.k]
                    if "N" in k_mer:
                        continue
                    if (
                        reference_positions is not None
                        and not is_contiguous_reference_kmer(
                            reference_positions[left : left + self.k]
                        )
                    ):
                        continue

                    counts[canonical_kmer(k_mer)] += 1
                    total_kmers += 1

        return counts, len(read_records), total_kmers
