import argparse
import numpy as np 
import pandas as pd 
import os
import collections
from collections import Counter
from joblib import Parallel, delayed
import pysam
import pickle
from collections.abc import Mapping

import pyarrow as pa
import pyarrow.parquet as pq

# GRCh38 centromere intervals (0-based, half-open). Reads on non-primary
# contigs are retained but receive arm=NA.
GRCH38_CENTROMERES = {
    "chr1": (121_700_000, 125_100_000), "chr2": (91_800_000, 96_000_000),
    "chr3": (87_800_000, 94_000_000), "chr4": (48_200_000, 51_800_000),
    "chr5": (46_100_000, 51_400_000), "chr6": (58_500_000, 62_600_000),
    "chr7": (58_100_000, 62_100_000), "chr8": (43_200_000, 47_200_000),
    "chr9": (42_200_000, 45_500_000), "chr10": (38_000_000, 41_600_000),
    "chr11": (51_000_000, 55_800_000), "chr12": (33_200_000, 37_800_000),
    "chr13": (16_500_000, 18_900_000), "chr14": (16_100_000, 18_200_000),
    "chr15": (17_500_000, 20_500_000), "chr16": (35_300_000, 38_400_000),
    "chr17": (22_700_000, 27_400_000), "chr18": (15_400_000, 21_500_000),
    "chr19": (24_200_000, 28_100_000), "chr20": (25_700_000, 30_400_000),
    "chr21": (10_900_000, 13_000_000), "chr22": (13_700_000, 17_400_000),
}

def reverse_complement(seq):
    table = str.maketrans("ACGT", "TGCA")
    return seq.translate(table)[::-1]

# we count the reverse complement as same 
def canonical_kmer(kmer):
    rc = reverse_complement(kmer)
    return min(kmer, rc)


def chromosome_arm(chromosome, position, centromeres=GRCH38_CENTROMERES):
    """Return p/q/centromere arm label for a 0-based reference position."""
    interval = centromeres.get(chromosome)
    if interval is None:
        return "NA"
    centromere_start, centromere_end = interval
    if position < centromere_start:
        return f"{chromosome}p"
    if position >= centromere_end:
        return f"{chromosome}q"
    return f"{chromosome}_centromere"


def _count_kmer_batch(read_records, k, centromeres):
    """Count k-mers by sequence and genomic locus in a worker process."""
    counts = Counter()
    total_kmers = 0
    for seq, chromosome, reference_positions in read_records:
        for i in range(len(seq) - k + 1):
            kmer = seq[i : i + k]
            if "N" in kmer:
                continue

            positions = reference_positions[i : i + k]
            # Exclude soft clips, insertions, deletions, and splice junctions:
            # a reported k-mer must map contiguously to the reference.
            if any(position is None for position in positions):
                continue
            if any(abs(b - a) != 1 for a, b in zip(positions, positions[1:])):
                continue

            # start = min(positions)
            # end = max(positions) + 1
            # arm = chromosome_arm(chromosome, start, centromeres)
            # start/end are stored internally as 0-based half-open coordinates.
            counts[canonical_kmer(kmer)] += 1
            total_kmers += 1
    return counts, len(read_records), total_kmers


def _sequence_batches(bam_path, k, min_mapq, skip_duplicates, batch_size):
    """Yield sequence, chromosome, and query-to-reference mapping batches."""
    batch = []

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

            if seq is None or len(seq) < k:
                continue

            reference_positions = read.get_reference_positions(full_length=True)
            batch.append((seq.upper(), read.reference_name, reference_positions))
            if len(batch) >= batch_size:
                yield batch
                batch = []

    if batch:
        yield batch


def count_kmers_from_bam(
    bam_path, k=21, min_mapq=0, skip_duplicates=False, n_jobs=32,
    batch_size=20_000, centromeres=None
):
    """Yield one ``Counter`` per processed BAM batch.

    Results are deliberately not merged into a single global ``Counter``:
    doing so makes memory usage proportional to all distinct k-mers in the
    BAM.  A k-mer can therefore occur in more than one yielded counter; its
    global count is the sum of those rows.  Pass this iterator directly to
    :func:`write_counts` for bounded-memory output.
    """
    if k < 1:
        raise ValueError("k must be at least 1")
    if batch_size < 1:
        raise ValueError("batch_size must be at least 1")

    if centromeres is None:
        centromeres = GRCH38_CENTROMERES

    batches = _sequence_batches(
        bam_path, k, min_mapq, skip_duplicates, batch_size
    )
    # loky uses processes, which bypasses Python's GIL for this CPU-heavy work.
    results = Parallel(
        n_jobs=n_jobs, backend="loky", return_as="generator", pre_dispatch="2*n_jobs"
    )(delayed(_count_kmer_batch)(batch, k, centromeres) for batch in batches)

    total_reads = 0
    total_kmers = 0
    next_report = 5_000_000
    for batch_counts, batch_reads, batch_kmers in results:
        total_reads += batch_reads
        total_kmers += batch_kmers
        if total_reads >= next_report:
            print(
                f"Processed {total_reads:,} reads; {total_kmers:,} k-mers",
                flush=True,
            )
            next_report = ((total_reads // 5_000_000) + 1) * 5_000_000

        yield batch_counts


def _count_batches(counts):
    """Normalize a legacy mapping or a stream of mappings to an iterator."""
    if isinstance(counts, Mapping):
        yield counts
    else:
        for batch in counts:
            if not isinstance(batch, Mapping):
                raise TypeError("counts must be a mapping or an iterable of mappings")
            yield batch


def _arrow_table(counts):
    items = counts.items()
    kmers, values = zip(*items) if counts else ((), ())
    return pa.table({
        "kmer": pa.array(kmers, type=pa.string()),
        "count": pa.array(values, type=pa.int64()),
    })


def write_counts(counts, output_path, save_as):
    """Write count batches as they arrive and return ``(rows, batches)``.

    Streamed CSV and Parquet output can contain repeated k-mers across
    batches. Consumers that need global counts should group by ``kmer`` and
    sum ``count`` (as ``aggregate_kmer_batched.py`` already does).
    """
    rows_written = 0
    batches_written = 0
    batches = _count_batches(counts)

    if save_as == "csv":
        with open(output_path, "w") as out:
            out.write("kmer,count\n")

            for batch in batches:
                out.writelines(f"{kmer},{count}\n" for kmer, count in batch.items())
                rows_written += len(batch)
                batches_written += 1
                out.flush()

    elif save_as == "pickle":
        if not isinstance(counts, Mapping):
            raise ValueError(
                "streamed pickle output is not supported because it would break "
                "single-object pickle compatibility; use csv or parquet"
            )
        with open(output_path, "wb") as out:
            pickle.dump(counts, out)
        rows_written = len(counts)
        batches_written = 1

    elif save_as == "parquet":
        schema = pa.schema([("kmer", pa.string()), ("count", pa.int64())])
        with pq.ParquetWriter(output_path, schema, compression="zstd") as writer:
            for batch in batches:
                if batch:
                    writer.write_table(_arrow_table(batch))
                    rows_written += len(batch)
                batches_written += 1

    else:
        raise ValueError(
            "save_as must be one of: 'csv', 'pickle', 'parquet'"
        )

    return rows_written, batches_written



def main():
    import time
    parser = argparse.ArgumentParser(description="Count canonical k-mers from BAM")

    parser.add_argument("-bam", help="Input BAM file")

    parser.add_argument("-output", help="Output CSV")

    parser.add_argument("-k", type=int, default=21, help="k-mer length (default: 21)")

    parser.add_argument(
        "--min-mapq", type=int, default=0, help="Minimum mapping quality"
    )

    parser.add_argument(
        "--skip-duplicates",
        action="store_true",
        help="Skip reads marked as PCR/optical duplicates",
    )
    parser.add_argument(
        "--jobs", type=int, default=-1, help="Worker processes (default: all CPUs)"
    )
    parser.add_argument(
        "--batch-size", type=int, default=100_000, help="Reads sent to each worker"
    )
    parser.add_argument(
        "--save-as", type=str, default="csv",
        choices=("csv", "pickle", "parquet"),
        help="output format (streaming is supported by csv and parquet)"
    )

    args = parser.parse_args()

    start_time = time.time()

    counts = count_kmers_from_bam(
        args.bam, k=args.k, min_mapq=args.min_mapq,
        skip_duplicates=args.skip_duplicates, n_jobs=args.jobs, batch_size=args.batch_size
    )

    rows_written, batches_written = write_counts(
        counts, args.output, save_as=args.save_as
    )

    end_time = time.time()
    execution_time = end_time - start_time
    minutes = int(execution_time // 60)
    seconds = int(execution_time % 60)
    print(f"Execution time: {minutes} minutes and {seconds} seconds")

    print(f"Wrote {rows_written:,} count rows in {batches_written:,} batches")
    print(f"Output written to: {args.output}")



if __name__ == "__main__":
    main()

## Example ##

# file_name = sample_bam_files[0]
# print(file_name)
# out_file_root = file_name.replace(".bam", '')
# file_path = os.path.join("../bams/", file_name)
# counts = count_kmers_from_bam(bam_path=file_path, k=21, min_mapq=30, skip_duplicates=False, n_jobs=36,
#     batch_size=20_000, centromeres=None
# )

# output_path = os.path.join("../data/counts", out_file_root + ".counts")
# write_counts(counts, output_path)
