import csv
from dataclasses import dataclass
from pathlib import Path
import pysam
from collections import Counter
from itertools import islice
import re
from config import InputConfig, FilterConfig, ExecutionConfig

@dataclass
class Sample:
    sample_id: str
    bam_path: Path
    cancer_status: str | None


class SampleLoader:

    def __init__(self, config: InputConfig):
        self.config = config

    def normalize_sample_id(self, sample_id: str) -> str:
        return sample_id.strip().replace("_comb.", ".")

    def get_bam_path(self, sample_id: str) -> Path:
        return self.config.bam_dir / (
            sample_id + self.config.bam_suffix
        )

    def load_samples(self) -> list[Sample]:

        samples = []
        seen_ids = set()

        with open(self.config.samples_csv, "r", newline="",
                  encoding="utf-8-sig") as file:

            reader = csv.DictReader(file)

            if self.config.sample_id_column not in (reader.fieldnames or []):
                raise ValueError("Sample ID column not found in CSV")

            for row in reader:

                if (self.config.max_samples is not None
                        and len(samples) >= self.config.max_samples):
                    break

                sample_id = self.normalize_sample_id(
                    row[self.config.sample_id_column] or ""
                )

                if not sample_id:
                    raise ValueError("Empty sample ID found in CSV")

                if sample_id in seen_ids:
                    raise ValueError(f"Duplicate sample ID: {sample_id}")

                seen_ids.add(sample_id)

                bam_path = self.get_bam_path(sample_id)

                cancer_status = row.get(
                    self.config.cancer_status_column
                )

                samples.append(
                    Sample(
                        sample_id=sample_id,
                        bam_path=bam_path,
                        cancer_status=cancer_status.strip()
                        if cancer_status else None
                    )
                )

        if not samples:
            raise ValueError("No samples found")

        self.validate_samples(samples)

        return samples

    def validate_samples(self, samples: list[Sample]):

        missing = [
            sample.bam_path
            for sample in samples
            if not sample.bam_path.is_file()
        ]

        if missing:
            missing_paths = "\n".join(str(path) for path in missing)

            raise FileNotFoundError(
                f"{len(missing)} BAM files missing:\n{missing_paths}"
            )


class BAMReader:

    def __init__(self, bam_path: Path):
        self.bam_path = bam_path

    def read_records(self):

        with pysam.AlignmentFile(
            str(self.bam_path),
            "rb",
            threads=4
        ) as bam:

            for read in bam.fetch(until_eof=True):
                yield read


class ReadFilter:

    def __init__(self, config: FilterConfig, k: int):
        self.config = config
        self.k = k

    def rejection_reason(self, read) -> str | None:

        if self.config.skip_unmapped and read.is_unmapped:
            return "unmapped"

        if self.config.skip_secondary and read.is_secondary:
            return "secondary"

        if self.config.skip_supplementary and read.is_supplementary:
            return "supplementary"

        if self.config.skip_duplicates and read.is_duplicate:
            return "duplicate"

        if self.config.skip_qcfail and read.is_qcfail:
            return "qc_failed"

        if self.config.skip_mapq_unavailable:
            if read.mapping_quality == 255:
                return "mapq_unavailable"

        if self.config.enable_mapq_filter:
            if read.mapping_quality < self.config.min_mapq:
                return "low_mapq"

        if not read.query_sequence:
            return "missing_sequence"

        if len(read.query_sequence) < self.k:
            return "short_read"

        return None

    def passes_filter(self, read) -> bool:
        return self.rejection_reason(read) is None

@dataclass
class BatchRead:
    query_sequence: str
    reference_positions: list[int | None] | None
    query_qualities: list[int] | None
    is_unmapped: bool

class KmerFilter:

    def __init__(self, config: FilterConfig, k: int):
        self.config = config
        self.k = k

    def valid_segments(self, read: BatchRead) -> list[str]:

        sequence = read.query_sequence.upper()
        segments = []

        positions = None
        qualities = None

        if self.config.require_contiguous_reference:
            if read.is_unmapped:
                return []

            positions = read.reference_positions

        if self.config.enable_base_quality_filter:
            qualities = read.query_qualities

            if qualities is None:
                raise ValueError("Base qualities unavailable")

        # Fast path for contiguous, unambiguous sequences
        if (
            isinstance(positions, range)
            and qualities is None
            and re.fullmatch(r"[ACGT]+", sequence) is not None
        ):
            if len(sequence) >= self.k:
                return [sequence]

            return []

        start = 0
        previous_position = None

        for i, base in enumerate(sequence):

            invalid = base not in "ACGT"

            if base not in "ACGTN":
                if self.config.unexpected_base_policy == "error":
                    raise ValueError(f"Unexpected base: {base}")

            position = (
                positions[i] if positions is not None else None
            )

            # Check whether the base maps to the reference
            if positions is not None and position is None:
                invalid = True

            # Optional base-quality filtering
            if qualities is not None:
                if qualities[i] < self.config.min_base_quality:
                    invalid = True

            # End segment at an invalid base
            if invalid:

                if i - start >= self.k:
                    segments.append(sequence[start:i])

                start = i + 1
                previous_position = None
                continue

            # Check reference-coordinate continuity
            if positions is not None and previous_position is not None:

                if abs(position - previous_position) != 1:

                    if i - start >= self.k:
                        segments.append(sequence[start:i])

                    start = i

            previous_position = position

        # Retain the final valid segment
        if len(sequence) - start >= self.k:
            segments.append(sequence[start:])

        return segments

class BatchReader:

    def __init__(
        self,
        reader: BAMReader,
        read_filter: ReadFilter,
        config: ExecutionConfig
    ):
        self.reader = reader
        self.read_filter = read_filter
        self.config = config

        self.stats = Counter()

    def prepare_read(self, read) -> BatchRead:

        filter_config = self.read_filter.config

        positions = None
        qualities = None

        if filter_config.require_contiguous_reference:
            if not read.is_unmapped:
                positions = read.get_reference_positions(
                    full_length=True
                )

        if filter_config.enable_base_quality_filter:
            if read.query_qualities is not None:
                qualities = list(read.query_qualities)

        return BatchRead(
            query_sequence=read.query_sequence,
            reference_positions=positions,
            query_qualities=qualities,
            is_unmapped=read.is_unmapped
        )

    def read_batches(self):

        self.stats.clear()
        batch = []

        records = self.reader.read_records()

        if self.config.max_reads is not None:
            records = islice(
                records, self.config.max_reads
            )

        for read in records:

            self.stats["total_reads"] += 1

            # Read-level filtering
            reason = self.read_filter.rejection_reason(read)

            if reason is not None:
                self.stats["rejected_reads"] += 1
                self.stats[reason] += 1
                continue

            self.stats["accepted_reads"] += 1

            # Prepare read for parallel processing
            batch.append(self.prepare_read(read))

            if len(batch) >= self.config.batch_size:

                self.stats["total_batches"] += 1

                yield batch
                batch = []

        # Return remaining reads
        if batch:
            self.stats["total_batches"] += 1
            yield batch