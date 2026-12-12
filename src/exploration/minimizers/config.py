from dataclasses import dataclass
from pathlib import Path

@dataclass
class FilterConfig:

    # Alignment flags
    skip_unmapped: bool = True
    skip_secondary: bool = True
    skip_supplementary: bool = True
    skip_duplicates: bool = False
    skip_qcfail: bool = False

    # Mapping quality
    enable_mapq_filter: bool = True
    min_mapq: int = 30
    skip_mapq_unavailable: bool = False

    # Sequence filtering
    require_contiguous_reference: bool = True
    unexpected_base_policy: str = "error"

    # Base quality
    enable_base_quality_filter: bool = False
    min_base_quality: int = 20

@dataclass
class InputConfig:

    samples_csv: Path
    bam_dir: Path

    sample_id_column: str = "sdfsd"
    cancer_status_column: str = "Cancer_Status"
    bam_suffix: str = ".hg38.RG.bam"

    max_samples: int | None = None

@dataclass
class KmerConfig:

    # K-mer parameters
    k: int = 21
    canonical: bool = True

    # Minimizer partitioning
    enable_minimizer: bool = True
    m: int = 9
    num_bins: int = 64

@dataclass
class ExecutionConfig:

    # Parallel processing
    enable_parallel: bool = True
    num_workers: int | None = None

    # Batch processing
    batch_size: int = 50_000
    max_reads: int | None = None

    # Counting
    counting_backend: str = "counter"

    # Progress tracking
    # progress_interval: int = 1_000_000
    progress_interval: int = 10_000

@dataclass
class OutputConfig:

    output_dir: Path = Path("results")

    # Count outputs
    save_binary_bins: bool = True
    save_string_bins: bool = True
    save_dictionary: bool = True

@dataclass
class PipelineConfig:

    input: InputConfig
    filtering: FilterConfig
    kmer: KmerConfig
    execution: ExecutionConfig
    output: OutputConfig