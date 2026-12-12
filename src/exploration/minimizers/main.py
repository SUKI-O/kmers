import argparse
from pathlib import Path
from time import perf_counter

from config import (
    InputConfig,
    FilterConfig,
    KmerConfig,
    ExecutionConfig,
    OutputConfig,
    PipelineConfig
)

from data_utils import (
    SampleLoader,
    BAMReader,
    ReadFilter,
    BatchReader
)

from kmer_utils import (
    KmerEncoder,
    ParallelCounter
)

from output_utils import (
    BinaryWriter,
    StringWriter,
    MemoryMonitor,
    MetricsWriter,
    setup_logger,
    close_logger
)


def process_sample(sample, config, run_id):

    start = perf_counter()

    output_dir = (
        config.output.output_dir
        / run_id
        / sample.sample_id
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=False
    )

    logger = setup_logger(
        output_dir / "pipeline.log"
    )

    try:

        logger.info(f"Processing sample: {sample.sample_id}")
        logger.info(f"BAM: {sample.bam_path}")

        metrics_writer = MetricsWriter()
        metrics_writer.save_config(config, output_dir)

        metrics = {
            "sample_id": sample.sample_id,
            "cancer_status": sample.cancer_status,
            "bam_path": str(sample.bam_path),
            "bam_size_bytes": sample.bam_path.stat().st_size,
            "k": config.kmer.k,
            "m": config.kmer.m,
            "canonical": config.kmer.canonical,
            "enable_minimizer": config.kmer.enable_minimizer,
            "batch_size": config.execution.batch_size,
            "max_reads": config.execution.max_reads,
            "min_mapq": config.filtering.min_mapq,
            "require_contiguous_reference":
                config.filtering.require_contiguous_reference
        }

        # Prepare counting pipeline
        reader = BAMReader(sample.bam_path)

        read_filter = ReadFilter(
            config.filtering,
            config.kmer.k
        )

        batch_reader = BatchReader(
            reader,
            read_filter,
            config.execution
        )

        counter = ParallelCounter(
            config.kmer,
            config.filtering,
            config.execution
        )

        # Counting and merging
        logger.info("Starting counting pipeline")

        with MemoryMonitor() as counting_monitor:

            global_counter, counting_metrics = counter.run(
                batch_reader,
                logger=logger
            )

        counting_memory = counting_monitor.get_metrics()

        metrics.update(batch_reader.stats)
        metrics.update(global_counter.stats)
        metrics.update(counting_metrics)

        metrics["total_kmers"] = global_counter.total_kmers()
        metrics["distinct_kmers"] = global_counter.distinct_kmers()
        metrics["num_bins"] = len(global_counter.bins)

        elapsed = metrics["counting_pipeline_seconds"]

        metrics["kmers_per_second"] = (
            metrics["total_kmers"] / elapsed
            if elapsed > 0 else 0
        )

        logger.info(
            f"Total k-mers: {metrics['total_kmers']:,}"
        )

        logger.info(
            f"Distinct k-mers: {metrics['distinct_kmers']:,}"
        )

        logger.info(
            f"Counting pipeline seconds: {elapsed:.4f}"
        )

        # Validate read and k-mer counts
        assert (
            batch_reader.stats["total_reads"]
            == batch_reader.stats["accepted_reads"]
            + batch_reader.stats["rejected_reads"]
        )

        assert (
            global_counter.stats["accepted_reads"]
            == batch_reader.stats["accepted_reads"]
        )

        assert (
            global_counter.stats["total_kmers"]
            == metrics["total_kmers"]
        )

        # Output generation
        logger.info("Starting output generation")

        output_start = perf_counter()

        with MemoryMonitor() as output_monitor:

            if config.output.save_binary_bins:

                logger.info("Writing binary bins")

                binary_metrics = BinaryWriter().write_bins(
                    global_counter.bins,
                    output_dir / "binary_bins"
                )

                metrics.update(binary_metrics)

            if (
                config.output.save_string_bins
                or config.output.save_dictionary
            ):

                logger.info("Decoding distinct k-mers")

                encoder = KmerEncoder(config.kmer)

                string_writer = StringWriter(encoder)

                string_metrics = string_writer.write_bins(
                    global_counter.bins,
                    output_dir=(
                        output_dir / "string_bins"
                        if config.output.save_string_bins
                        else None
                    ),
                    dictionary_path=(
                        output_dir / "counts.pkl"
                        if config.output.save_dictionary
                        else None
                    )
                )

                metrics.update(string_metrics)

        output_memory = output_monitor.get_metrics()

        metrics["output_generation_seconds"] = (
            perf_counter() - output_start
        )

        # Separate memory measurements
        for name, value in counting_memory.items():
            metrics[f"counting_{name}"] = value

        for name, value in output_memory.items():
            metrics[f"output_{name}"] = value

        # Overall sampled peak RAM
        for name in counting_memory:

            metrics[name] = max(
                counting_memory[name],
                output_memory[name]
            )

        # Bin-level statistics
        bin_stats = global_counter.bin_statistics()

        metrics_writer.save_bin_statistics(
            bin_stats,
            output_dir
        )

        metrics["total_runtime_seconds"] = (
            perf_counter() - start
        )

        metrics_writer.save_metrics(
            metrics,
            output_dir
        )

        logger.info("Sample completed successfully")

        return metrics

    except Exception:

        logger.exception("Sample processing failed")
        raise

    finally:

        close_logger(logger)


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--samples-csv",
        type=Path,
        required=True
    )

    parser.add_argument(
        "--bam-dir",
        type=Path,
        default=Path("../../bams")
    )

    parser.add_argument(
        "--sample-id",
        type=str,
        required=True
    )

    parser.add_argument(
        "--run-id",
        type=str,
        required=True
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results")
    )

    parser.add_argument("--k", type=int, default=21)
    parser.add_argument("--m", type=int, default=9)
    parser.add_argument("--num-bins", type=int, default=64)

    parser.add_argument("--workers", type=int, default=None)

    parser.add_argument(
        "--batch-size",
        type=int,
        default=50_000
    )

    parser.add_argument(
        "--max-reads",
        type=int,
        default=None
    )

    parser.add_argument(
        "--minimizer",
        action=argparse.BooleanOptionalAction,
        default=True
    )

    parser.add_argument(
        "--save-binary-bins",
        action=argparse.BooleanOptionalAction,
        default=True
    )

    parser.add_argument(
        "--save-string-bins",
        action=argparse.BooleanOptionalAction,
        default=True
    )

    parser.add_argument(
        "--save-dictionary",
        action=argparse.BooleanOptionalAction,
        default=True
    )

    args = parser.parse_args()

    if args.workers is not None and args.workers < 1:
        parser.error("--workers must be positive")

    if args.batch_size < 1:
        parser.error("--batch-size must be positive")

    if args.max_reads is not None and args.max_reads < 1:
        parser.error("--max-reads must be positive")

    if (
        Path(args.run_id).name != args.run_id
        or args.run_id in ("", ".", "..")
    ):
        parser.error("--run-id must be a directory name")

    config = PipelineConfig(

        input=InputConfig(
            samples_csv=args.samples_csv.resolve(),
            bam_dir=args.bam_dir.resolve()
        ),

        filtering=FilterConfig(),

        kmer=KmerConfig(
            k=args.k,
            m=args.m,
            num_bins=args.num_bins,
            canonical=True,
            enable_minimizer=args.minimizer
        ),

        execution=ExecutionConfig(
            enable_parallel=args.workers != 1,
            num_workers=args.workers,
            batch_size=args.batch_size,
            max_reads=args.max_reads
        ),

        output=OutputConfig(
            output_dir=args.output_dir.resolve(),
            save_binary_bins=args.save_binary_bins,
            save_string_bins=args.save_string_bins,
            save_dictionary=args.save_dictionary
        )
    )

    loader = SampleLoader(config.input)

    samples = loader.load_samples()

    sample_id = loader.normalize_sample_id(args.sample_id)

    sample = next(
        (
            sample for sample in samples
            if sample.sample_id == sample_id
        ),
        None
    )

    if sample is None:
        raise ValueError(
            f"Sample not found: {sample_id}"
        )

    process_sample(
        sample,
        config,
        args.run_id
    )


if __name__ == "__main__":
    main()