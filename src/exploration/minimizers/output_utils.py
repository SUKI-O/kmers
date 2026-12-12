import pickle
import struct
from pathlib import Path
from time import perf_counter

from kmer_utils import KmerEncoder

import os
import psutil
import multiprocessing as mp

import csv
import json
import logging

from dataclasses import asdict

class BinaryWriter:

    RECORD = struct.Struct("<QQ")

    def write_bins(self, bins, output_dir: Path):

        start = perf_counter()

        output_dir.mkdir(
            parents=True,
            exist_ok=False
        )

        total_bytes = 0
        total_records = 0

        for bin_id, bin_counts in enumerate(bins):

            file_path = output_dir / f"bin_{bin_id:03d}.bin"

            with open(file_path, "wb") as file:

                for kmer, count in bin_counts.items():

                    file.write(
                        self.RECORD.pack(kmer, count)
                    )

            total_bytes += file_path.stat().st_size
            total_records += len(bin_counts)

        elapsed = perf_counter() - start

        return {
            "binary_write_seconds": elapsed,
            "binary_output_bytes": total_bytes,
            "binary_output_mb": total_bytes / 1_000_000,
            "binary_records": total_records,
            "binary_files": len(bins)
        }

class StringWriter:

    def __init__(self, encoder: KmerEncoder):
        self.encoder = encoder

    def write_bins(
        self,
        bins,
        output_dir: Path | None = None,
        dictionary_path: Path | None = None
    ):

        if output_dir is None and dictionary_path is None:
            return {}

        if dictionary_path is not None:
            if dictionary_path.exists():
                raise FileExistsError(dictionary_path)

            dictionary_path.parent.mkdir(
                parents=True,
                exist_ok=True
            )

        if output_dir is not None:
            output_dir.mkdir(
                parents=True,
                exist_ok=False
            )

        decoding_seconds = 0
        string_write_seconds = 0
        dictionary_build_seconds = 0
        dictionary_write_seconds = 0

        string_bytes = 0
        string_records = 0
        string_files = 0

        dictionary_bytes = 0

        combined_counts = (
            {} if dictionary_path is not None else None
        )

        for bin_id, bin_counts in enumerate(bins):

            # Decode each distinct k-mer once
            start = perf_counter()

            decoded_records = [
                (self.encoder.decode(kmer), count)
                for kmer, count in bin_counts.items()
            ]

            decoding_seconds += perf_counter() - start

            # Write string bin if enabled
            if output_dir is not None:

                start = perf_counter()

                file_path = (
                    output_dir / f"bin_{bin_id:03d}.tsv"
                )

                with open(file_path, "w", encoding="ascii") as file:

                    for kmer, count in decoded_records:
                        file.write(f"{kmer}\t{count}\n")

                string_write_seconds += perf_counter() - start

                string_bytes += file_path.stat().st_size
                string_records += len(decoded_records)
                string_files += 1

            # Build combined dictionary if enabled
            if combined_counts is not None:

                start = perf_counter()

                combined_counts.update(decoded_records)

                dictionary_build_seconds += (
                    perf_counter() - start
                )

            del decoded_records

        # Serialize combined dictionary
        if dictionary_path is not None:

            start = perf_counter()

            with open(dictionary_path, "xb") as file:

                pickle.dump(
                    combined_counts,
                    file,
                    protocol=pickle.HIGHEST_PROTOCOL
                )

            dictionary_write_seconds = perf_counter() - start

            dictionary_bytes = dictionary_path.stat().st_size

        return {
            "decoding_seconds": decoding_seconds,

            "string_write_seconds": string_write_seconds,
            "string_output_bytes": string_bytes,
            "string_output_mb": string_bytes / 1_000_000,
            "string_records": string_records,
            "string_files": string_files,

            "dictionary_build_seconds": dictionary_build_seconds,
            "dictionary_write_seconds": dictionary_write_seconds,
            "dictionary_output_bytes": dictionary_bytes,
            "dictionary_output_mb": dictionary_bytes / 1_000_000,
            "dictionary_records": (
                len(combined_counts)
                if combined_counts is not None else 0
            )
        }


def monitor_memory(
    parent_pid,
    stop_event,
    peak_main,
    peak_tree,
    interval
):

    parent = psutil.Process(parent_pid)
    monitor_pid = os.getpid()

    while True:

        try:
            main_rss = parent.memory_info().rss
            tree_rss = main_rss

            for child in parent.children(recursive=True):

                # Exclude the memory-monitoring process itself
                if child.pid == monitor_pid:
                    continue

                try:
                    tree_rss += child.memory_info().rss

                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    continue

            peak_main.value = max(
                peak_main.value, main_rss
            )

            peak_tree.value = max(
                peak_tree.value, tree_rss
            )

        except psutil.NoSuchProcess:
            break

        if stop_event.wait(interval):
            break


class MemoryMonitor:

    def __init__(self):

        self.interval = 0.2

        context = mp.get_context("fork")

        self.stop_event = context.Event()

        self.peak_main = context.Value("Q", 0)
        self.peak_tree = context.Value("Q", 0)

        self.process = context.Process(
            target=monitor_memory,
            args=(
                os.getpid(),
                self.stop_event,
                self.peak_main,
                self.peak_tree,
                self.interval
            ),
            daemon=True
        )

    def __enter__(self):

        self.process.start()

        return self

    def __exit__(self, exc_type, exc_value, traceback):

        self.stop_event.set()
        self.process.join()

    def get_metrics(self):

        return {
            "peak_ram_mb":
                self.peak_main.value / (1024 ** 2),

            "peak_process_tree_ram_mb":
                self.peak_tree.value / (1024 ** 2)
        }

class MetricsWriter:

    def write_json(self, data, file_path: Path):

        with open(file_path, "x", encoding="utf-8") as file:

            json.dump(
                data,
                file,
                indent=4,
                default=str
            )

    def write_csv(self, records, file_path: Path):

        if not records:
            return

        fieldnames = list(dict.fromkeys(
            key
            for record in records
            for key in record
        ))

        with open(
            file_path,
            "x",
            newline="",
            encoding="utf-8"
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=fieldnames
            )

            writer.writeheader()
            writer.writerows(records)

    def save_metrics(self, metrics, output_dir: Path):

        self.write_json(
            metrics,
            output_dir / "metrics.json"
        )

        self.write_csv(
            [metrics],
            output_dir / "metrics.csv"
        )

    def save_config(self, config, output_dir: Path):

        self.write_json(
            asdict(config),
            output_dir / "config.json"
        )

    def save_bin_statistics(
        self,
        bin_stats,
        output_dir: Path
    ):

        self.write_csv(
            bin_stats,
            output_dir / "bin_statistics.csv"
        )

def setup_logger(log_path: Path):

    logger = logging.getLogger(str(log_path.resolve()))

    logger.setLevel(logging.INFO)
    logger.propagate = False

    formatter = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(message)s"
    )

    file_handler = logging.FileHandler(
        log_path,
        mode="x"
    )

    file_handler.setFormatter(formatter)

    console_handler = logging.StreamHandler()
    console_handler.setFormatter(formatter)

    logger.addHandler(file_handler)
    logger.addHandler(console_handler)

    return logger

def close_logger(logger):

    for handler in logger.handlers[:]:

        handler.close()
        logger.removeHandler(handler)