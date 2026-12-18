import gzip
import pickle
from pathlib import Path
from collections import Counter
from time import perf_counter

from pipeline_workers import format_duration, peak_rss_mib, progress_summary, run_tasks
from supermer_cqf import SupermerCQF, split_supermer


def _count_bin(task):
    name, shards, k, q, integer_keys, cqf_dir = task
    source_bytes = sum(path.stat().st_size for path in shards)
    cqf = SupermerCQF(k=k, q=q)
    supermers = fragments = expected = 0
    for path in shards:
        with path.open() as source:
            for line in source:
                supermer = line.strip()
                supermers += 1
                expected += len(supermer) // 2 - k + 1
                for fragment in split_supermer(supermer, k=k):
                    cqf.insert(fragment)
                    fragments += 1

    counts = cqf.kmer_counts()
    if sum(counts.values()) != expected:
        raise ValueError(f"Count mismatch in {name}")
    if integer_keys:
        counts = {int(bits, 2): count for bits, count in counts.items()}

    saved_bytes = saved_files = 0
    save_seconds = 0.0
    if cqf_dir is not None:
        start = perf_counter()
        path = cqf_dir / f"cqf_{name.removeprefix('bin_')}.pkl.gz"
        with gzip.open(path, "xb", compresslevel=1) as output:
            pickle.dump(cqf, output, protocol=pickle.HIGHEST_PROTOCOL)
        saved_bytes = path.stat().st_size
        saved_files = 1
        save_seconds = perf_counter() - start

    load = cqf.size / cqf.capacity
    print(
        f"{name}.txt | Super-mers: {supermers:,} | Distinct fragments: {cqf.size:,} | "
        f"Load: {load:.2%} | Validation: PASS",
        flush=True,
    )
    return (counts, supermers, fragments, cqf.size, expected, load, saved_bytes,
            saved_files, save_seconds, peak_rss_mib(), source_bytes)


def process_cqf_bins(bin_dir=None, k=21, q=20, *, metrics=None, integer_keys=False,
                     cqf_dir=None, workers=1, bin_shards=None):
    """Count either ordinary bin files or grouped shards of logical bins."""
    if (bin_dir is None) == (bin_shards is None):
        raise ValueError("Provide exactly one of bin_dir or bin_shards")
    if bin_shards is None:
        bins = [(p.stem, [p]) for p in sorted(Path(bin_dir).glob("bin_*.txt"))]
        if not bins:
            raise FileNotFoundError(f"No bins found in {bin_dir}")
    else:
        bins = [(f"bin_{bin_id:03d}", paths) for bin_id, paths in bin_shards.items()]

    if cqf_dir is not None and bins:
        cqf_dir = Path(cqf_dir)
        cqf_dir.mkdir(parents=True, exist_ok=False)

    global_counts = Counter()
    total_supermers = total_fragments = total_distinct_fragments = expected_kmers = 0
    largest_bin = cqf_bytes = cqf_files = 0
    max_cqf_load = cqf_save_seconds = peak_process_rss = 0.0
    start = perf_counter()

    # Submit expensive bins first, then let the next free worker take a bin.
    bins.sort(key=lambda item: -sum(path.stat().st_size for path in item[1]))
    total_source_bytes = sum(path.stat().st_size for _, paths in bins for path in paths)
    completed_source_bytes = 0
    completed_bins = 0
    tasks = ((name, paths, k, q, integer_keys, cqf_dir) for name, paths in bins)
    for result in run_tasks(_count_bin, tasks, workers):
        (counts, supermers, fragments, distinct, expected, load,
         saved_bytes, saved_files, save_seconds, rss, source_bytes) = result
        global_counts.update(counts)
        total_supermers += supermers
        total_fragments += fragments
        total_distinct_fragments += distinct
        expected_kmers += expected
        largest_bin = max(largest_bin, supermers)
        max_cqf_load = max(max_cqf_load, load)
        cqf_bytes += saved_bytes
        cqf_files += saved_files
        cqf_save_seconds += save_seconds
        peak_process_rss = max(peak_process_rss, rss)
        completed_bins += 1
        completed_source_bytes += source_bytes
        print(
            f"CQF progress: {completed_bins}/{len(bins)} bins | "
            f"{progress_summary(completed_source_bytes, total_source_bytes, perf_counter() - start)}",
            flush=True,
        )

    recovered_kmers = sum(global_counts.values())
    if expected_kmers != recovered_kmers:
        raise ValueError("Global CQF occurrence-count mismatch")

    print("\nFinal CQF metrics:")
    print(f"Bins processed: {len(bins)}")
    print(f"Total super-mers: {total_supermers:,}")
    print(f"Total fragments: {total_fragments:,}")
    print(f"Distinct fragments across bins: {total_distinct_fragments:,}")
    print(f"Distinct canonical k-mers: {len(global_counts):,}")
    print(f"Expected k-mers: {expected_kmers:,}")
    print(f"Recovered k-mers: {recovered_kmers:,}")
    print(f"Runtime: {format_duration(perf_counter() - start)}")
    print("Global occurrence-count validation: PASS")

    if metrics is not None:
        metrics.update(total_supermers=total_supermers, total_fragments=total_fragments,
                       distinct_fragments=total_distinct_fragments, largest_bin=largest_bin,
                       max_cqf_load=max_cqf_load, cqf_bytes=cqf_bytes, cqf_files=cqf_files,
                       cqf_save_seconds=cqf_save_seconds, peak_cqf_process_rss_mib=peak_process_rss)
    return global_counts


if __name__ == "__main__":
    process_cqf_bins(bin_dir="results/combined_bins_splitmix64", k=21, q=20)
