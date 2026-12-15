"""Compute distinct and shared k-mer counts from both paired Parquet matrices without reading BAMs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

METHODS = ('canonical', 'closed_syncmers')
MIN_COUNT = 1  # Inclusive minimum for presence


def histogram(batches, min_count=MIN_COUNT):
    import numpy as np

    if min_count < 1:
        raise ValueError("Minimum count must be positive")
    joint = np.zeros((2, 2), dtype=np.int64)
    totals = [0, 0]
    for healthy, cancer in batches:
        bins = 2 * (healthy >= min_count).astype(np.int8) + (cancer >= min_count)
        joint += np.bincount(bins, minlength=4).reshape(2, 2)
        totals[0] += int(healthy.sum())
        totals[1] += int(cancer.sum())
    return joint, totals


def shared_statistics(joint):
    shared = int(joint[1, 1])
    healthy_only = int(joint[1, 0])
    cancer_only = int(joint[0, 1])
    return {
        'Healthy distinct': healthy_only + shared,
        'Cancer distinct': cancer_only + shared,
        'Total distinct (union)': healthy_only + cancer_only + shared,
        'Shared': shared,
        'Healthy only': healthy_only,
        'Cancer only': cancer_only,
    }


def count_batches(path):
    import pyarrow.parquet as pq

    for batch in pq.ParquetFile(path).iter_batches(columns=['healthy_count', 'cancer_count'], use_threads=False):
        yield batch.column(0).to_numpy(), batch.column(1).to_numpy()


def write_table(path, names, tables):
    with path.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['Metric', *names])
        for metric in tables[0]:
            writer.writerow([metric, *(table[metric] for table in tables)])


def generate_tables(root, *, min_count=MIN_COUNT, workers=2):
    import numpy as np

    path = root / 'manifest.json'
    manifest = json.loads(path.read_text())
    if manifest['status'] not in ('matrices_ready', 'complete'):
        raise ValueError('Incomplete matrices')

    def summarize(method):
        joint, totals = histogram(count_batches(root / method / 'counts.parquet'), min_count)
        expected = [manifest['samples'][g]['occurrences'][method] for g in ('healthy', 'cancer')]
        if totals != expected:
            raise ValueError(f'{method} matrix totals {totals} differ from extracted {expected}')
        return joint

    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = dict(zip(METHODS, pool.map(summarize, METHODS)))
    tables = []
    for method, joint in results.items():
        folder = root / method
        np.savez(folder / 'prevalence_histograms.npz', joint=joint,
                 healthy=joint.sum(axis=1), cancer=joint.sum(axis=0))
        stats = shared_statistics(joint)
        write_table(folder / 'shared_kmer_statistics.csv', ['Count'], [stats])
        tables.append(stats)
    write_table(root / 'comparison.csv', METHODS, tables)
    manifest.pop('literal_notebook', None)
    manifest.update(status='complete', raw_count_greater_than=min_count - 1)
    path.write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path,
                        default=Path(__file__).resolve().parents[1] / 'results/pair')
    parser.add_argument('--min-count', type=int, default=MIN_COUNT)
    parser.add_argument('--workers', type=int, choices=(1, 2), default=2)
    args = parser.parse_args()
    generate_tables(args.output_dir, min_count=args.min_count, workers=args.workers)
    print(args.output_dir / 'comparison.csv')
