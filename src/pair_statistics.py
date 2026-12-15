"""Recompute df_shared from both paired Parquet matrices without reading BAMs."""
import argparse
import csv
import json
from pathlib import Path

METHODS = ('canonical', 'closed_syncmers')
MIN_COUNT = 2  # Strictly greater, as in kmer_analysis.ipynb


def histogram(batches):
    import numpy as np

    joint = np.zeros((2, 2), dtype=np.int64)
    totals = [0, 0]
    for healthy, cancer in batches:
        bins = 2 * (healthy > MIN_COUNT).astype(np.int8) + (cancer > MIN_COUNT)
        joint += np.bincount(bins, minlength=4).reshape(2, 2)
        totals[0] += int(healthy.sum())
        totals[1] += int(cancer.sum())
    return joint, totals


def shared_statistics(joint, literal=False):
    common = int(joint[1, 1])
    singletons = int(joint[1, 0]) + int(joint[0, 1])
    union = common + singletons
    # Each prevalence is binary. Only (0,0) and (1,1) pass the tolerance.
    return {
        'Total distinct (union)': union,
        'Common': common,
        'Global universal': common,
        'Global core (>=90%)': common,
        'Global equally enriched': 2 if literal else common,
        'Global singletons': singletons,
        'Jaccard similarity': common / union if union else float('nan'),
    }


def count_batches(path):
    import pyarrow.parquet as pq

    for batch in pq.ParquetFile(path).iter_batches(columns=['healthy_count', 'cancer_count']):
        yield batch.column(0).to_numpy(), batch.column(1).to_numpy()


def write_table(path, names, tables):
    with path.open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['', *names])
        for metric in tables[0]:
            writer.writerow([metric, *(table[metric] for table in tables)])


def generate_tables(root, literal=False):
    import numpy as np

    path = root / 'manifest.json'
    manifest = json.loads(path.read_text())
    if manifest['status'] not in ('matrices_ready', 'complete'):
        raise ValueError('Incomplete matrices')
    results = {}
    for method in METHODS:
        joint, totals = histogram(count_batches(root / method / 'counts.parquet'))
        expected = [manifest['samples'][g]['occurrences'][method] for g in ('healthy', 'cancer')]
        if totals != expected:
            raise ValueError(f'{method} matrix totals {totals} differ from extracted {expected}')
        results[method] = joint
    tables = []
    for method, joint in results.items():
        folder = root / method
        np.savez(folder / 'prevalence_histograms.npz', joint=joint,
                 healthy=joint.sum(axis=1), cancer=joint.sum(axis=0))
        stats = shared_statistics(joint, literal)
        write_table(folder / 'shared_kmer_statistics.csv', ['Count'], [stats])
        tables.append(stats)
    write_table(root / 'comparison.csv', METHODS, tables)
    manifest.update(status='complete', raw_count_greater_than=MIN_COUNT,
                    literal_notebook=literal)
    path.write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path,
                        default=Path(__file__).resolve().parents[1] / 'results/pair')
    parser.add_argument('--literal-notebook', action='store_true')
    args = parser.parse_args()
    generate_tables(args.output_dir, args.literal_notebook)
    print(args.output_dir / 'comparison.csv')
