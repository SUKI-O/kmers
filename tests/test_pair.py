import csv
from collections import Counter
import importlib.util
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

SRC = Path(__file__).resolve().parents[1] / 'src'
sys.path.insert(0, str(SRC))
import analyze_pair as pair
import pair_statistics as stats


class PairTests(unittest.TestCase):
    def test_threshold(self):
        joint, totals = stats.histogram([(np.array([2, 3, 0]), np.array([2, 0, 3])),
                                         (np.array([3, 4]), np.array([3, 5]))])
        self.assertEqual(totals, [12, 13])
        self.assertEqual(joint.tolist(), [[1, 1], [1, 2]])
        self.assertEqual(list(stats.shared_statistics(joint).values()), [4, 2, 2, 2, 2, 2, .5])

    def test_empty(self):
        joint, _ = stats.histogram([])
        self.assertTrue(math.isnan(stats.shared_statistics(joint)['Jaccard similarity']))
        self.assertEqual(stats.shared_statistics(joint)['Global equally enriched'], 0)
        self.assertEqual(stats.shared_statistics(joint, True)['Global equally enriched'], 2)

    def test_reports(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for m in stats.METHODS:
                (root / m).mkdir()
            manifest = dict(status='matrices_ready', samples={
                g: {'occurrences': dict.fromkeys(stats.METHODS, 3)} for g in pair.PAIR})
            (root / 'manifest.json').write_text(stats.json.dumps(manifest))
            with patch.object(stats, 'count_batches', return_value=[(np.array([3]), np.array([3]))]):
                stats.generate_tables(root)
            with (root / 'comparison.csv').open() as stream:
                rows = list(csv.reader(stream))
            self.assertEqual(len(rows), 8)
            self.assertEqual(rows[2], ['Common', '1', '1'])
            with np.load(root / 'canonical/prevalence_histograms.npz') as data:
                self.assertEqual(data['joint'].tolist(), [[0, 0], [0, 1]])

    def test_extract(self):
        # The sequence iterators themselves do not use the pysam module.
        with patch.dict(sys.modules, {'pysam': SimpleNamespace()}):
            from stream_canonical_kmers import iter_canonical_kmers, iter_closed_syncmers
        read = SimpleNamespace(is_unmapped=False, is_secondary=False, is_supplementary=False,
                               query_sequence='aaacgNcgttt',
                               get_reference_positions=lambda full_length: list(range(11)))
        bam = SimpleNamespace()
        counts = {m: Counter() for m in stats.METHODS}

        def emit(method, key):
            counts[method][key] += 1

        args = SimpleNamespace(k=3, s=3)
        reports = []
        with patch.object(pair, 'PROGRESS_INTERVAL', 2):
            bam.fetch = lambda until_eof: [read, SimpleNamespace(is_unmapped=True), read, read]
            accepted = pair.extract(bam, args, emit, iter_canonical_kmers, iter_closed_syncmers,
                                    lambda n: reports.append((n, sum(counts['canonical'].values()),
                                                              sum(counts['closed_syncmers'].values()))))
        self.assertEqual(accepted, 3)
        self.assertEqual(reports, [(2, 12, 12), (3, 18, 18)])
        self.assertEqual(counts['canonical'], Counter({0: 6, 1: 6, 6: 6}))
        self.assertEqual(counts['closed_syncmers'], counts['canonical'])

    @unittest.skipUnless(all(importlib.util.find_spec(m) for m in ('pysam', 'pyarrow', 'duckdb')),
                         'BAM and Parquet dependencies unavailable')
    def test_pipeline(self):
        import pysam
        import pyarrow.parquet as pq
        from stream_canonical_kmers import iter_canonical_kmers, iter_closed_syncmers

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            labels = root / 'labels.csv'
            labels.write_text('sample_name,Patient,Cancer_Status\nS0516.564,A,Healthy Control\nS0470.548,B,Colon\n')
            expected = {m: [Counter(), Counter()] for m in stats.METHODS}
            for i, (sample, _) in enumerate(pair.PAIR.values()):
                header = {'SQ': [{'SN': 'chr1', 'LN': 1000}]}
                with pysam.AlignmentFile(str(root / (sample + '.hg38.RG.bam')), 'wb', header=header) as bam:
                    for seq in ['AACGTNAAA', 'ACGTT', 'AAAAA' if i else 'CCCCC'] * 3:
                        read = pysam.AlignedSegment()
                        read.query_name = 'test'
                        read.query_sequence = seq
                        read.reference_id = 0
                        read.reference_start = 1
                        read.cigarstring = f'{len(seq)}M'
                        bam.write(read)
                        expected['canonical'][i].update(k for _, k, _ in iter_canonical_kmers(seq, 3))
                        expected['closed_syncmers'][i].update(k for _, k, _ in iter_closed_syncmers(seq, 3, 2))
            out = root / 'run'
            subprocess.run([sys.executable, SRC / 'analyze_pair.py', '--labels', labels,
                            '--bam-dir', root, '--output-dir', out, '--k', '3', '--s', '2',
                            '--batch-size', '4', '--partitions', '3'], check=True)
            for method, (h, c) in expected.items():
                rows = pq.read_table(out / method / 'counts.parquet').to_pylist()
                self.assertEqual(len(rows), len(h.keys() | c.keys()))
                self.assertEqual({r['encoded_kmer']: (r['healthy_count'], r['cancer_count'])
                                  for r in rows}, {k: (h[k], c[k]) for k in h.keys() | c.keys()})


if __name__ == '__main__':
    unittest.main()
