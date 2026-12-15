"""Join two independently generated indexes and produce the paired reports."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path

from analyze_sample import METHODS, PAIR, add_storage_options, workspace
from pair_statistics import generate_tables

JOIN_TEMPLATE = """
    SELECT encoded_kmer, coalesce(h.count, 0) AS healthy_count,
           coalesce(c.count, 0) AS cancer_count
    FROM {healthy} AS h FULL OUTER JOIN {cancer} AS c USING (encoded_kmer)
"""


JOIN = JOIN_TEMPLATE.format(healthy='healthy', cancer='cancer')


def read_manifest(root, cancer_dir=None):
    inputs = {}
    for group, (sample, _) in PAIR.items():
        folder = cancer_dir if group == 'cancer' and cancer_dir else root / group
        item = json.loads((folder / 'manifest.json').read_text())
        if (item['status'] != 'complete' or item['group'] != group
                or item['sample']['sample_id'] != sample):
            raise ValueError(f'Invalid or incomplete {group} index')
        inputs[group] = item
    h, c = inputs['healthy'], inputs['cancer']
    if h['settings'] != c['settings']:
        raise ValueError('Extraction settings differ between samples')
    if h['patient'] == c['patient'] or h['sample']['bam'] == c['sample']['bam']:
        raise ValueError('Expected distinct patients and BAMs')
    return dict(h['settings'], status='matrices_ready',
                samples={g: item['sample'] for g, item in inputs.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    add_storage_options(parser)
    parser.add_argument('--min-count', type=int, default=1, help='Inclusive presence threshold')
    parser.add_argument('--cancer-dir', type=Path, help='Override the cancer input directory')
    parser.add_argument('--serial', action='store_true', help='Process one method at a time')
    args = parser.parse_args()
    if args.threads < 1 or args.min_count < 1:
        parser.error('Threads and minimum count must be positive')
    workers = 1 if args.serial or args.threads == 1 else 2
    manifest = read_manifest(args.root, args.cancer_dir)
    with workspace(args, 'merged') as (out, _, con):
        def merge_method(method):
            print(f'Merging {method}', flush=True)
            # Cursors share one DuckDB scheduler and memory budget. Use distinct view names.
            with closing(con.cursor()) as db:
                views = {}
                for group in PAIR:
                    folder = args.root / group
                    if group == 'cancer' and args.cancer_dir:
                        folder = args.cancer_dir
                    source = folder / f'{method}_counts.parquet'
                    view = f'{method}_{group}'
                    db.read_parquet(str(source)).create_view(view)
                    views[group] = view
                folder = out / method
                folder.mkdir()
                db.sql(JOIN_TEMPLATE.format(**views)).write_parquet(str(folder / 'counts.parquet'), compression='zstd')
            print(f'Finished {method}', flush=True)

        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(merge_method, METHODS))
        (out / 'manifest.json').write_text(json.dumps(manifest, indent=2))
        generate_tables(out, min_count=args.min_count, workers=workers)


if __name__ == '__main__':
    main()
