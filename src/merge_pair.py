"""Join two independently generated indexes and produce the paired reports."""
import argparse
import json

from analyze_sample import METHODS, PAIR, add_storage_options, workspace
from pair_statistics import generate_tables

JOIN = """
    SELECT encoded_kmer, coalesce(h.count, 0) AS healthy_count,
           coalesce(c.count, 0) AS cancer_count
    FROM healthy AS h FULL OUTER JOIN cancer AS c USING (encoded_kmer)
"""


def read_manifest(root):
    inputs = {}
    for group, (sample, _) in PAIR.items():
        item = json.loads((root / group / 'manifest.json').read_text())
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
    parser.add_argument('--literal-notebook', action='store_true')
    args = parser.parse_args()
    manifest = read_manifest(args.root)
    with workspace(args, 'merged') as (out, _, con):
        for method in METHODS:
            print(f'Merging {method}', flush=True)
            for group in PAIR:
                source = args.root / group / f'{method}_counts.parquet'
                con.read_parquet(str(source)).create_view(group, replace=True)
            folder = out / method
            folder.mkdir()
            con.sql(JOIN).write_parquet(str(folder / 'counts.parquet'), compression='zstd')
        (out / 'manifest.json').write_text(json.dumps(manifest, indent=2))
        generate_tables(out, args.literal_notebook)


if __name__ == '__main__':
    main()
