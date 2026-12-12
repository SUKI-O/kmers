"""Regenerate README figures from recorded aggregate benchmark values."""
from pathlib import Path
import csv
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
FIGURES = HERE.parent / 'figures'
FIGURES.mkdir(exist_ok=True)
with (HERE / 'historical_metrics.csv').open(newline='') as f:
    values = {(r['experiment'], r['metric']): float(r['value']) for r in csv.DictReader(f)}


def plot(labels, counts, title, xlabel, filename, formatter):
    fig, ax = plt.subplots(figsize=(8, 3.2), layout='constrained')
    bars = ax.barh(labels, counts)
    ax.invert_yaxis()
    ax.set_title(title, loc='left', fontweight='bold', pad=12)
    ax.set_xlabel(xlabel)
    ax.set_xlim(0, max(counts) * 1.25)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: formatter(x)))
    ax.bar_label(bars, labels=[formatter(x) for x in counts], padding=6)
    ax.grid(axis='x', alpha=.2)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(FIGURES / filename, dpi=180, bbox_inches='tight')
    plt.close(fig)

plot(['Individual k-mers', 'Super-mers'],
     [values['naive_100k', 'kmer_occurrences'], values['naive_100k', 'supermer_records']],
     'Initial experiment: intermediate records', 'Number of records',
     'supermer_records.png', lambda x: f'{x/1e6:.2f}M')
plot(['V1', 'V2'], [values['v1', 'elapsed'], values['v2', 'elapsed']],
     'Runtime with the same reported count workload', 'Elapsed minutes',
     'v1_v2_runtime.png', lambda x: f'{x:.2f}')
plot(['Scanned', 'Accepted'], [values['cohort_v3', 'records_scanned'], values['cohort_v3', 'accepted_reads']],
     '100-sample cohort: BAM records', 'Number of reads',
     'cohort_reads.png', lambda x: f'{x/1e9:.2f}B')
