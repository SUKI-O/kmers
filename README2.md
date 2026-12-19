# Computational Genomics: Sequences — Group 6b

Fall 2026 Final Project

For the high-throughput C++17/HTSlib implementation and its partitioned
WGS-scale count format, see [`cpp/README.md`](cpp/README.md). The Python
implementation remains the reference and validation pipeline.

## Overview

This project investigates using k-mer frequency in circulating tumor DNA sequence analysis through the extraction and counting of canonical DNA k-mers from aligned sequencing reads in BAM files.

We implement a combined pipeline using closed syncmer selection, minimizer-based partitioning, super-mer construction and Counting Quotient Filters (CQFs).

The repository also contains baseline k-mer counting implementations, sparse sample-by-k-mer matrix construction and exploratory analyses of k-mer prevalence and abundance across cancer and healthy-control samples.

## Combined Pipeline

The combined pipeline consists of the following stages:

1. **Preprocessing:** Read aligned sequencing data from BAM files in batches and filter unsuitable reads, 2-bit enode and canonicalize.
2. **Syncmer selection:** Extract canonical closed syncmers with their read positions and orientation information.
3. **Minimizer computation:** Compute canonical minimizers for the selected k-mers using 2-bit nucleotide encoding.
4. **Super-mer construction:** Merge consecutive overlapping k-mers sharing the same minimizer. Strict merging avoids introducing unselected k-mers.
5. **Partitioning:** Assign super-mers to bins using SplitMix64 hashing of their minimizers.
6. **CQF construction:** Construct an independent Counting Quotient Filter for each nonempty bin.
7. **K-mer recovery:** Recover canonical k-mer frequencies from the CQFs and aggregate them across bins.
8. **Serialization:** Save compressed CQF structures, the final k-mer frequency dictionary and performance metrics.

## Environment Setup

The combined pipeline was tested using Python 3.12.14 on macOS.

From the repository root, create a virtual environment and install the dependencies:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Alternatively, using uv:

```bash
uv venv --python 3.12
source .venv/bin/activate
uv pip install -r requirements.txt
```

A Conda environment can also be used on HPC systems.

## Running the Combined Pipeline

All commands below should be executed from the repository root.

### Single BAM input

```bash
python src/main.py \
    --bam data/test_1M.bam \
    --output-dir results/combined_reproduction_single
```

### CSV-based input

```bash
python src/main.py \
    --samples-csv data/labels_test.csv \
    --bam-dir data/ \
    --bam-suffix .bam \
    --output-dir results/combined_reproduction
```

The two commands use separate directories and can be run independently. For repeated runs, choose another unused output directory.

The input CSV should contain a sample identifier column. BAM filenames are constructed using sample identifiers and the specified BAM suffix.

For the cohort labels format used in this project, the sample identifier column is `sdfsd`.

### Configurable Parameters

| Parameter | Benchmark value | Description |
|---|---:|---|
| `--k` | 21 | K-mer length |
| `--s` | 11 | Syncmer substring length |
| `--m` | 9 | Minimizer length |
| `--q` | 20 | CQF quotient width |
| `--prefix-bits` | 6 | Number of partitioning bits, producing 64 possible bins |
| `--batch-size` | 100000 | Syncmer batch size used by the independent BAM validator |
| `--read-batch-size` | 25000 | Whole alignments per binning task |
| `--bam-threads` | 4 | HTSlib threads used for BAM decompression |
| `--bin-workers`, `--cqf-workers` | 1 each | Worker limits for the two successive stages |
| `--bin-worker-max-tasks` | 50 | Recycle binning workers after this many batches each; use 0 to disable |
| `--scratch-dir` | Run directory | Existing directory for temporary worker bin shards |
| `--min-mapq` | 0 | Minimum mapping quality |
| `--skip-duplicates` | Disabled | Optionally exclude duplicate reads |
| `--no-require-contiguous-mapping` | Disabled | Fast mode: skip reference-position materialization and allow k-mers across alignment gaps/indels |

Additional options are available through:

```bash
python src/main.py --help
```

For example, run four binning workers and four CQF workers in successive
stages. The example uses node-local scratch when the scheduler provides it:

```bash
python src/main.py \
    --bam data/test_1M.bam \
    --output-dir results/combined_parallel_test_1M \
    --bin-workers 4 --cqf-workers 4 \
    --scratch-dir "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}" \
    --no-keep-bins
```

Each binning worker owns its shard files and receives whole alignments. Binning
workers are periodically replaced so their retained Python heaps are returned
to the operating system. Pool recycling may create additional shard files.
CQF workers consume all shards for a logical bin, starting with the largest
bins. The parent merges counts as workers finish. Parallel modes can change
bin line order and pickle key order. Per-k-mer counts are equivalent.

Use `--no-keep-bins` to discard temporary shards after counting. With the
default `--keep-bins`, shards are consolidated into the usual
`bins/bin_*.bin` packed files for the analysis scripts. CQF snapshots are retained
in either mode. Reserve scratch space for the packed bins and use the scheduler
to measure aggregate job memory. `peak_rss_mib` measures the parent, and
the stage process peaks are per-process measurements.

Use a new output directory for each experiment to avoid overwriting existing results.

## Output Structure

The published benchmark is stored in the following directory. Reproduction runs create the same structure under their selected output directory:

```text
results/combined_final/test_1M/
├── bins/
│   ├── bin_000.bin
│   └── ...
├── cqf/
│   ├── cqf_000.pkl.gz
│   └── ...
├── kmer_counts.pkl
├── metrics.json
└── validation.txt  # saved separately by the validation command
```

- `bins/`: Intermediate binary-encoded super-mer sequences partitioned by minimizer.
- `cqf/`: Gzip-compressed serialized Counting Quotient Filters.
- `kmer_counts.pkl`: Dictionary mapping integer-encoded canonical k-mers to occurrence counts.
- `metrics.json`: Configuration, runtime, memory usage, storage requirements and counting statistics.

- `validation.txt`: Validation output saved using `tee` (not generated by `main.py`).

Only deserialize pickle files from trusted sources.

## Correctness Validation

The validation utility compares recovered CQF frequencies against the final dictionary and optionally against direct syncmer counting from the original BAM.

To validate the published benchmark:

```bash
python scripts/analysis/validate_pipeline.py \
    --run-dir results/combined_final/test_1M \
    --bam data/test_1M.bam
```

To validate the CSV-based reproduction run and save its validation output (Bash or Zsh):

```bash
set -o pipefail

python scripts/analysis/validate_pipeline.py \
    --run-dir results/combined_reproduction/test_1M \
    --bam data/test_1M.bam \
    | tee results/combined_reproduction/test_1M/validation.txt
```

For the single-BAM reproduction run, use `results/combined_reproduction_single/test_1M` instead.

To validate persisted CQFs without reading the original BAM:

```bash
python scripts/analysis/validate_pipeline.py \
    --run-dir results/combined_final/test_1M
```

## Analysis Utilities

The following commands inspect the published benchmark. Substitute your reproduction run directory to analyze newly generated outputs.

### Analyze minimizer distribution

```bash
python scripts/analysis/analyze_bins.py \
    --bin results/combined_final/test_1M/bins/bin_000.bin \
    --m 9 \
    --top 10
```

### Validate individual CQF construction

```bash
python scripts/analysis/test_cqf.py \
    --bin results/combined_final/test_1M/bins/bin_000.bin \
    --k 21 \
    --q 20
```

### Reload a persisted CQF

```bash
python scripts/analysis/load_cqf.py \
    --cqf results/combined_final/test_1M/cqf/cqf_000.pkl.gz
```

## Benchmark Results

The following results were obtained on the approximately one-million-read test BAM after repository reorganization.

| Metric | Result |
|---|---:|
| Reads processed | 999,838 |
| Selected syncmer occurrences | 7,448,656 |
| Generated super-mers | 6,869,030 |
| Super-mer reduction | 7.78% |
| CQFs constructed | 64 |
| Distinct canonical k-mers | 64,709 |
| Total runtime | 58.89 seconds |
| Peak resident memory | 95.44 MiB |
| Intermediate bin storage | 282.79 MiB |
| Compressed CQF storage | 6.59 MiB |
| Final k-mer dictionary | 579 KiB |
| CQF serialization | 0.965 seconds |
| Direct syncmer counting | 22.259 seconds |
| Persisted CQF recovery | 1.472 seconds |
| Exact frequency validation | PASS |
| Persisted CQF validation | PASS |

The combined pipeline produces exactly the same selected k-mer frequencies as direct counting while additionally constructing a reusable CQF index.

Full-sized BAM scalability, optimal CQF capacity and comparative peak memory usage require further evaluation.

## Repository Layout

```text
kmers/
├── data/
├── notebooks/
├── results/
├── scripts/
│   └── analysis/
├── src/
├── requirements.txt
├── README.md
└── README2.md
```

### Core Combined Pipeline

| File | Description |
|---|---|
| `src/main.py` | Pipeline entry point and configuration |
| `src/stream_canonical_kmers.py` | BAM preprocessing and syncmer selection |
| `src/minimizer.py` | Minimizer computation, super-mer construction and partitioning |
| `src/supermer_cqf.py` | Counting Quotient Filter implementation |
| `src/process_cqf.py` | Per-bin CQF construction, recovery and persistence |
| `scripts/analysis/validate_pipeline.py` | End-to-end frequency validation |

### Additional Project Components

- `src/` also contains baseline counting, aggregation and BAM statistics scripts.
- `scripts/` contains analysis utilities and cluster job helpers.
- `data/` contains example inputs and reference exclusion tracks.
- `notebooks/` contains exploratory k-mer, cohort and distribution analyses.
- `results/CSR_batched/` contains existing analysis summaries, tables, figures and a matrix manifest.

## Cohort-Level Analysis

`src/aggregate_kmer_batched.py` builds sparse CSR matrices from per-sample Parquet counts.

Its current entry point uses cohort-specific paths and a labels CSV that is absent from the checkout. Adapt these inputs before running it on another cohort.

The combined pipeline currently produces integer-encoded k-mer dictionaries. Conversion and integration with the cohort-level Parquet workflow require separate verification.

## References

- An alignment-free strategy for circulating tumor DNA detection and tumor fraction estimation from whole-genome sequencing data.

Additional algorithm references and external code acknowledgments should be included in the final project documentation.
