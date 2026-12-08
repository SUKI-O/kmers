# kmers

Computational Genomics: Sequences Fall2026 Final Project for Group 6b. 
We extract and count canonical DNA k-mers from aligned sequencing reads in a given BAM files. The project was inspired by the study published by [reference]. The repository also contains code for building sparse sample-by-k-mer matrices and notebooks for analyzing k-mer prevalence and abundance across cancer and healthy-control samples.

A canonical k-mer is the lexicographically smaller of a sequence and its reverse complement. This gives both orientations the same representation.

## Setup

From the repository root, create and activate a Conda environment:

```sh
conda create -n kmers -c conda-forge -c bioconda python=3.11 pysam numpy pandas joblib pyarrow duckdb scipy tqdm
conda activate kmers
```

## Count k-mers in a BAM

Use the bundled BAM to try the counting workflow:

```sh
mkdir -p scratch/counts
python src/generate_kmer_count_v0.py \
  -bam data/test_1M.bam \
  -output scratch/counts/test_1M.parquet \
  -k 21 --jobs 2 --save-as parquet
```

The output contains `kmer` and `count` columns. Use `--save-as csv` for a text table. The counting CLI also accepts `--min-mapq` and `--skip-duplicates` for read filtering.

## Stream k-mers in batches


## Analysis

## Repository layout

- `src/` contains the BAM counting, streaming, aggregation, and BAM statistics scripts.
- `scripts/` contains helper functions and cluster job helpers.
- `data/` contains the example BAM and reference exclusion tracks.
- `notebooks/` contains exploratory k-mer, cohort, and distribution analyses.
- `results/CSR_batched/` contains a matrix manifest and saved analysis summaries, tables, and figures.

`src/aggregate_kmer_batched.py` builds sparse CSR matrices from per-sample Parquet counts. Its current entry point uses cohort-specific paths and a labels CSV that is absent from the checkout. Adapt those inputs before running it on another cohort.

References:  
An alignment-free strategy for circulating tumor
DNA detection and tumor fraction estimation
from whole-genome sequencing data