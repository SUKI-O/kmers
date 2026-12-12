# Standalone minimizer-based exact k-mer counting

Computational Genomics: Sequences (Fall 2026) · Team 6b · Diya Malik

This directory contains the final standalone minimizer implementation (developed as `minimizers_v3` on Discovery). It is separate from the combined syncmer–minimizer–CQF pipeline in `src/`. The standalone counter retains all **eligible** canonical k-mer occurrences; minimizers are used to partition counts, not to subsample k-mers. The experiments below investigate runtime, intermediate storage, count correctness and scaling to multiple RealSeqS samples.

## 1. Implementation and optimization

| Stage | Approach | Finding |
| --- | --- | --- |
| Initial minimizer / super-mer counter | Generate k-mers, canonicalize, find minimizers, group adjacent overlapping k-mers into super-mers, write partitioned intermediate files, reconstruct and count k-mers | Fewer intermediate records, but considerable string processing, I/O and reconstruction overhead |
| Fast standalone counter (November) | Rolling binary encoding, parallel processing and direct in-memory partitioned counting | Full-BAM counting became practical; super-mers were not needed for the exact standalone counter |
| Modular counter (V1 → V2) | Configurable read filtering, rolling k-mer encoding, bounded batches, worker-local counters and merging; reuse the count computation for repeated eligible sequence segments within a batch | Reduced redundant work while preserving multiplicities and exact frequencies |
| Final standalone counter (V3) | Same exact-counting objective, binary bin output, per-sample processing and concurrent SLURM jobs | Completed the 100-sample subset |

The final method streams reads from BAM, applies the configured filters, breaks reads into eligible segments, and computes canonical k-mers by maintaining forward and reverse-complement 2-bit encodings. A rolling minimum over internal m-mers determines a stable partition for each canonical k-mer. The implementation counts eligible occurrences directly rather than writing super-mers and expanding them again. Repeated identical segments within a batch can be counted once and their k-mer counts weighted by segment multiplicity. This does not remove duplicate occurrences from the final counts. Worker-local counts are merged and stored in partitioned binary files. The final standalone method is exact relative to its filtering and canonicalization rules; a different filtering policy can produce a different count table.

The combined pipeline uses syncmer sampling and then minimizer partitioning, super-mer formation and CQF storage. Its counts cover the selected subset, rather than all eligible k-mers. Its minimizer ordering and storage scheme need not be identical to those of this standalone counter. See the root README for that pipeline.

## 2. Benchmark results

### 2.1 Initial super-mer experiment

Parameters: k = 21, m = 9, 64 bins. In the 100,000-read exploratory benchmark:

| Metric | Value |
| --- | ---: |
| Individual k-mer occurrences | 2,279,128 |
| Super-mer records | 1,500,863 |
| Reduction in number of records (recalculated) | 34.15% |
| Distinct k-mers | 45,579 |
| Largest bin (reported records) | 314,262 |
| Reported throughput | 283,534 k-mers/s |
| Reported index size | 1.532 MB |

![Initial intermediate record counts](figures/supermer_records.png)

The reduction is in record count, not necessarily bytes on disk or final k-mer table size. The percentage is computed directly from the two counts above; an earlier note recorded 32.52%, so the original benchmark log should be checked if that figure is used elsewhere. A full-BAM initial run (job `7448245`, sample reported as `S0516.504`) took approximately 7 h 31 min 29 s on one CPU according to the historical project notes. The corresponding raw log (`full_basic_7448245.log`) is not bundled here. This motivates removing intermediate materialization and repeated computation; it is not a controlled comparison with subsequent multicore runs.

### 2.2 Fast full-BAM counting (November)

A recorded full-sample run of the rolling, in-memory minimizer counter on `S0515.530.hg38.RG.bam` used k = 21, m = 9, 64 bins, 32 jobs, batch size 20,000, minimum MAPQ 0, duplicate retention and no reference-contiguity requirement.

| Metric | Value |
| --- | ---: |
| Reads counted | 251,447,984 |
| Total k-mer occurrences | 5,884,856,430 |
| Distinct canonical k-mers | 32,863,214 |
| Counting time | 756.87 s |
| Total runtime | 835.50 s (13.93 min) |
| Reported overall throughput | 7,043,487 k-mers/s |
| Main-process peak RAM (reported) | 2,835.73 MB |
| Peak process-tree RAM (reported) | 4,218.78 MB |
| Output size (reported) | 794.17 MB |

The November baseline, syncmer and CQF experiments in the team report used different processing or retention rules. In particular, minimizer partitioning alone cannot explain the difference between the report's baseline occurrence count and this counter's occurrence count. These measurements should not be interpreted as a controlled loss-of-information or algorithm-only speedup comparison.

### 2.3 Controlled optimization comparison (December)

The project notes report an identical-count comparison between the modular V1 and optimized V2 implementations. Both processed the same number of BAM records and eligible reads; counts were compared across all 64 bins.

| Metric | V1 | V2 |
| --- | ---: | ---: |
| BAM records scanned | 296,999,764 | 296,999,764 |
| Accepted reads | 130,036,320 | 130,036,320 |
| K-mer occurrences | 3,190,939,302 | 3,190,939,302 |
| End-to-end runtime (min) | 57.63 | 31.80 |
| Count comparison | Reference | Exact match (reported) |

![V1 and V2 runtime](figures/v1_v2_runtime.png)

Observed runtime reduction: **44.82%** (1.81× speedup). Unlike the initial-versus-fast comparison, this comparison reports the same count workload. Hardware allocation and original per-run metrics should be checked in the archived logs before claiming an algorithm-only speedup. The V1/V2 values and full initial-run time are historical project records; the original metrics and validation logs have not been included with this documentation package and should be archived if available.

A separate 100,000-record validation experiment on `S0516.504` with minimum MAPQ 30 produced 784,674 eligible occurrences and 5,495 distinct k-mers, matching the string-based reference. In the optimized run, 33,466 eligible segments were represented by 551 distinct segments summed across batches; 32,915 redundant segment computations were avoided. This is a reduction in segment computations, not a loss of k-mer occurrences.

### 2.4 Final standalone cohort run (V3)

SLURM array job `8356129` ran the balanced 100-sample subset (50 healthy controls, 50 cancer samples, according to the project subset definition). The job configuration used 16 CPUs and 11 worker processes per sample, 32 GB requested memory per sample, a batch size of 50,000, k = 21, m = 9, 64 bins, and binary-only output. Up to 30 sample tasks ran concurrently.

| Metric | Value |
| --- | ---: |
| Completed samples | 100/100 |
| Failed samples | 0 |
| Overall array elapsed time (reported) | 2 h 21 min 39 s |
| Mean per-sample runtime | 36.07 min |
| Maximum per-sample runtime | 78.85 min |
| Total BAM records scanned | 24,043,135,753 |
| Accepted reads | 9,647,934,087 |
| Eligible canonical k-mer occurrences | 228,409,040,569 |
| Sum of per-sample distinct k-mer counts | 1,047,445,040 |
| Binary bin files | 6,400 |
| Total output footprint (reported by `du`) | approximately 16 GiB |
| Reported avoided redundant segment computations | 97.16% |

![Cohort scanned and accepted read counts](figures/cohort_reads.png)

The array elapsed time is not the sum of individual sample runtimes: multiple samples were processed concurrently. The distinct count is a sum over samples, not the size of the union of their k-mer sets. These results establish computational scalability for this dataset subset, not cancer-classification performance. The reported avoided-computation fraction refers to repeated segment processing; multiplicities are retained. The original consolidated metrics file should be included at `results/consolidated_metrics_8356129.csv` (generated by the original run). Individual binary bins are generated outputs and need not be committed. Review the CSV for data-sharing restrictions before committing it.

## 3. Directory structure

```text
minimizers/
├── config.py          # Parameters and configuration
├── data_utils.py      # Sample manifests, BAM streaming and filtering
├── kmer_utils.py      # Encoding, minimizers, segment reuse and counting
├── main.py            # Command-line orchestration
├── output_utils.py    # Output serialization and metrics
├── jobs/              # Original Discovery SLURM scripts
├── results/
│   └── consolidated_metrics_8356129.csv
├── tutorial.ipynb     # Small synthetic-BAM demonstration
├── benchmarks/
│   ├── historical_metrics.csv
│   └── plot_benchmarks.py
└── figures/
```

## 4. Reproduce the final standalone implementation

From the repository root, activate a Python environment with the project's dependencies (see the root `requirements.txt`). The standalone counter uses Python, `pysam` and the project utilities. For the optional notebook and plotting, install `jupyter`, `pandas` and `matplotlib` in that environment.

```bash
cd src/exploration/minimizers
python main.py --help
```

The original cohort command is reproduced below with **absolute input paths** supplied by the user, avoiding ambiguity after moving the code from `dmalik4/minimizers_v3` to `src/exploration/minimizers`.

```bash
SAMPLES_CSV=/absolute/path/to/20261026.labels.subset.csv
BAM_DIR=/absolute/path/to/bams
SAMPLE_ID=S0516.504
RUN_ID=example_$(date +%Y%m%d_%H%M%S)

python main.py \
  --samples-csv "$SAMPLES_CSV" \
  --bam-dir "$BAM_DIR" \
  --sample-id "$SAMPLE_ID" \
  --run-id "$RUN_ID" \
  --output-dir results \
  --k 21 --m 9 --num-bins 64 \
  --workers 4 --batch-size 50000 \
  --minimizer --save-binary-bins \
  --no-save-string-bins --no-save-dictionary
```

The cohort job used 11 workers instead of 4. For the original RealSeqS manifest, sample identifiers came from `sdfsd` and `_comb.` was normalized to `.`; the BAM suffix was `.hg38.RG.bam`. Confirm the filtering defaults in the submitted `config.py` and `main.py --help`; keep them unchanged when reproducing the cohort measurements. Changing filtering changes the workload and the counts. RealSeqS data are not distributed here. Ask the project team for authorized access, or use `tutorial.ipynb`, which generates a small independent synthetic BAM and manifest. The notebook checks the actual CLI before launching and independently calculates reference canonical counts for the toy sequences.

### SLURM cohort reproduction

Original array script: `jobs/run_all_samples.slurm`. Original invocation on Discovery:

```bash
# First test four array tasks
sbatch --array=0-3%4 jobs/run_all_samples.slurm

# Then run the full configured array
sbatch jobs/run_all_samples.slurm
```

**Relocation note:** these are the original job scripts. Before submitting a job from the new repository location, inspect the scripts and change any fixed working directory or paths to the BAM directory and sample manifest. In the new tree, the repository root is three levels above this directory; the old `../../data` and `../../bams` paths may no longer resolve to the intended data. Use absolute paths to authorized inputs, and create the log directory if needed (`mkdir -p logs`). Verify the 100-task array, concurrency limit, worker count, memory allocation and account/partition settings. Do not overwrite earlier output; use unique run IDs. SLURM allocations and storage are environment-dependent.

### Inspect results

```bash
find results -name metrics.json
find results -name 'bin_*.bin' | wc -l
```

The final cohort CSV can be inspected using the notebook. Regenerate the figures in this README from the summary table:

```bash
python benchmarks/plot_benchmarks.py
```

The figure script uses the historical aggregate measurements in `benchmarks/historical_metrics.csv`; it does not fabricate individual sample measurements. To reproduce the original experiments rather than merely reproduce these plots, retain the matching earlier source revisions, raw metrics and logs where available. This directory contains the final standalone implementation, not necessarily every historical version. The historical runtimes and counts are not newly measured by the plotting script.

## 5. Limitations and lessons

- Super-mer construction decreases the number of intermediate records, but materializing and reconstructing those records may add overhead when the goal is an exact k-mer frequency table.
- Rolling binary encoding and segment reuse reduce repeated computation. Parallel counting and SLURM sample-level concurrency improve throughput but consume additional compute resources. No controlled CPU-normalized speedup is claimed for the November-to-December comparisons.
- Minimizer bins can be imbalanced in repetitive sequence data. Exact counting still retains every distinct eligible k-mer, so partitioning alone does not guarantee a smaller final table.
- RealSeqS count tables have not, by themselves, established predictive performance or cancer-specific signal retention. The final combined pipeline and downstream biological evaluation are separate experiments.

## 6. Credits and evidence

Diya Malik developed and evaluated the standalone minimizer counter and contributed minimizer partitioning/super-mer construction and integration/validation to the combined pipeline. The project used AI assistance for implementation discussion, debugging, optimization suggestions, documentation and benchmark visualization; this description should be supplemented with any additional actual AI use by the authors according to the course policy.

Benchmark evidence: historical project terminal outputs and benchmark notes (November–December 2026), including the recorded November full-BAM metrics, the original 100,000-record tests and the SLURM cohort summary. `benchmarks/historical_metrics.csv` records the provenance level of each figure value. The raw standalone implementation and original consolidated CSV must be copied from Discovery alongside these docs; the original historical logs are not supplied by this documentation package.
