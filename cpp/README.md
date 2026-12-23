# C++ k-mer pipeline

`kmer_pipeline` is an end-to-end HTSlib implementation of the closed-syncmer,
minimizer, packed-bin and canonical k-mer counting pipeline. It keeps reads in
a bounded queue, uses threads rather than Python worker processes, checks
reference continuity directly from CIGAR operations, and writes partitioned
counts rather than constructing one global dictionary.

## Build

HTSlib and a C++17 compiler are required. If HTSlib is available through
`pkg-config` or the active Conda environment, build with:

```bash
make -C cpp
```

An explicit cluster build can provide the prefix:

```bash
make -C cpp \
    CPPFLAGS="-I${CONDA_PREFIX}/include" \
    LDFLAGS="-L${CONDA_PREFIX}/lib -Wl,-rpath,${CONDA_PREFIX}/lib" \
    LDLIBS="-lhts"
```

## Run

```bash
cpp/kmer_pipeline \
    --bam data/test_1M.bam \
    --output-dir results/test_1M_cpp \
    --bam-threads 4 \
    --threads 12 \
    --count-threads 4 \
    --no-require-contiguous-mapping
```

The output directory must not already exist. With the default
`--no-keep-bins`, counting reads each logical bin's worker shards directly
and deletes the shards after validating the counts. Pass `--keep-bins` to
merge and retain the Python-compatible `SMB1` bins.

For runs that discard intermediates, pass `--compact-shards` to use a one-byte
length prefix for super-mers of up to 254 bases. Longer records use an escape
byte followed by the four-byte length. The option changes only the temporary
shards. It uses the same `KCT1` count format and requires `--no-keep-bins`.

Use `--partition canonical-hash` to write the selected canonical k-mers
directly to temporary shards. It selects the same syncmers as the default
`--partition minimizer`. The shard records are fixed-width, big-endian
two-bit keys, six bytes each at `k=21`. Each key's bin is the low
`--prefix-bits` bits of its SplitMix64 hash. This mode uses `--no-keep-bins`
and takes neither `--compact-shards` nor `--keep-bins`.

For a timing comparison, run both modes on the same BAM with fresh output
directories and identical thread and read-filter settings. Use
`--partition minimizer --compact-shards` as the super-mer baseline and
`--partition canonical-hash` for direct keys.

Use `metrics.json` to compare `binning_seconds`, `merge_seconds`,
`counting_seconds`, and `peak_packed_bin_bytes` across runs. The peak-byte
metric counts logical bytes in the temporary shards and any merged bins,
excluding filesystem allocation overhead and the final count files.

The three thread settings apply to successive/overlapping stages as follows:

- `--bam-threads`: HTSlib BGZF decompression threads.
- `--threads`: syncmer/minimizer consumer threads; these overlap BAM reading.
- `--count-threads`: per-bin counting threads; this stage begins after binning.

For a 16-CPU allocation, `--bam-threads 4 --threads 12` uses the allocation
during binning. `--count-threads 4` is deliberately conservative because each
counter owns an in-memory hash table for one bin.

## Output formats

`bins/bin_NNN.bin`, when retained, uses the Python-compatible `SMB1` format:

1. four bytes: `SMB1`;
2. four-byte big-endian base count;
3. `ceil(2 * base_count / 8)` bytes of two-bit DNA;
4. repeated length and DNA records until EOF.

`counts/bin_NNN.kct` uses the partitioned `KCT1` format:

1. four bytes: `KCT1`;
2. four-byte big-endian k;
3. eight-byte big-endian record count;
4. repeated `(uint64 kmer, uint64 count)` big-endian records sorted by k-mer.

The `KCT1` format is shared by both partition modes. The bin for a given key
can differ, so join counts by key when comparing across modes.

Summarize counts without loading them all into memory:

```bash
python scripts/analysis/load_cpp_counts.py \
    --counts-dir results/test_1M_cpp/counts
```

Query one DNA sequence using the partition mode recorded in the run's
`metrics.json`:

```bash
python scripts/analysis/load_cpp_counts.py \
    --counts-dir results/test_1M_cpp/counts \
    --kmer ACGTACGTACGTACGTACGTA
```

Find the most abundant k-mers with a chunked NumPy scan of the count files:

```bash
python scripts/analysis/load_cpp_counts.py \
    --counts-dir results/test_1M_cpp/counts --top 20
```

The scan reads every partition and keeps only one block of records and the
winning k-mers in memory. Its output is tab-separated DNA sequences and counts.

For a small validation dataset, compare every result with a Python pickle:

```bash
python scripts/analysis/load_cpp_counts.py \
    --counts-dir results/test_1M_cpp/counts \
    --compare-pickle results/python_test/kmer_counts.pkl
```

`--compare-pickle` intentionally materializes all counts and should not be used
for a full WGS result.

## Locate selected k-mers

Build the current executable with `make -C cpp`. Then provide an existing
count run and a text file with one DNA k-mer per line:

```bash
python scripts/analysis/locate_cpp_kmers.py \
    --run-dir "$run_dir" \
    --targets targets.txt \
    --output "$run_dir/locus_counts.tsv"
```

This reads the original BAM once. It reuses the count run's syncmer selection and
alignment filters, looks up the expected counts in the existing `KCT1` files,
and publishes the TSV only after each target's count matches. Reverse-complement
queries are merged under their canonical sequence. Use `--bam` if the original
BAM moved. For older runs that did not record MAPQ and duplicate filters, the
locator defaults to MAPQ 0 and includes marked duplicates. Use `--min-mapq`
and `--skip-duplicates` if the original run used other settings.

The default TSV writes `kmer`, `contig`, `ref_start`, and `count`. Each row sums the
selected occurrences at that coordinate across reads and alignment strands.
`ref_start` is the zero-based reference coordinate of the first query base.
Occurrences whose first base has no reference coordinate are grouped under
`.` for their contig, so they still contribute to the validation against
the original k-mer counts. The coordinate is an anchor when the window crosses
a CIGAR discontinuity. Workers combine repeated hits before spilling groups
to the output filesystem, and the locator merges them before publishing the TSV.
`--by-locus` remains an alias for the default.

Pass `--per-read` for one row per occurrence. In that mode, `read_offset` is
zero-based in the sequence as stored in the BAM, including for reverse
alignments. `alignment_strand` describes the read's alignment, and `bam_flag`
includes mate information. Row order may vary when multiple workers are used.
A full BAM scan can take time even for a short target list.

For a Slurm scan, build from the repository root with `make -C cpp` and submit
from that checkout:

```bash
sbatch scripts/job_kmer_locate_cpp.sh "$run_dir" targets.txt
```

The job defaults to `$run_dir/locus_counts.tsv`. Pass an output path as the
third argument to choose a different file. Locator options can follow the
target file or the explicit output path.

Set `--threads` for location scan workers and `--bam-threads` for BAM
decompression workers. In per-read mode, each scanner batches rows before
writing to the shared TSV. Compare thread settings on the same subset before
increasing the Slurm allocation, since writing a large TSV can limit throughput.

## Slurm

Submit the included job script from the repository root so
`SLURM_SUBMIT_DIR` identifies the correct checkout or Git worktree:

```bash
sbatch scripts/job_req_cpp.sh \
    /absolute/path/sample.bam \
    /disk-backed/results/sample_cpp
```

If submitting from another directory, export the checkout explicitly:

```bash
sbatch --export=ALL,KMER_REPO_ROOT=/absolute/path/kmers \
    /absolute/path/kmers/scripts/job_req_cpp.sh \
    /absolute/path/sample.bam \
    /disk-backed/results/sample_cpp
```

Each simultaneous BAM must use a different output directory. The output path
should be on disk-backed storage, not the cluster's `tmpfs` `/tmp`.

For the canonical-hash array in `scripts/job_cpp_array.sh`, build once from
the checkout where you submit the job. The array uses the executable at
`$SLURM_SUBMIT_DIR/cpp/kmer_pipeline`. If its `--help` lacks `--partition`,
update that checkout and force a rebuild with `make -B -C cpp` before resubmitting.

When resubmitting via `scripts/job_req_cpp.sh` or `scripts/job_cpp_array.sh`,
an existing output directory is skipped if its `metrics.json` records a
successful run for the same BAM and the count file sizes and record totals
match the metadata. An incomplete or mismatched output directory stops that
task with an error. Use the same manifest order when resubmitting an array
because the task index is part of the output directory name. To use different
counting settings for the same BAM, choose a new output directory.
