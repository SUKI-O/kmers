#!/bin/bash
#SBATCH --job-name=kmer_locate_cpp
#SBATCH --output=kmer_locate_cpp_%j.log
#SBATCH --error=kmer_locate_cpp_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G

set -eo pipefail

if (( $# < 2 )); then
    echo "Usage: sbatch scripts/job_kmer_locate_cpp.sh RUN_DIR TARGETS.txt [OUTPUT.tsv] [locator options]" >&2
    exit 2
fi

run_dir=$1
# if target is not provided, find the top candidates from the run_dir
i
targets=$2
shift 2

if (( $# )) && [[ "$1" != -* ]]; then
    output=$1
    shift
else
    output="${run_dir%/}/locus_counts.tsv"
    for arg in "$@"; do
        if [[ "$arg" == --per-read ]]; then
            output="${run_dir%/}/positions.tsv"
            break
        fi
    done
fi

repo_root=${KMER_REPO_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}
locator="$repo_root/scripts/analysis/locate_cpp_kmers.py"
if [[ ! -f "$locator" ]]; then
    echo "Locator not found: $locator. Submit from the kmers root or set KMER_REPO_ROOT." >&2
    exit 1
fi
if [[ ! -f "$run_dir/metrics.json" || ! -d "$run_dir/counts" ]]; then
    echo "Expected metrics.json and counts/ in the C++ run directory: $run_dir" >&2
    exit 1
fi
if [[ ! -f "$targets" || ! -r "$targets" ]]; then
    echo "Targets must be a readable text file with one DNA k-mer per line: $targets" >&2
    exit 1
fi

source ~/miniconda3/etc/profile.d/conda.sh
conda activate kmer
set -u

exec python "$locator" \
    --run-dir "$run_dir" \
    --targets "$targets" \
    --output "$output" \
    "$@"
