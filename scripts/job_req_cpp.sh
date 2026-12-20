#!/bin/bash
#SBATCH --job-name=kmer_cpp
#SBATCH --output=logs/kmer_cpp_%j.log
#SBATCH --error=logs/kmer_cpp_%j.err
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=512G

set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: sbatch scripts/job_req_cpp.sh INPUT.bam OUTPUT_DIR" >&2
    exit 2
fi

BAM=$1
OUTPUT_DIR=$2
REPO_ROOT=${KMER_REPO_ROOT:-$SLURM_SUBMIT_DIR}

source ~/miniconda3/etc/profile.d/conda.sh
conda activate kmer

if [[ -e "$OUTPUT_DIR" || -L "$OUTPUT_DIR" ]]; then
    exec python "$REPO_ROOT/scripts/analysis/load_cpp_counts.py" \
        --counts-dir "$OUTPUT_DIR/counts" --check-complete "$BAM"
fi

make -C "$REPO_ROOT/cpp"

# Run the multithreaded executable inside the existing batch allocation.
exec "$REPO_ROOT/cpp/kmer_pipeline" \
    --bam "$BAM" \
    --output-dir "$OUTPUT_DIR" \
    --bam-threads 4 \
    --threads 28 \
    --count-threads 4 \
    --no-require-contiguous-mapping \
    --no-keep-bins
