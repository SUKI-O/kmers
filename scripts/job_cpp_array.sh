#!/bin/bash
#SBATCH --job-name=kmer_cpp_array
#SBATCH --output=logs/kmer_cpp_%A_%a.log
#SBATCH --error=logs/kmer_cpp_%A_%a.err
#SBATCH --cpus-per-task=32
#SBATCH --mem=512G
#SBATCH --time=72:00:00

set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate kmer
set -u

manifest=$1
results=$2
bam=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$manifest")
[[ -n "$bam" && -f "$bam" ]] || { echo "Missing BAM: $bam" >&2; exit 1; }
sample=$(basename "$bam" .bam)
output_dir="$results/${SLURM_ARRAY_TASK_ID}_${sample}"

if [[ -e "$output_dir" || -L "$output_dir" ]]; then
  exec python "$SLURM_SUBMIT_DIR/scripts/analysis/load_cpp_counts.py" \
    --counts-dir "$output_dir/counts" --check-complete "$bam"
fi

exec "$SLURM_SUBMIT_DIR/cpp/kmer_pipeline" \
  --bam "$bam" \
  --output-dir "$output_dir" \
  --bam-threads 4 --threads 28 --count-threads 4 \
  --no-require-contiguous-mapping --no-keep-bins \
  --partition canonical-hash \
  --threads 1 \
  --bam-threads 4 \
  --count-threads 4 \
  --no-keep-bins
