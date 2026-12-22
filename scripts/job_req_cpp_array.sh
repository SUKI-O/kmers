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

exec "$SLURM_SUBMIT_DIR/cpp/kmer_pipeline" \
  --bam "$bam" \
  --output-dir "$results/${SLURM_ARRAY_TASK_ID}_${sample}" \
  --bam-threads 4 --threads 28 --count-threads 4 \
  --no-require-contiguous-mapping --no-keep-bins \
  --partition canonical-hash \
  --threads 1 \
  --bam-threads 4 \
  --count-threads 4 \
  --no-keep-bins


# Example usage:
################
# manifest="bam_paths.txt"
# results="results/"
# n=$(awk 'END {print NR}' "$manifest")
# if (( n > 0 )); then
#   sbatch --array="0-$((n - 1))%4" scripts/job_cpp_array.sh "$manifest" "$results"
# fi

# sbatch --array=0-99 scripts/job_cpp_array.sh bams.txt results/

# reverse_manifest=$(mktemp "$PWD/logs/bams.reverse.XXXXXX")
# if tac -- "$manifest" > "$reverse_manifest"; then
#   n=$(awk 'END { print NR }' "$reverse_manifest")
#   if (( n > 0 )); then
#     sbatch --array="0-$((n - 1))%4" \
#       scripts/job_cpp_array.sh "$reverse_manifest" "${results%/}_reverse"
#   fi
# fi