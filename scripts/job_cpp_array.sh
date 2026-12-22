#!/bin/bash
#SBATCH --job-name=kmer_cpp_array
#SBATCH --output=logs/kmer_cpp_%A_%a.log
#SBATCH --error=logs/kmer_cpp_%A_%a.err
#SBATCH --cpus-per-task=32
#SBATCH --mem=512G
#SBATCH --time=96:00:00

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

pipeline="$SLURM_SUBMIT_DIR/cpp/kmer_pipeline"
if [[ ! -x "$pipeline" ]]; then
  echo "Missing executable: $pipeline. Build with 'make -C cpp' in the submission checkout." >&2
  exit 1
fi
if ! pipeline_help=$("$pipeline" --help); then
  echo "Could not run $pipeline --help. Check the build and its HTSlib dependencies." >&2
  exit 1
fi
if [[ "$pipeline_help" != *"--partition "* ]]; then
  echo "$pipeline does not support --partition. Update the submission checkout and rebuild with 'make -B -C cpp'." >&2
  exit 1
fi

exec "$pipeline" \
  --bam "$bam" \
  --output-dir "$output_dir" \
  --partition canonical-hash \
  --threads 1 \
  --bam-threads 4 \
  --count-threads 4 \
  --no-require-contiguous-mapping \
  --no-keep-bins
