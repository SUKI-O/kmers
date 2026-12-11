#!/bin/bash
#SBATCH --job-name=cqf_filtered
#SBATCH --output=logs/cqf_filtered_%j.log
#SBATCH --error=logs/cqf_filtered_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem=64G

set -euo pipefail

# Submit from kmers/hliu227.
cd "$SLURM_SUBMIT_DIR"

# Initialize Conda
source /cm/shared/apps/anaconda3/2023.09/etc/profile.d/conda.sh
conda activate kmers

# Support both short and original filtered FASTQ filenames.
FASTQ="filtered_data/S0515.530.hg38.RG.fastq.gz"

if [[ ! -f "$FASTQ" ]]; then
    FASTQ="filtered_data/S0515.530.hg38.RG.filtered.k21.mapq30.fastq.gz"
fi

if [[ ! -f "$FASTQ" ]]; then
    echo "ERROR: filtered FASTQ not found in filtered_data/" >&2
    exit 1
fi

echo "Job ID: $SLURM_JOB_ID"
echo "Allocated CPUs: $SLURM_CPUS_PER_TASK"
echo "Using filtered FASTQ: $FASTQ"

python -u run_squeakr_filtered.py \
    --fastq "$FASTQ" \
    --outdir output_filtered \
    --log logs/cqf_filtered_metrics.csv \
    --k 21 \
    --threads "$SLURM_CPUS_PER_TASK" \
    --log-slots 28