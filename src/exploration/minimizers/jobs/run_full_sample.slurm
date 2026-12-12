#!/bin/bash

#SBATCH --job-name=minimizer_v3
#SBATCH --account=kvlab-hpc
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=logs/minimizer_full_%j.log
#SBATCH --error=logs/minimizer_full_%j.err

set -e

cd /groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/dmalik4/minimizers_v3

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate kmer_dmalik4

RUN_ID="v3_${SLURM_JOB_ID}"
SAMPLE_ID="S0516.504"

WORKERS=$((SLURM_CPUS_PER_TASK - 5))

echo "========================================"
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Sample: $SAMPLE_ID"
echo "Run ID: $RUN_ID"
echo "Allocated CPUs: $SLURM_CPUS_PER_TASK"
echo "Counting workers: $WORKERS"
echo "Start time: $(date)"
echo "========================================"

python -u main.py \
    --samples-csv ../../data/20261026.labels.subset.csv \
    --bam-dir ../../bams \
    --sample-id "$SAMPLE_ID" \
    --run-id "$RUN_ID" \
    --output-dir results \
    --k 21 \
    --m 9 \
    --num-bins 64 \
    --workers "$WORKERS" \
    --batch-size 50000 \
    --minimizer \
    --save-binary-bins \
    --no-save-string-bins \
    --no-save-dictionary

echo "========================================"
echo "End time: $(date)"
echo "Job completed successfully"
echo "========================================"