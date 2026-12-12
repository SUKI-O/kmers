#!/bin/bash

#SBATCH --job-name=minimizer_v3_all
#SBATCH --account=kvlab-hpc
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-99%30
#SBATCH --exclude=cpu325
#SBATCH --output=logs/minimizer_v3_%A_%a.log
#SBATCH --error=logs/minimizer_v3_%A_%a.err

set -euo pipefail

cd /groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/dmalik4/minimizers_v3

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate kmer_dmalik4

SAMPLES_CSV="../../data/20261026.labels.subset.csv"
BAM_DIR="../../bams"

# Select the sample corresponding to the array task
SAMPLE_ID=$(python - "$SAMPLES_CSV" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv
import sys

csv_path = sys.argv[1]
task_id = int(sys.argv[2])

with open(csv_path, newline="") as f:
    rows = list(csv.DictReader(f))

sample_ids = [
    row["sdfsd"].strip().replace("_comb.", ".")
    for row in rows
]

if len(sample_ids) != 100:
    raise ValueError(f"Expected 100 samples, found {len(sample_ids)}")

if len(set(sample_ids)) != 100 or not all(sample_ids):
    raise ValueError("Duplicate or empty sample IDs found")

print(sample_ids[task_id])
PY
)

# Unique run ID for every array task
RUN_ID="v3_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"

# Reserve CPUs for BAM decompression and main process
WORKERS=$((SLURM_CPUS_PER_TASK - 5))

echo "========================================"
echo "Job ID: $SLURM_JOB_ID"
echo "Array job ID: $SLURM_ARRAY_JOB_ID"
echo "Array task ID: $SLURM_ARRAY_TASK_ID"
echo "Node: $(hostname)"
echo "Sample: $SAMPLE_ID"
echo "Run ID: $RUN_ID"
echo "Allocated CPUs: $SLURM_CPUS_PER_TASK"
echo "Counting workers: $WORKERS"
echo "Start time: $(date)"
echo "========================================"

python -u main.py \
    --samples-csv "$SAMPLES_CSV" \
    --bam-dir "$BAM_DIR" \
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