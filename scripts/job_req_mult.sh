#!/bin/bash
#SBATCH --job-name=kmer_WGS
#SBATCH --output=logs/kmer_%A_%a.log
#SBATCH --error=logs/kmer_%A_%a.err
#SBATCH --array=0-9%2
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G

source ~/miniconda3/etc/profile.d/conda.sh
conda activate kmer

BAM=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" /groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/kmers-5bfe7bd4/scripts/stLFR.bam_paths.txt)
SAMPLE=$(basename "$BAM" .bam)

python ../src/main.py \
  --bam "$BAM" \
  --output-dir "../results/$SAMPLE" \
  --bam-threads 8 \
  --bin-workers 16 \
  --bin-worker-max-tasks 50 \
  --cqf-workers 16 \
  --read-batch-size 10000 \
  --no-require-contiguous-mapping \
  --no-keep-bins