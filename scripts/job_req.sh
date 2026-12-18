#!/bin/bash
#SBATCH --job-name=kmer_WGS 
#SBATCH --output=kmer_WGS_%j.log
#SBATCH --error=kmer_WGS_%j.err
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G

# Optional: load modules if your cluster uses them
# module load python

# Activate your conda environment
source ~/.bashrc

# Load necessary modules if needed
# module load python/3.x
# module load samtools

source ~/miniconda3/etc/profile.d/conda.sh
# Activate the environment (change the name of env if necessary)
conda activate kmer
# Execute the Python script (add argument as necessary)
python ../src/main.py \
  --bam ./groups/ludwigcenterprojects1/HiDepthWGS/INDIA_2077_PLS1/demultiplexed_results/INDIA_2077_PLS1.C1.markDupRem.bam \
  --output-dir ../results/WGS_INDIA_2077_PLS1 \
  --bin-workers 32 \
  --cqf-workers 32 \
  --scratch-dir "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}" \
  --no-keep-bins