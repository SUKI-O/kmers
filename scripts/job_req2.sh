#!/bin/bash
#SBATCH --job-name=kmer_WGS 
#SBATCH --output=kmer_WGS_%j.log
#SBATCH --error=kmer_WGS_%j.err
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=512G

# Optional: load modules if your cluster uses them
# module load python

# Activate your conda environment
source ~/.bashrc
source ~/miniconda3/etc/profile.d/conda.sh
# Activate the environment (change the name of env if necessary)
conda activate kmer
# Execute the Python script (add argument as necessary)
python ../src/main.py \
  --bam /groups/ludwigcenterprojects1/HiDepthWGS/BAM/INDIA_2079_PLS1/demultiplexed_results/INDIA_2079_PLS1.H1.markDupRem.bam \
  --output-dir ../results/WGS_INDIA_2079_PLS1 \
  --bin-workers 64 \
  --cqf-workers 64 \
  --scratch-dir "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}" \
  --no-keep-bins