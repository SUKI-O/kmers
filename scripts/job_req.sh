#!/bin/bash
#SBATCH --job-name=kmer_comb_parallel 
#SBATCH --output=kmer_comb_parallel_%j.log
#SBATCH --error=kmer_comb_parallel_%j.err
#SBATCH --time=48:00:00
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
  --bam ../../bams/S0515.530.hg38.RG.bam \
  --output-dir ../results/comb_ \
  --bin-workers 32 \
  --cqf-workers 32 \
  --scratch-dir "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}" \
  --no-keep-bins
# python ../src/process_bams_to_kmer.py 
# python get_bam_stats.py '../bams/' '../data/'
# python kmer_analysis_CRS.py

# Example:
# (from your terminal)
# sbatch job_req.sh 