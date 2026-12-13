#!/bin/bash
#SBATCH --job-name=kmer_test_naive 
#SBATCH --output=kmer_ctest_naive_%j.log
#SBATCH --error=kmer_test_naive_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=8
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
bash test_naive.sh
# python ../src/process_bams_to_kmer.py 
# python get_bam_stats.py '../bams/' '../data/'
# python kmer_analysis_CRS.py

# Example:
# (from your terminal)
# sbatch job_req.sh 