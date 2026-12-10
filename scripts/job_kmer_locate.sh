#!/bin/bash
#SBATCH --job-name=kmer_locate 
#SBATCH --output=kmer_locate_%j.log
#SBATCH --error=kmer_locate_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=16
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
python ../notebook/locate_kmer.py 
# python get_bam_stats.py '../bams/' '../data/'
# python kmer_analysis_CRS.py

# Example:
# (from your terminal)
# sbatch job_req.sh 