#!/bin/bash
#SBATCH --job-name=kmer_candidates
#SBATCH --output=kmer_candidates_%j.log
#SBATCH --error=kmer_candidates_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G

# Conda and some cluster /etc/bashrc files read optional unset variables, so
# nounset (`set -u`) is intentionally not enabled here.
set -eo pipefail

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
# Execute the Python script (add argument as necessary
python  "./analysis/build_candidate_table.py" \
    --csr-root "../results/CSR_batched" \
    --labels "../data/20261026.labels.csv" \
    --bam-stats "../data/bam_stats.csv" \
    --output "../results/CSR_batched/analysis_distribution_patterns/candidate_kmers.parquet" 
