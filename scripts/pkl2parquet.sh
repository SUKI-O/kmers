#!/bin/bash
#SBATCH --job-name=pickle2parquet
#SBATCH --output=pickle2parquet_%j.log
#SBATCH --error=pickle2parquet_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

# Optional: load modules if your cluster uses them
# module load python

# Activate your conda environment
source ~/.bashrc

# Load necessary modules 
# module load python/3.x
# module load samtools

# Define file paths
# BAM_FILE="/path/to/bams/S0426.503.hg38.RG.bam"
# OUTPUT_FILE="/path/to/data/counts/S0426.503.hg38.RG.counts"

source ~/miniconda3/etc/profile.d/conda.sh
# Activate the environment
conda activate kmer
# Execute the Python script
python pkl2parquet.py \
    --labels ../data/20261026.labels.csv \
    --input-dir ../data/counts_dict \
    --output-dir ../data/counts_parquet \
    --batch-size 100000 \
    --summary pkl2parquet_results.csv