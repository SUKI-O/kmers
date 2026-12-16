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

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
KMER_ROOT="$(cd -- "${SCRIPT_DIR}/.." && pwd)"
PROJECT_ROOT="$(cd -- "${KMER_ROOT}/.." && pwd)"

# Activate your conda environment
source ~/.bashrc

source ~/miniconda3/etc/profile.d/conda.sh
# Activate the environment (change the name of env if necessary)
conda activate kmer

# PYTHON_BIN="${PYTHON_BIN:-python}"
# export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
# export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/analysis/build_candidate_table.py" \
    --csr-root "${KMER_ROOT}/results/CSR_batched" \
    --labels "${PROJECT_ROOT}/data/20261026.labels.csv" \
    --bam-stats "${PROJECT_ROOT}/data/bam_stats.csv" \
    --output "${KMER_ROOT}/results/CSR_batched/analysis_distribution_patterns/candidate_kmers.parquet" \
    "$@"
