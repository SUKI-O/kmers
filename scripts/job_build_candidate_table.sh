#!/bin/bash
#SBATCH --job-name=kmer_candidates
#SBATCH --output=kmer_candidates_%j.log
#SBATCH --error=kmer_candidates_%j.err
#SBATCH --time=48:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
KMER_ROOT="$(cd -- "${SCRIPT_DIR}/.." && pwd)"
PROJECT_ROOT="$(cd -- "${KMER_ROOT}/.." && pwd)"

# Override with, for example: sbatch --export=ALL,CONDA_ENV=myenv job_build_candidate_table.sh
CONDA_ENV="${CONDA_ENV:-kmer}"
if command -v conda >/dev/null 2>&1; then
    source "$(conda info --base)/etc/profile.d/conda.sh"
elif [[ -f "${HOME}/miniconda3/etc/profile.d/conda.sh" ]]; then
    source "${HOME}/miniconda3/etc/profile.d/conda.sh"
else
    echo "Unable to locate conda. Set PYTHON_BIN to an environment containing numpy, pandas, pyarrow, scipy, and tqdm." >&2
fi

if declare -F conda >/dev/null 2>&1; then
    conda activate "${CONDA_ENV}"
fi

PYTHON_BIN="${PYTHON_BIN:-python}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/analysis/build_candidate_table.py" \
    --csr-root "${KMER_ROOT}/results/CSR_batched" \
    --labels "${PROJECT_ROOT}/data/20261026.labels.csv" \
    --bam-stats "${PROJECT_ROOT}/data/bam_stats.csv" \
    --output "${KMER_ROOT}/results/CSR_batched/analysis_distribution_patterns/candidate_kmers.parquet" \
    "$@"
