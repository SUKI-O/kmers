#!/bin/bash
#SBATCH --job-name=kmer_WGS 
#SBATCH --output=kmer_WGS_%j.log
#SBATCH --error=kmer_WGS_%j.err
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=512G

source ~/miniconda3/etc/profile.d/conda.sh
conda activate kmer

CODE_DIR=/groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/kmers-5bfe7bd4
RESULTS_DIR=/groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/kmers-5bfe7bd4/results/

python "$CODE_DIR/src/main.py" \
  --bam /groups/ludwigcenterprojects1/HiDepthWGS/BAM/INDIA_2079_PLS1/demultiplexed_results/INDIA_2079_PLS1.H1.markDupRem.bam \
  --output-dir "$RESULTS_DIR/INDIA_2079_PLS1" \
  --bam-threads 8 \
  --bin-workers 16 \
  --bin-worker-max-tasks 50 \
  --cqf-workers 16 \
  --read-batch-size 10000 \
  --no-require-contiguous-mapping \
  --no-keep-bins