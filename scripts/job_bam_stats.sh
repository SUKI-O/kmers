#!/bin/bash
#SBATCH --job-name=kmer_bam_stats
#SBATCH --output=kmer_bam_stats_%j.log
#SBATCH --error=kmer_bam_stats_%j.err
#SBATCH --time=72:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G

# Optional: load modules if your cluster uses them
# module load python

# Activate your conda environment
source ~/.bashrc
source ~/miniconda3/etc/profile.d/conda.sh
# Activate the environment (change the name of env if necessary)
conda activate kmer
# Execute the Python script (add argument as necessary)
bam_list="/groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/kmers/scripts/stLFR.bam_paths.txt"
out_dir="/groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/kmers/data"
suffix="WGS_241"
num_workers=16

python src/get_bam_stats.py "$bam_list" "$out_dir" \
  --suffix "$suffix" --num-workers "$num_workers"
