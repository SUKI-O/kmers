import numpy as np 
import pandas as pd 
import os
import sys
import collections
import time
import generate_kmer_count_v0
from generate_kmer_count_v0 import count_kmers_from_bam, write_counts

JOBS = 64
# load the bam file list 
file_path = "../data/sample_bam_files.csv"
bam_file_list = pd.read_csv(file_path).iloc[:, 0].values


# log the result in the ../results/log_might.txt file
def log_record(output_path, exc_time, size, file_path="../data/logs/kmer_build_time_v1.txt"):
    with open(file_path, "a") as f:
        f.write(
            f"{output_path} : time={exc_time:.2f}, size={size:.2f}\n"
        )

start_time = time.time()
for file_name in bam_file_list[::-1]:
    out_file_root = file_name.replace(".bam", '')
    output_path = os.path.join("../data/counts_parquet_v1", out_file_root + ".parquet")
    if os.path.exists(output_path):
        continue
    file_path = os.path.join("../bams/", file_name)
    if not os.path.exists(file_path):
        print(f"{file_name} does not exist")
        continue
    print(f"processing {file_name}")
    counts = count_kmers_from_bam(bam_path=file_path, k=21, min_mapq=0, skip_duplicates=False, n_jobs=JOBS,
        batch_size=50_000, centromeres=None
    )
    write_counts(counts, output_path, save_as="parquet")
    end_time = time.time()
    minutes = (end_time - start_time)//60
    seconds = (end_time - start_time) % 60
    shallow_kb = sys.getsizeof(counts) / (1024 * 1024 * 1024)
    msg = f"process time for {out_file_root} : {minutes} min {seconds} sec, size: {shallow_kb:.2f} GB"
    log_record(output_path, (end_time - start_time), shallow_kb)
    print(msg)
    start_time = time.time()