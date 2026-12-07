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
file_path = "../../data/WGS_bam_file_path.txt"
with open(file_path, "r") as f:
    bam_file_list = [line.strip() for line in f if line.strip()]

# log the result in the ../results/log_might.txt file
def log_record(output_path, exc_time, size, file_path="../../data/logs/kmer_build_time_WGS.txt"):
    with open(file_path, "a") as f:
        f.write(
            f"{output_path} : time={exc_time:.2f}, size={size:.2f}\n"
        )

start_time = time.time()
for file_path in bam_file_list[:1]:
    out_file_root = file_path.split("/")[-1].replace(".bam", "")
    output_path = os.path.join("../../data/counts_parquet_WGS", out_file_root + ".parquet")
    if os.path.exists(output_path):
        continue
    if not os.path.exists(file_path):
        print(f"{file_path} does not exist")
        continue
    print(f"processing {file_path}")
    counts = count_kmers_from_bam(bam_path=file_path, k=21, min_mapq=0, skip_duplicates=False, n_jobs=JOBS,
        batch_size=50_000, centromeres=None
    )
    rows_written, batches_written = write_counts(
        counts, output_path, save_as="parquet"
    )
    end_time = time.time()
    minutes = (end_time - start_time)//60
    seconds = (end_time - start_time) % 60
    output_gb = os.path.getsize(output_path) / (1024 * 1024 * 1024)
    msg = (f"process time for {out_file_root} : {minutes} min {seconds} sec, "
           f"output: {output_gb:.2f} GB, rows: {rows_written:,}, "
           f"batches: {batches_written:,}")
    log_record(output_path, (end_time - start_time), output_gb)
    print(msg)
    start_time = time.time()
