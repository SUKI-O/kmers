#!/usr/bin/env python3
"""Exact k-mer x sample CSR, built from partitioned Parquet input.
Requires duckdb, pyarrow, numpy, scipy, tqdm. Python >= 3.10.
Input: one Parquet file per sample, with string kmer and nonnegative integer count.
"""
import argparse
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import numpy as np
import duckdb
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.sparse import csr_matrix, save_npz
from tqdm.auto import tqdm
import pandas as pd 


def quote(value):
    return "'" + str(value).replace("'", "''") + "'"


def build_kmer_csr(files, output_dir, n_jobs=8, memory_limit='40GB',
                   n_partitions=128, file_batch_size=16, batch_size=250_000,
                   min_count=1, temp_dir='./scratch', compressed=False,
                   sharded=True):
    """Return output directory. Rows are bucket-ordered, then lexicographic.
    With sharded=True each bucket has its own CSR and local row index.
    Otherwise write one global CSR with a globally aligned row index.
    """
    files = [str(Path(str(f)).resolve()) for f in files]
    if not files or len(set(files)) != len(files):
        raise ValueError('Provide nonempty, distinct sample files')
    for f in files:
        if not Path(f).is_file():
            raise FileNotFoundError(f)
    ids = [Path(f).stem for f in files]
    if len(set(ids)) != len(ids):
        raise ValueError('Sample filename stems must be unique')
    if min(n_jobs, n_partitions, file_batch_size, batch_size, min_count) < 1:
        raise ValueError('Numeric settings must be positive')
    out = Path(output_dir).resolve()
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(f'Use an empty output directory: {out}')
    out.mkdir(parents=True, exist_ok=True)
    scratch = Path(temp_dir).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    samples = pa.table({'filename': files, 'sample_id': ids,
                        'col_idx': pa.array(np.arange(len(files), dtype=np.int32))})
    pq.write_table(samples, out / 'sample_index.parquet')
    schema = pa.schema([('row_idx', pa.int64()), ('kmer', pa.string())])

    class CSRWriter:
        """Append sorted records across batches; write arrays to scratch."""
        def __init__(self, destination, work):
            self.dest = destination
            destination.mkdir(parents=True, exist_ok=True)
            self.work = work
            work.mkdir(parents=True, exist_ok=True)
            self.rows = self.nnz = 0
            self.previous = None
            self.stack = ExitStack()
            self.data = self.stack.enter_context(open(work / 'data.bin', 'wb'))
            self.cols = self.stack.enter_context(open(work / 'indices.bin', 'wb'))
            self.ptr = self.stack.enter_context(open(work / 'indptr.bin', 'wb'))
            self.index = self.stack.enter_context(pq.ParquetWriter(
                destination / 'kmer_index.parquet', schema, compression='zstd'))

        def append(self, path):
            for batch in pq.ParquetFile(path).iter_batches(
                    batch_size=batch_size, columns=['kmer', 'col_idx', 'count']):
                keys = batch.column(0).to_numpy(zero_copy_only=False)
                if not len(keys):
                    continue
                cols = batch.column(1).to_numpy()
                counts = batch.column(2).to_numpy()
                starts = np.empty(len(keys), dtype=bool)
                starts[0] = self.previous != keys[0]
                starts[1:] = keys[1:] != keys[:-1]
                starts = np.flatnonzero(starts)
                counts.astype(np.uint32, copy=False).tofile(self.data)
                # Use 64-bit offsets throughout; SciPy may downcast small matrices.
                cols.astype(np.int64, copy=False).tofile(self.cols)
                (starts.astype(np.int64) + self.nnz).tofile(self.ptr)
                if len(starts):
                    self.index.write_table(pa.Table.from_arrays([
                        pa.array(np.arange(self.rows, self.rows + len(starts), dtype=np.int64)),
                        pa.array(keys[starts], type=pa.string())], schema=schema))
                self.rows += len(starts)
                self.nnz += len(keys)
                self.previous = keys[-1]

        def close(self):
            self.stack.close()

        def finish(self):
            np.array([self.nnz], dtype=np.int64).tofile(self.ptr)
            self.close()
            def mapped(name, dtype):
                p = self.work / name
                return (np.memmap(p, mode='r', dtype=dtype) if p.stat().st_size
                        else np.empty(0, dtype=dtype))
            data = mapped('data.bin', np.uint32)
            cols = mapped('indices.bin', np.int64)
            ptr = mapped('indptr.bin', np.int64)
            X = csr_matrix((data, cols, ptr), shape=(self.rows, len(files)), copy=False)
            save_npz(self.dest / 'kmer_counts_csr.npz', X, compressed=compressed)
            del X, data, cols, ptr
            for p in self.work.glob('*.bin'):
                p.unlink()
            return self.rows, self.nnz

    with TemporaryDirectory(prefix='kmer_csr_', dir=scratch) as tmp:
        work = Path(tmp)
        spill = work / 'spill'
        spill.mkdir()
        con = duckdb.connect()
        global_writer = None
        manifest = []
        total_rows = total_nnz = 0
        try:
            con.execute(f'SET threads = {int(n_jobs)}')
            con.execute(f'SET memory_limit = {quote(memory_limit)}')
            con.execute(f'SET temp_directory = {quote(spill)}')
            con.execute('SET preserve_insertion_order = false')
            con.execute('SET partitioned_write_max_open_files = 16')
            con.register('samples', samples)
            # Bounded groups of input files; each input is scanned only once.
            parts = work / 'partitions'
            parts.mkdir()
            for start in tqdm(range(0, len(files), file_batch_size), desc='Partitioning file batches'):
                con.read_parquet(files[start:start + file_batch_size], filename=True).create_view('input_data', replace=True)
                dest = parts / f'batch_{start:06d}'
                con.execute(f'''COPY (
                    SELECT d.kmer, s.col_idx, d.count,
                           CAST(hash(d.kmer) % {int(n_partitions)} AS INTEGER) AS bucket
                    FROM input_data d JOIN samples s ON d.filename = s.filename
                    WHERE d.count > 0
                ) TO {quote(dest)} (FORMAT PARQUET, PARTITION_BY (bucket), COMPRESSION ZSTD)''')
            # Explicit sorted, single-file output for each bucket. Sorting is
            # parallel, but order preservation is necessary for CSR assembly.
            con.execute('SET preserve_insertion_order = true')
            if not sharded:
                global_writer = CSRWriter(out, work / 'global_arrays')
            for b in tqdm(range(n_partitions), desc='Building CSR buckets'):
                paths = sorted(parts.glob(f'batch_*/bucket={b}/*.parquet'))
                if not paths:
                    continue
                con.read_parquet([str(p) for p in paths], hive_partitioning=False).create_view('bucket_data', replace=True)
                sorted_file = work / 'sorted_bucket.parquet'
                con.execute(f'''COPY (
                    SELECT kmer, col_idx, CAST(SUM(count) AS UINTEGER) AS count
                    FROM bucket_data GROUP BY kmer, col_idx
                    HAVING SUM(count) >= {int(min_count)}
                    ORDER BY kmer, col_idx
                ) TO {quote(sorted_file)} (FORMAT PARQUET, COMPRESSION ZSTD, PER_THREAD_OUTPUT false)''')
                if sharded:
                    dest = out / f'bucket_{b:04d}'
                    writer = CSRWriter(dest, work / 'bucket_arrays')
                    try:
                        writer.append(sorted_file)
                        rows, nnz = writer.finish()
                    finally:
                        writer.close()
                    manifest.append({'bucket': b, 'directory': dest.name,
                                     'row_offset': total_rows, 'n_rows': rows, 'nnz': nnz})
                    total_rows += rows
                    total_nnz += nnz
                else:
                    global_writer.append(sorted_file)
                sorted_file.unlink()
                con.execute('DROP VIEW bucket_data')
                # Reclaim scratch after the bucket is safely written.
                for p in paths:
                    p.unlink()
            if global_writer is not None:
                total_rows, total_nnz = global_writer.finish()
        finally:
            if global_writer is not None:
                global_writer.close()
            con.close()
    info = {'shape': [total_rows, len(files)], 'nnz': total_nnz,
            'sharded': sharded, 'min_count': min_count, 'n_partitions': n_partitions,
            'shards': manifest}
    (out / 'manifest.json').write_text(json.dumps(info, indent=2) + '\n')
    print(f'Shape: {total_rows:,} x {len(files):,}; nnz: {total_nnz:,}')
    print(f'Saved to {out}')
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir', required=True, type=Path)
    p.add_argument('--pattern', default='*.parquet')
    p.add_argument('--output-dir', required=True)
    p.add_argument('--temp-dir', default='./scratch')
    p.add_argument('--n-jobs', type=int, default=8)
    p.add_argument('--memory-limit', default='52GB')
    p.add_argument('--n-partitions', type=int, default=128)
    p.add_argument('--file-batch-size', type=int, default=16)
    p.add_argument('--batch-size', type=int, default=250_000)
    p.add_argument('--min-count', type=int, default=1)
    p.add_argument('--single-matrix', action='store_true')
    p.add_argument('--compressed', action='store_true')
    a = p.parse_args()
    build_kmer_csr(sorted(a.input_dir.glob(a.pattern)), a.output_dir,
                   n_jobs=a.n_jobs, memory_limit=a.memory_limit,
                   n_partitions=a.n_partitions, file_batch_size=a.file_batch_size,
                   batch_size=a.batch_size, min_count=a.min_count,
                   temp_dir=a.temp_dir, compressed=a.compressed,
                   sharded=not a.single_matrix)

# if __name__ == '__main__':
#     main()


root_dir = "../data/counts_parquet/"

labels = pd.read_csv("../data/20261026.labels.csv")
sample_names = labels['sdfsd'].str.replace("_comb", "").str.strip().values
labels['sdfsd'] = sample_names
cancer_status = labels['Cancer_Status']
cancer_status = cancer_status.str.replace('Healthy control', 'Healthy Control')
labels['Cancer_Status'] = cancer_status
# labels.drop(columns=["Unnamed: 0"], inplace=True)
# convert it to binary
y = [0 if x == 'Healthy Control' else 1 for x in cancer_status]
labels['y'] = y
labels.sort_values(by='y', inplace=True)
y = labels['y'].values
sample_names = labels['sdfsd']
df_y = pd.DataFrame({"sample_name": sample_names, "y": y})
pqt_files = np.array([root_dir + sample_name + ".hg38.RG.parquet" for sample_name in df_y['sample_name']])

output_dir = build_kmer_csr(
    files=pqt_files,
    output_dir="results/CSR_batched",
    n_jobs=8,
    memory_limit="40GB",
    n_partitions=128,
    file_batch_size=16,
    batch_size=250_000,
    min_count=1,
    temp_dir="./scratch",
    compressed=False,
    sharded=False
)
