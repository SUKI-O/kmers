import argparse
import concurrent.futures
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from stream_canonical_kmers import load_bam_paths

def process_bam(bam_path):
    bam_path = Path(bam_path)
    real_path = bam_path.resolve() 
    
    stats = {
        "File Name": bam_path.name,
        "Total Reads": 0,
        "Mapped Reads": 0,
        "Mapping Rate (%)": 0.0,
        "Avg Read Length": 0.0,
        "Avg MAPQ": 0.0,
        "Est. Depth (hg38)": 0.0
    }
    
    try:
        if not real_path.is_file():
            raise FileNotFoundError(f"BAM file not found: {real_path}")

        bai_path1 = Path(f"{real_path}.bai")
        bai_path2 = real_path.with_suffix('.bai')
        
        if bai_path1.exists():
            index_file = str(bai_path1)
        elif bai_path2.exists():
            index_file = str(bai_path2)
        else:
            # Generate the index directly next to the real BAM file
            # pysam.index defaults to creating a file named {real_path}.bai
            pysam.index(str(real_path))
            index_file = str(bai_path1)
            
        with pysam.AlignmentFile(str(real_path), "rb", index_filename=index_file) as bam:
            
            # --- THE FIX: Sum contig-by-contig statistics directly from the index ---
            mapped = 0
            unmapped = 0
            for contig_stat in bam.get_index_statistics():
                mapped += contig_stat.mapped
                unmapped += contig_stat.unmapped
                
            # Add reads that completely lack genomic coordinates
            unmapped += bam.nocoordinate
            
            stats["Mapped Reads"] = mapped
            stats["Total Reads"] = mapped + unmapped
            # ------------------------------------------------------------------------
            
            # Catch empty/broken indices before doing math
            if stats["Total Reads"] == 0:
                raise ValueError("Index shows 0 total reads. BAM may be empty or not coordinate-sorted.")
            
            stats["Mapping Rate (%)"] = round((stats["Mapped Reads"] / stats["Total Reads"]) * 100, 2)
            
            mapqs = []
            lengths = []
            
            # Subsample for speed
            for i, read in enumerate(bam):
                if i >= 100000:
                    break
                if not read.is_unmapped:
                    mapqs.append(read.mapping_quality)
                    lengths.append(read.query_length)
            
            if mapqs:
                stats["Avg MAPQ"] = round(np.mean(mapqs), 4)
                stats["Avg Read Length"] = round(np.mean(lengths), 1)
                
                total_mapped_bases = stats["Mapped Reads"] * stats["Avg Read Length"]
                stats["Est. Depth (hg38)"] = round(total_mapped_bases / (9.0 * 1e5), 4)
                
    except Exception as e:
        # Include the specific error type to make debugging easier if it still fails
        stats["Error"] = f"{type(e).__name__}: {str(e)}"
        
    return stats

def main(bam_list, out_dir="../data/", suffix=None, num_workers=8):
    manifest = Path(bam_list).expanduser().absolute()
    bam_files = [
        manifest.parent / Path(path).expanduser()
        for path in load_bam_paths(manifest)
    ]
    if not bam_files:
        raise ValueError(f"No BAM paths found in {manifest}")
        
    print(f"Found {len(bam_files)} BAM files. Extracting stats using {num_workers} parallel workers...")
    
    results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=num_workers) as executor:
        for stats in executor.map(process_bam, bam_files):
            results.append(stats)
            print(f"Processed: {stats['File Name']}")
            
    df = pd.DataFrame(results)
    
    cols = ["File Name", "Total Reads", "Mapped Reads", "Mapping Rate (%)", 
            "Avg Read Length", "Avg MAPQ", "Est. Depth (hg38)"]
    if "Error" in df.columns:
        cols.append("Error")
    df = df[cols]
    
    file_name = f"bam_stats_{suffix}.csv" if suffix else "bam_stats.csv"
    output_path = Path(out_dir).expanduser() / file_name
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, index=False)
    print(f"\nFinished! Saved results to '{output_path}'")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Collect BAM statistics from a text manifest.")
    parser.add_argument(
        "bam_list",
        type=Path,
        help="One BAM path per line; relative paths are relative to the manifest. Blank and # lines are ignored.",
    )
    parser.add_argument("out_dir", nargs="?", default=".", help="CSV output directory (default: current directory)")
    parser.add_argument("--suffix", help="Write bam_stats_SUFFIX.csv")
    parser.add_argument("--num-workers", type=int, default=8, help="Number of worker processes (default: 8)")
    args = parser.parse_args()
    try:
        main(args.bam_list, args.out_dir, suffix=args.suffix, num_workers=args.num_workers)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
