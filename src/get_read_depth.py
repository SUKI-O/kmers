#!/usr/bin/env python3

from pathlib import Path
import subprocess
import pandas as pd


BAM_DIR = Path(
    "/groups/ludwigcenterprojects1/cdouvil1/RealSeqS/exprs/kmers/bams"
)

OUTPUT_CSV = "../../data/bam_read_counts.csv"


def get_read_count(bam_path):
    """
    Return total number of alignment records in a BAM file.
    Equivalent to:
        samtools view -c file.bam
    """
    result = subprocess.run(
        [
            "samtools",
            "view",
            "-c",
            str(bam_path),
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    return int(result.stdout.strip())


rows = []

bam_files = sorted(BAM_DIR.glob("*.bam"))

print(f"Found {len(bam_files)} BAM files")

for i, bam_path in enumerate(bam_files, start=1):

    try:
        depth = get_read_count(bam_path)

        sample_name = bam_path.stem

        rows.append({
            "sample_name": sample_name,
            "depth": depth,
        })

        print(
            f"[{i}/{len(bam_files)}] "
            f"{sample_name}: {depth:,}"
        )

    except Exception as e:
        print(
            f"FAILED: {bam_path.name}: {e}"
        )


df = pd.DataFrame(
    rows,
    columns=["sample_name", "depth"]
)

df.to_csv(
    OUTPUT_CSV,
    index=False
)

print(f"\nSaved to: {OUTPUT_CSV}")