#!/bin/bash
#SBATCH --job-name=cqf_batch
#SBATCH --output=logs/cqf/cqf_%A_%a.log
#SBATCH --error=logs/cqf/cqf_%A_%a.log
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem=64G

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

source /cm/shared/apps/anaconda3/2023.09/etc/profile.d/conda.sh
conda activate kmers

# Find the sample corresponding to this array index.
SAMPLE=$(python - "$SLURM_ARRAY_TASK_ID" <<'PY'
import sys
from pathlib import Path
from prepare_filtered_reads import ROOT, bam_names_from_csv

names = bam_names_from_csv(ROOT / "data/subset_bam_files.csv")
index = int(sys.argv[1])
assert len(names) == 100, f"Expected 100 samples, found {len(names)}"
print(Path(names[index]).stem)
PY
)

# Support both filtered FASTQ naming conventions.
FASTQ=""

for candidate in \
    "filtered_data/${SAMPLE}.filtered.k21.mapq30.fastq.gz" \
    "filtered_data/${SAMPLE}.fastq.gz"
do
    if [[ -s "$candidate" ]]; then
        FASTQ="$candidate"
        break
    fi
done

if [[ -z "$FASTQ" ]]; then
    echo "ERROR: Filtered FASTQ missing for $SAMPLE" >&2
    exit 1
fi

SUMMARY="${FASTQ%.fastq.gz}.summary.json"

if [[ ! -s "$SUMMARY" ]]; then
    echo "ERROR: Summary JSON missing for $SAMPLE" >&2
    exit 1
fi

echo "Job ID: $SLURM_JOB_ID"
echo "Sample index: $SLURM_ARRAY_TASK_ID"
echo "Sample: $SAMPLE"
echo "Input FASTQ: $FASTQ"
echo "Threads: $SLURM_CPUS_PER_TASK"
echo "Start: $(date)"

# Do not overwrite an existing CQF index.
# Skip only when a successful matching metric is recorded.
INDEX="output_filtered/${SAMPLE}.k21.exact.squeakr"

if [[ -e "$INDEX" ]]; then
    python - "$SAMPLE" "$INDEX" "$FASTQ" <<'PY'
import csv
import sys
from pathlib import Path

sample, index, fastq = sys.argv[1:]
metrics = Path("logs/cqf_filtered_metrics.csv")

valid = False

if Path(index).is_file() and Path(index).stat().st_size > 0 and metrics.exists():
    with metrics.open(newline="") as f:
        for row in csv.DictReader(f):
            if (
                row["sample"] == sample
                and row["status"] == "ok"
                and row["expected_total"] == row["observed_total"]
                and Path(row["fastq"]).resolve() == Path(fastq).resolve()
            ):
                valid = True
                break

if not valid:
    sys.exit(
        f"ERROR: Existing CQF for {sample} has no matching "
        "successful metrics record. Inspect before rerunning."
    )

print(f"[SKIP] Valid completed CQF: {sample}")
PY
    exit 0
fi

# Build exact CQF using the existing benchmark runner.
python -u run_squeakr_filtered.py \
    --fastq "$FASTQ" \
    --outdir output_filtered \
    --log logs/cqf_filtered_metrics.csv \
    --k 21 \
    --threads "$SLURM_CPUS_PER_TASK" \
    --log-slots 28

echo "End: $(date)"
