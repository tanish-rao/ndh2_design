#!/bin/bash
#SBATCH --job-name=ndh2_t6_merge
#SBATCH --output=logs/pipeline_t6_merge_%j.out
#SBATCH --error=logs/pipeline_t6_merge_%j.err
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem=4G
#SBATCH --partition=expansion
#SBATCH --account=shapirolab

set -eo pipefail

source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh || true
conda activate my_esmfold || true

cd /resnick/groups/shapirolab/trao2/ndh2_design

OUT_DIR=${OUT_DIR:-filter_outputs/pipeline_results/tier6}
CHUNK_DIR="$OUT_DIR/chunks"
CSV_OUT="$OUT_DIR/tier6_docking_scores.csv"
FASTA_OUT="$OUT_DIR/tier6_docking.fasta"

mkdir -p "$OUT_DIR"

python - <<'PY'
import os, glob, csv
out_dir = "filter_outputs/pipeline_results/tier6"
chunk_dir = os.path.join(out_dir, "chunks")
os.makedirs(out_dir, exist_ok=True)

# Merge CSVs
csv_files = sorted(glob.glob(os.path.join(chunk_dir, "chunk_*_scores.csv")))
rows = []
headers = None
for fp in csv_files:
    with open(fp, newline='') as f:
        r = csv.reader(f)
        h = next(r, None)
        if headers is None and h is not None:
            headers = h
        for row in r:
            rows.append(row)
if headers:
    with open(os.path.join(out_dir, "tier6_docking_scores.csv"), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)
    print(f"Wrote CSV with {len(rows)} rows from {len(csv_files)} chunks")
else:
    print("No CSV chunks found; skipping CSV merge")

# Merge FASTAs
fasta_files = sorted(glob.glob(os.path.join(chunk_dir, "chunk_*.fasta")))
seen = set()
count = 0
with open(os.path.join(out_dir, "tier6_docking.fasta"), 'w') as out_f:
    for fp in fasta_files:
        with open(fp) as f:
            write = False
            for line in f:
                if line.startswith('>'):
                    key = line.strip()
                    write = key not in seen
                    if write:
                        seen.add(key)
                        out_f.write(line)
                        count += 1
                else:
                    if write:
                        out_f.write(line)
print(f"Wrote FASTA with {count} records from {len(fasta_files)} chunks")
PY
