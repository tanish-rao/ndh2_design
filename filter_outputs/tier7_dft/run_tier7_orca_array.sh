#!/bin/bash
#SBATCH --job-name=ndh2_t7_dft
#SBATCH --output=logs/tier7_dft_%A_%a.out
#SBATCH --error=logs/tier7_dft_%A_%a.err
#SBATCH --array=0-19
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --partition=expansion
#SBATCH --account=shapirolab

set -eo pipefail

# ORCA environment (module if available; else rely on ORCA_EXE in code)
module load orca/6.1.0 >/dev/null 2>&1 || true

# Conda for python deps
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate my_esmfold

cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs filter_outputs/pipeline_results/tier7/poses

# Inputs
PASSED_FASTA=${PASSED_FASTA:-filter_outputs/pipeline_results/tier6/tier6_docking.fasta}
STRUCT_DIR=${STRUCT_DIR:-filter_outputs/pipeline_results/tier5_structures}
WORK_T6=${WORK_T6:-filter_outputs/pipeline_results/tier6/work}
POSES_DIR=${POSES_DIR:-filter_outputs/pipeline_results/tier7/poses}
TOPN_IDS=${TOPN_IDS:-filter_outputs/pipeline_results/tier7/topN_ids.txt}
OUT_DIR=${OUT_DIR:-filter_outputs/pipeline_results/tier7}

# Collate NADH poses once (idempotent)
if [[ "${SLURM_ARRAY_TASK_ID:-0}" == "0" ]]; then
  echo "Collating NADH docking poses into $POSES_DIR ..."
  mkdir -p "$POSES_DIR"
  find "$WORK_T6" -type f -name "*_nadh_out.pdbqt" -print0 | xargs -0 -I{} cp -n "{}" "$POSES_DIR/" || true
  echo "Pose files: $(ls -1 $POSES_DIR/*_nadh_out.pdbqt 2>/dev/null | wc -l)"
fi

# Wait briefly for poses collation
for i in $(seq 1 20); do
  test -n "$(ls -1 $POSES_DIR/*_nadh_out.pdbqt 2>/dev/null | head -n 1)" && break
  sleep 10
done

# Select sequence for this task
IDX=${SLURM_ARRAY_TASK_ID}
SEQ_ID=$(sed -n "$((IDX+1))p" "$TOPN_IDS")
if [[ -z "$SEQ_ID" ]]; then
  echo "No sequence for index $IDX; exiting"
  exit 0
fi

echo "Tier 7 DFT for $SEQ_ID (task $IDX)"

# Create single-sequence FASTA
SEQ_FASTA="$OUT_DIR/${SEQ_ID}.fasta"
grep -A1 "^>$SEQ_ID$" "$PASSED_FASTA" > "$SEQ_FASTA" || true
if ! grep -q "^>" "$SEQ_FASTA"; then
  echo "ERROR: Could not extract $SEQ_ID from $PASSED_FASTA"
  exit 1
fi

# Run Tier 7 for this single sequence
python -u filters/tier7_dft.py \
  --input "$SEQ_FASTA" \
  --output "$OUT_DIR/${SEQ_ID}_tier7.fasta" \
  --structures_dir "$STRUCT_DIR" \
  --docking_dir "$POSES_DIR" \
  --min_gap 2.0 \
  --scores_file "$OUT_DIR/${SEQ_ID}_tier7_scores.csv" \
  --work_dir "$OUT_DIR/work/${SEQ_ID}"
