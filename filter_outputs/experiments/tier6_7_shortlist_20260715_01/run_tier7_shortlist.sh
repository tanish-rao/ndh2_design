#!/bin/bash
#SBATCH --job-name=ndh2_t7_shortlist
#SBATCH --output=logs/t7_shortlist_%j.out
#SBATCH --error=logs/t7_shortlist_%j.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --partition=expansion
#SBATCH --account=shapirolab

set -eo pipefail
module purge >/dev/null 2>&1 || true
module load openmpi >/dev/null 2>&1
module load orca/6.1.0 >/dev/null 2>&1
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate my_esmfold

cd /resnick/groups/shapirolab/trao2/ndh2_design

EXP_DIR="filter_outputs/experiments/tier6_7_shortlist_20260715_01"
IN_FASTA="$EXP_DIR/sequences/shortlist_variants.fasta"
STRUCT_DIR="$EXP_DIR/structures"
DOCK_DIR="$EXP_DIR/tier6/work/chunk_0"
OUT_DIR="$EXP_DIR/tier7"
mkdir -p "$OUT_DIR" logs

python -u filters/tier7_dft.py \
  --input "$IN_FASTA" \
  --output "$OUT_DIR/tier7_shortlist.fasta" \
  --structures_dir "$STRUCT_DIR" \
  --docking_dir "$DOCK_DIR" \
  --min_gap 2.0 \
  --scores_file "$OUT_DIR/tier7_shortlist_scores.csv" \
  --work_dir "$OUT_DIR/work"
