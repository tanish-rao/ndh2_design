#!/bin/bash
#SBATCH --job-name=parent_t7_dft
#SBATCH --output=logs/parent_t7_dft_%j.out
#SBATCH --error=logs/parent_t7_dft_%j.err
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --partition=expansion
#SBATCH --account=shapirolab

set -eo pipefail
module load orca/6.1.0 >/dev/null 2>&1 || true
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate my_esmfold

cd /resnick/groups/shapirolab/trao2/ndh2_design
INPUT=filter_outputs/pipeline_results/tier7/parent_run/parent.fasta
STRUCT_DIR=parent_info/outputs
POSES_DIR=filter_outputs/pipeline_results/tier7/parent_run/poses
OUT_DIR=filter_outputs/pipeline_results/tier7/parent_run

python -u filters/tier7_dft.py \
  --input "$INPUT" \
  --output "$OUT_DIR/parent_tier7.fasta" \
  --structures_dir "$STRUCT_DIR" \
  --docking_dir "$POSES_DIR" \
  --min_gap 2.0 \
  --scores_file "$OUT_DIR/parent_tier7_scores.csv" \
  --work_dir "$OUT_DIR/work"
