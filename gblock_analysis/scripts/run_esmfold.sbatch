#!/bin/bash
#SBATCH --job-name=gb_esmfold
#SBATCH --output=logs/esmfold_%j.out
#SBATCH --error=logs/esmfold_%j.err
#SBATCH --time=02:00:00
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=64G
#SBATCH --gres=gpu:v100:1
#SBATCH --partition=gpu --account=shapirolab
set -eo pipefail
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate my_esmfold
cd /resnick/groups/shapirolab/trao2/ndh2_design
python -u filter_outputs/tier3_esmfold/refold_esmfold_v1.py --input gblock_analysis/inputs/both.fasta \
  --out_dir gblock_analysis/results/esmfold --scores_file gblock_analysis/results/esmfold/plddt.csv \
  --chunk_size 64 --chunk_index 0 --num_chunks 1
