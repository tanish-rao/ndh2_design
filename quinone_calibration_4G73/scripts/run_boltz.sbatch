#!/bin/bash
#SBATCH --job-name=q4g73_boltz
#SBATCH --output=logs/boltz_%A_%a.out
#SBATCH --error=logs/boltz_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=64G
#SBATCH --gres=gpu:h100:1
#SBATCH --partition=gpu --account=shapirolab
#SBATCH --array=0-5
# 6 jobs = {nadh, nonadh} x seeds {11,22,33}: yeast Ndi1 (4G73 sequence) + FAD + UQ5 (+/- NADH)
set -eo pipefail
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate /resnick/groups/shapirolab/trao2/envs/boltz
cd /resnick/groups/shapirolab/trao2/ndh2_design/quinone_calibration_4G73
NAMES=(nadh nonadh); SEEDS=(11 22 33)
N=${NAMES[$((SLURM_ARRAY_TASK_ID/3))]}; S=${SEEDS[$((SLURM_ARRAY_TASK_ID%3))]}
mkdir -p results/boltz_${N}_seed$S
boltz predict inputs/yeast_$N.yaml --out_dir results/boltz_${N}_seed$S \
  --cache /resnick/groups/shapirolab/trao2/envs/boltz_cache \
  --accelerator gpu --devices 1 --output_format pdb --diffusion_samples 5 \
  --recycling_steps 3 --no_kernels --seed $S --use_msa_server
