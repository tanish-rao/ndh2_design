#!/bin/bash
#SBATCH --job-name=lp_boltz
#SBATCH --output=logs/boltz_%A_%a.out
#SBATCH --error=logs/boltz_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=64G
#SBATCH --gres=gpu:h100:1
#SBATCH --partition=gpu --account=shapirolab
#SBATCH --array=0-11
# 12 jobs = {uq5_nadh,uq5_nonadh,dhna_nadh,dhna_nonadh} x seeds {11,22,33}: L. plantarum Ndh2 (422 aa)
set -eo pipefail
source /resnick/groups/shapirolab/trao2/miniconda3/etc/profile.d/conda.sh
conda activate /resnick/groups/shapirolab/trao2/envs/boltz
cd /resnick/groups/shapirolab/trao2/ndh2_design/quinone_calibration_4G73
NAMES=(lp_uq5_nadh lp_uq5_nonadh lp_dhna_nadh lp_dhna_nonadh); SEEDS=(11 22 33)
N=${NAMES[$((SLURM_ARRAY_TASK_ID/3))]}; S=${SEEDS[$((SLURM_ARRAY_TASK_ID%3))]}
mkdir -p results/boltz_${N}_seed$S
boltz predict inputs/$N.yaml --out_dir results/boltz_${N}_seed$S \
  --cache /resnick/groups/shapirolab/trao2/envs/boltz_cache \
  --accelerator gpu --devices 1 --output_format pdb --diffusion_samples 5 \
  --recycling_steps 3 --no_kernels --seed $S --use_msa_server
