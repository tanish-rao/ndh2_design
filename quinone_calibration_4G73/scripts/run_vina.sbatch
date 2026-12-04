#!/bin/bash
#SBATCH --job-name=q4g73_vina
#SBATCH --output=logs/vina_%j.out
#SBATCH --error=logs/vina_%j.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=16G
#SBATCH --partition=expansion --account=shapirolab
set -eo pipefail
export PATH=/resnick/groups/shapirolab/trao2/envs/autodock/bin:$PATH
cd /resnick/groups/shapirolab/trao2/ndh2_design/quinone_calibration_4G73
python -u scripts/vina_dock.py
