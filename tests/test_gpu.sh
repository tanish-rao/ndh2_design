#!/bin/bash
#SBATCH --job-name=ndh2_test
#SBATCH --partition=beta
#SBATCH --gres=gpu:nvidia_h200:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=0:15:00
#SBATCH --output=logs/ndh2_test_%j.out
#SBATCH --error=logs/ndh2_test_%j.err

echo "=========================================="
echo "NDH-2 Quick Test Generation (GPU)"
echo "=========================================="
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $SLURMD_NODENAME"
echo "Start time: $(date)"
echo ""

# Activate environment
source activate genslm_env

# Check GPU
nvidia-smi --query-gpu=name --format=csv,noheader

echo ""
cd /resnick/groups/shapirolab/trao2/ndh2_design

# Generate 10 test sequences on GPU
python scripts/generation/generate_ndh2_sequences.py \
    --num_sequences 10 \
    --output ndh2_test.fasta \
    --temperature 1.0 \
    --top_k 50 \
    --top_p 0.8 \
    --device cuda

echo ""
echo "Verifying output..."
if [ -f ndh2_test.fasta ]; then
    echo "✓ Output file created"
    SEQ_COUNT=$(grep -c "^>" ndh2_test.fasta)
    echo "✓ Generated $SEQ_COUNT sequences"
    echo ""
    echo "First 20 lines of output:"
    head -20 ndh2_test.fasta
else
    echo "✗ Output file not found"
fi

echo ""
echo "End time: $(date)"
echo "=========================================="
