#!/bin/bash
#SBATCH --job-name=ndh2_gen10k
#SBATCH --partition=beta
#SBATCH --gres=gpu:nvidia_h200:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=1:00:00
#SBATCH --output=logs/ndh2_generation_%j.out
#SBATCH --error=logs/ndh2_generation_%j.err

echo "=========================================="
echo "NDH-2 Sequence Generation (10,000 seqs)"
echo "=========================================="
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $SLURMD_NODENAME"
echo "GPU: $CUDA_VISIBLE_DEVICES"
echo "Start time: $(date)"
echo ""

# Activate environment
source activate genslm_env

# Check GPU
echo "GPU Information:"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

echo ""
cd /resnick/groups/shapirolab/trao2/ndh2_design

# Generate 10,000 sequences
echo "Starting generation..."
python -u scripts/generation/generate_ndh2_sequences.py \
    --num_sequences 10000 \
    --output ndh2_generated_10k.fasta \
    --temperature 1.0 \
    --top_k 50 \
    --top_p 0.8 \
    --device cuda

echo ""
echo "Verifying output..."
if [ -f ndh2_generated_10k.fasta ]; then
    echo "✓ Output file created"
    SEQ_COUNT=$(grep -c "^>" ndh2_generated_10k.fasta)
    echo "✓ Generated $SEQ_COUNT sequences"
    
    FILE_SIZE=$(ls -lh ndh2_generated_10k.fasta | awk '{print $5}')
    echo "✓ File size: $FILE_SIZE"
    
    echo ""
    echo "First 10 sequence headers:"
    grep "^>" ndh2_generated_10k.fasta | head -10
    
    echo ""
    echo "Sample statistics:"
    python -c "
from Bio import SeqIO
seqs = list(SeqIO.parse('ndh2_generated_10k.fasta', 'fasta'))
lengths = [len(s.seq) for s in seqs]
print(f'Total sequences: {len(seqs)}')
print(f'Length range: {min(lengths)} - {max(lengths)} aa')
print(f'Mean length: {sum(lengths)/len(lengths):.1f} aa')
print(f'Median length: {sorted(lengths)[len(lengths)//2]} aa')
" 2>/dev/null || echo "  (BioPython stats skipped)"
else
    echo "✗ Output file not found"
    exit 1
fi

echo ""
echo "=========================================="
echo "Generation complete!"
echo "Output: ndh2_generated_10k.fasta"
echo "Next step: Run filtering pipeline"
echo "  bash run_filtering_pipeline.sh ndh2_generated_10k.fasta ndh2_filtered.fasta"
echo "=========================================="
echo "End time: $(date)"
