#!/bin/bash
#SBATCH --job-name=tier4_test
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/tier4_test_%j.out
#SBATCH --error=logs/tier4_test_%j.err

# Test Tier 4 (TM topology) on the 313 sequences that passed Tier 3

echo "=========================================="
echo "Testing Tier 4: TM Topology Filter"
echo "=========================================="
echo "Start time: $(date)"
echo ""

# Setup
cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs

# Activate environment
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate my_esmfold

# Input from Tier 3 output (313 sequences from 400-token model)
INPUT="pipeline_results/tier3_esmfold.fasta"
OUTPUT_DIR="pipeline_results"

echo "Input: $INPUT"
echo "Sequences: $(grep -c '^>' $INPUT)"
echo ""

# Run Tier 4 only
python -u filters/run_pipeline.py \
    --input $INPUT \
    --output_dir $OUTPUT_DIR \
    --tiers 4 \
    --min_tm 4 \
    --blast_threads 8

echo ""
echo "=========================================="
echo "Tier 4 Complete"
echo "End time: $(date)"
echo "=========================================="

# Show results
if [ -f "$OUTPUT_DIR/tier4_topology.fasta" ]; then
    TIER4_COUNT=$(grep -c '^>' $OUTPUT_DIR/tier4_topology.fasta)
    echo ""
    echo "Results:"
    echo "  Input:  313 sequences (Tier 3 output)"
    echo "  Output: $TIER4_COUNT sequences (Tier 4 output)"
    echo "  File:   $OUTPUT_DIR/tier4_topology.fasta"
fi
