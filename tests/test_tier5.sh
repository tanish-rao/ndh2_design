#!/bin/bash
#SBATCH --job-name=tier5_test
#SBATCH --partition=expansion
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=logs/tier5_test_%j.out
#SBATCH --error=logs/tier5_test_%j.err

# Test Tier 5 (CD-HIT clustering) on Tier 4 output

echo "=========================================="
echo "Testing Tier 5: CD-HIT Clustering"
echo "=========================================="
echo "Start time: $(date)"
echo ""

# Setup
cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs

# Activate environment
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate my_esmfold

# Check if CD-HIT is available
echo "Checking for CD-HIT..."
if command -v cd-hit &> /dev/null; then
    echo "  CD-HIT found: $(which cd-hit)"
else
    echo "  WARNING: CD-HIT not found, will try MMseqs2"
fi
echo ""

# Input from Tier 4 output
INPUT="pipeline_results/tier4_topology.fasta"
OUTPUT_DIR="pipeline_results"

if [ ! -f "$INPUT" ]; then
    echo "ERROR: Tier 4 output not found at $INPUT"
    echo "Please run tests/test_tier4.sh first"
    exit 1
fi

echo "Input: $INPUT"
echo "Sequences: $(grep -c '^>' $INPUT)"
echo ""

# Run Tier 5 with higher identity threshold (0.9 = 90% to keep more diversity)
python -u filters/run_pipeline.py \
    --input $INPUT \
    --output_dir $OUTPUT_DIR \
    --tiers 5 \
    --cluster_identity 0.9 \
    --blast_threads 8

echo ""
echo "=========================================="
echo "Tier 5 Complete"
echo "End time: $(date)"
echo "=========================================="

# Show results
if [ -f "$OUTPUT_DIR/tier5_clustering.fasta" ]; then
    TIER5_COUNT=$(grep -c '^>' $OUTPUT_DIR/tier5_clustering.fasta)
    INPUT_COUNT=$(grep -c '^>' $INPUT)
    echo ""
    echo "Results:"
    echo "  Input:  $INPUT_COUNT sequences (Tier 4 output)"
    echo "  Output: $TIER5_COUNT sequences (Tier 5 output)"
    echo "  File:   $OUTPUT_DIR/tier5_clustering.fasta"
    echo ""
    echo "Clustering reduced sequences by $(( INPUT_COUNT - TIER5_COUNT )) ($(( 100 * (INPUT_COUNT - TIER5_COUNT) / INPUT_COUNT ))% reduction)"
fi
