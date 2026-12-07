#!/bin/bash
#SBATCH --job-name=esmfold_tier5
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=logs/esmfold_tier5_%j.out
#SBATCH --error=logs/esmfold_tier5_%j.err

# Generate ESMFold structures for the 31 Tier 5 sequences

echo "=========================================="
echo "Generating ESMFold Structures for Tier 5"
echo "=========================================="
echo "Start time: $(date)"
echo ""

cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs
mkdir -p pipeline_results/tier5_structures

# Activate ESMFold environment
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate my_esmfold

INPUT="pipeline_results/tier5_clustered.fasta"
OUTPUT_DIR="pipeline_results/tier5_structures"

echo "Input: $INPUT"
echo "Sequences: $(grep -c '^>' $INPUT)"
echo "Output directory: $OUTPUT_DIR"
echo ""

# Run ESMFold on Tier 5 sequences
python -u scripts/structure_docking/generate_structures_for_docking.py

echo ""
echo "=========================================="
echo "Structure Generation Complete"
echo "End time: $(date)"
echo "=========================================="

# Count structures
STRUCT_COUNT=$(ls -1 $OUTPUT_DIR/*.pdb 2>/dev/null | wc -l)
echo ""
echo "Generated structures: $STRUCT_COUNT"
echo "Expected: 31"
