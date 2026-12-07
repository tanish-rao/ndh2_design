#!/bin/bash
#SBATCH --job-name=tier6_docking
#SBATCH --partition=expansion
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=logs/tier6_docking_%j.out
#SBATCH --error=logs/tier6_docking_%j.err

# Test Tier 6 (Molecular Docking) on the 31 Tier 5 sequences

echo "=========================================="
echo "Testing Tier 6: Molecular Docking"
echo "=========================================="
echo "Start time: $(date)"
echo ""

# Setup
cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs
mkdir -p pipeline_results/tier6_docking_work

# Activate docking environment
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate docking

# Check required tools
echo "Checking docking tools..."
python -c "import vina; print('  Vina:', vina.__version__)" || exit 1
which obabel > /dev/null && echo "  OpenBabel: $(which obabel)" || exit 1
echo ""

# Input from Tier 5 output (31 sequences)
INPUT="pipeline_results/tier5_clustered.fasta"
STRUCTURES_DIR="pipeline_results/tier5_structures"
OUTPUT_DIR="pipeline_results"
WORK_DIR="pipeline_results/tier6_docking_work"

# Check if structures exist
if [ ! -d "$STRUCTURES_DIR" ]; then
    echo "ERROR: Structures directory not found at $STRUCTURES_DIR"
    echo "Please run scripts/structure_docking/generate_tier5_structures.sh first"
    exit 1
fi

STRUCT_COUNT=$(ls -1 $STRUCTURES_DIR/*.pdb 2>/dev/null | wc -l)
if [ "$STRUCT_COUNT" -eq 0 ]; then
    echo "ERROR: No PDB structures found in $STRUCTURES_DIR"
    echo "Please generate ESMFold structures first"
    exit 1
fi

echo "Input: $INPUT"
echo "Sequences: $(grep -c '^>' $INPUT)"
echo "Structures directory: $STRUCTURES_DIR"
echo "Available structures: $STRUCT_COUNT"
echo ""

# Run Tier 6 docking
echo "Running molecular docking with NADH and DHNA..."
echo ""

python -u filters/tier6_docking.py \
    --input $INPUT \
    --output $OUTPUT_DIR/tier6_docking.fasta \
    --structures_dir $STRUCTURES_DIR \
    --min_nadh_energy -7.0 \
    --min_dhna_energy -7.0 \
    --scores_file $OUTPUT_DIR/tier6_docking_scores.csv \
    --work_dir $WORK_DIR

echo ""
echo "=========================================="
echo "Tier 6 Complete"
echo "End time: $(date)"
echo "=========================================="

# Show results
if [ -f "$OUTPUT_DIR/tier6_docking.fasta" ]; then
    TIER6_COUNT=$(grep -c '^>' $OUTPUT_DIR/tier6_docking.fasta)
    INPUT_COUNT=$(grep -c '^>' $INPUT)
    echo ""
    echo "Results:"
    echo "  Input:  $INPUT_COUNT sequences (Tier 5 output)"
    echo "  Output: $TIER6_COUNT sequences (Tier 6 output)"
    echo "  File:   $OUTPUT_DIR/tier6_docking.fasta"
    echo "  Scores: $OUTPUT_DIR/tier6_docking_scores.csv"
    echo ""
    echo "Docking filtered out $(( INPUT_COUNT - TIER6_COUNT )) sequences"
fi
