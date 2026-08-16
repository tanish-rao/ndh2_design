#!/bin/bash
#SBATCH --job-name=tier7_dft_top5
#SBATCH --partition=expansion
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=168:00:00
#SBATCH --output=logs/tier7_dft_top5_%j.out
#SBATCH --error=logs/tier7_dft_top5_%j.err

# Tier 7: DFT Analysis on Top 5 Candidates
# Quantum mechanical validation of binding sites

echo "=========================================="
echo "Tier 7: DFT Analysis (Top 5 Candidates)"
echo "=========================================="
echo "Start time: $(date)"
echo ""

# Setup
cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs
mkdir -p pipeline_results/tier7_dft_work

# Load ORCA module
module load orca/6.1.0
echo "ORCA version:"
orca --version 2>&1 | head -3
echo ""

# Activate conda environment for Python dependencies
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate my_esmfold

# Input files
INPUT="pipeline_results/tier7_top5.fasta"
STRUCTURES_DIR="pipeline_results/tier5_structures"
DOCKING_DIR="pipeline_results/tier6_docking_work"
OUTPUT_DIR="pipeline_results"
WORK_DIR="pipeline_results/tier7_dft_work"

# Check inputs
if [ ! -f "$INPUT" ]; then
    echo "ERROR: Input file not found: $INPUT"
    exit 1
fi

if [ ! -d "$STRUCTURES_DIR" ]; then
    echo "ERROR: Structures directory not found: $STRUCTURES_DIR"
    exit 1
fi

if [ ! -d "$DOCKING_DIR" ]; then
    echo "ERROR: Docking directory not found: $DOCKING_DIR"
    exit 1
fi

echo "Input: $INPUT"
echo "Sequences: $(grep -c '^>' $INPUT)"
echo "Structures directory: $STRUCTURES_DIR"
echo "Docking directory: $DOCKING_DIR"
echo ""

# Run Tier 7 DFT analysis
echo "Running DFT calculations with ORCA..."
echo "Note: This will take several hours (1-2 hours per sequence)"
echo ""

python -u filters/tier7_dft.py \
    --input $INPUT \
    --output $OUTPUT_DIR/tier7_dft.fasta \
    --structures_dir $STRUCTURES_DIR \
    --docking_dir $DOCKING_DIR \
    --min_gap 2.0 \
    --scores_file $OUTPUT_DIR/tier7_dft_scores.csv \
    --work_dir $WORK_DIR

echo ""
echo "=========================================="
echo "Tier 7 Complete"
echo "End time: $(date)"
echo "=========================================="

# Show results
if [ -f "$OUTPUT_DIR/tier7_dft.fasta" ]; then
    TIER7_COUNT=$(grep -c '^>' $OUTPUT_DIR/tier7_dft.fasta)
    INPUT_COUNT=$(grep -c '^>' $INPUT)
    echo ""
    echo "Results:"
    echo "  Input:  $INPUT_COUNT sequences (Top 5 candidates)"
    echo "  Output: $TIER7_COUNT sequences (Tier 7 output)"
    echo "  File:   $OUTPUT_DIR/tier7_dft.fasta"
    echo "  Scores: $OUTPUT_DIR/tier7_dft_scores.csv"
    echo ""
    echo "DFT filtered out $(( INPUT_COUNT - TIER7_COUNT )) sequences"
fi

echo ""
echo "DFT calculation files saved in: $WORK_DIR"
echo "  - *.inp: ORCA input files"
echo "  - *.out: ORCA output files"
echo ""
