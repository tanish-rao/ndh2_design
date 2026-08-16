#!/bin/bash
#SBATCH --job-name=homolog_dock
#SBATCH --partition=expansion
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=logs/homolog_docking_%j.out
#SBATCH --error=logs/homolog_docking_%j.err

echo "=========================================="
echo "NDH-2 Homologs: Molecular Docking"
echo "=========================================="
echo "Start time: $(date)"
echo ""

cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs
mkdir -p pipeline_results/homolog_docking_work

# Activate docking environment
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate docking

# Check for required tools
echo "Checking for required tools..."
which obabel || { echo "ERROR: OpenBabel not found"; exit 1; }
python -c "from vina import Vina" || { echo "ERROR: Vina Python module not found"; exit 1; }
echo "✓ All tools available"
echo ""

# Run molecular docking
echo "Running molecular docking on homologs..."
echo ""

python -u filters/tier6_docking.py \
    --input pipeline_results/homologs_input.fasta \
    --output pipeline_results/homologs_docked.fasta \
    --structures_dir pipeline_results/homolog_structures \
    --min_nadh_energy -7.0 \
    --min_dhna_energy -7.0 \
    --scores_file pipeline_results/homolog_docking_scores.csv \
    --work_dir pipeline_results/homolog_docking_work

echo ""
echo "=========================================="
echo "Docking Complete"
echo "End time: $(date)"
echo "=========================================="

# Display summary
if [ -f "pipeline_results/homolog_docking_scores.csv" ]; then
    echo ""
    echo "Results Summary:"
    echo "  Total sequences docked: $(wc -l < pipeline_results/homolog_docking_scores.csv)"
    echo "  Scores saved to: pipeline_results/homolog_docking_scores.csv"
    echo "  Passed sequences: pipeline_results/homologs_docked.fasta"
fi
