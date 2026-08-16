#!/bin/bash
#SBATCH --job-name=homolog_struct
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=logs/homolog_structures_%j.out
#SBATCH --error=logs/homolog_structures_%j.err

echo "=========================================="
echo "NDH-2 Homologs: Structure Prediction"
echo "=========================================="
echo "Start time: $(date)"
echo ""

cd /resnick/groups/shapirolab/trao2/ndh2_design
mkdir -p logs
mkdir -p pipeline_results/homolog_structures

# Activate ESMFold environment
source /resnick/groups/shapirolab/trao2/miniconda3/bin/activate my_esmfold

# Run ESMFold structure prediction
echo "Generating structures for 100 homologs with ESMFold..."
echo ""

python -u << 'EOF'
import os
import torch
from Bio import SeqIO
import esm
from pathlib import Path

# Load ESMFold model
print("Loading ESMFold model...")
model = esm.pretrained.esmfold_v1()
model = model.eval()

device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
print(f"Using device: {device}")
model = model.to(device)

# Load sequences
input_fasta = "pipeline_results/homologs_input.fasta"
output_dir = Path("pipeline_results/homolog_structures")
output_dir.mkdir(parents=True, exist_ok=True)

sequences = list(SeqIO.parse(input_fasta, "fasta"))
print(f"\nGenerating structures for {len(sequences)} sequences...")

plddt_scores = []

for i, record in enumerate(sequences, 1):
    seq_id = record.id
    sequence = str(record.seq)
    
    print(f"  {i}/{len(sequences)}: {seq_id} ({len(sequence)} aa)")
    
    # Generate structure
    with torch.no_grad():
        output = model.infer_pdb(sequence)
    
    # Save PDB
    pdb_file = output_dir / f"{seq_id}.pdb"
    with open(pdb_file, "w") as f:
        f.write(output)
    
    # Extract pLDDT
    plddt_values = []
    with open(pdb_file) as f:
        for line in f:
            if line.startswith("ATOM"):
                try:
                    plddt = float(line[60:66])
                    plddt_values.append(plddt)
                except (ValueError, IndexError):
                    continue
    
    if plddt_values:
        mean_plddt = sum(plddt_values) / len(plddt_values)
        plddt_scores.append((seq_id, mean_plddt))
        print(f"    pLDDT: {mean_plddt:.2f}")

# Save pLDDT scores
import csv
with open("pipeline_results/homolog_plddt_scores.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["sequence_id", "plddt"])
    writer.writerows(plddt_scores)

print(f"\n✓ Generated {len(sequences)} structures")
print(f"✓ Saved pLDDT scores to: pipeline_results/homolog_plddt_scores.csv")
EOF

echo ""
echo "=========================================="
echo "Structure Generation Complete"
echo "End time: $(date)"
echo "=========================================="
