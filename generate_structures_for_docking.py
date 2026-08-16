#!/usr/bin/env python3
"""
Generate ESMFold structures for Tier 5 sequences for molecular docking.
"""
import torch
from Bio import SeqIO
import os
from pathlib import Path

def main():
    # Setup
    input_fasta = "pipeline_results/tier5_clustered.fasta"
    output_dir = "pipeline_results/tier5_structures"
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Load ESMFold model
    print("Loading ESMFold model...")
    model = torch.hub.load("facebookresearch/esm:main", "esmfold_v1")
    model = model.eval()
    
    # Move to GPU if available
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Using device: {device}")
    model = model.to(device)
    
    # Load sequences
    sequences = list(SeqIO.parse(input_fasta, "fasta"))
    print(f"\nGenerating structures for {len(sequences)} sequences...")
    print(f"Output directory: {output_dir}\n")
    
    success_count = 0
    for i, record in enumerate(sequences):
        seq_id = record.id
        sequence = str(record.seq)
        
        print(f"[{i+1}/{len(sequences)}] {seq_id} ({len(sequence)} aa)...", end=" ")
        
        output_pdb = os.path.join(output_dir, f"{seq_id}.pdb")
        
        if os.path.exists(output_pdb):
            print("exists, skipping")
            success_count += 1
            continue
        
        try:
            # Predict structure
            with torch.no_grad():
                output = model.infer_pdb(sequence)
            
            # Save PDB
            with open(output_pdb, 'w') as f:
                f.write(output)
            
            print("✓")
            success_count += 1
            
        except Exception as e:
            print(f"✗ Error: {e}")
            continue
    
    print(f"\n{'='*60}")
    print(f"Structure generation complete!")
    print(f"Successfully generated: {success_count}/{len(sequences)} structures")
    print(f"Output directory: {output_dir}")
    print(f"{'='*60}")

if __name__ == "__main__":
    main()
