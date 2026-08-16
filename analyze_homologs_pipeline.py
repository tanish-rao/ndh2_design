#!/usr/bin/env python3
"""
Run NDH-2 homolog training dataset through the pipeline
to identify best natural sequences for comparison
"""
import os
from pathlib import Path
from Bio import SeqIO

def prepare_homolog_dataset():
    """
    Prepare homolog dataset for pipeline analysis
    Filter to reasonable size and length range
    """
    print("=" * 70)
    print("PREPARING NDH-2 HOMOLOG DATASET")
    print("=" * 70)
    
    input_file = "ndh2_ref/model/final_membrane_ndh2_training.fasta"
    output_file = "pipeline_results/homologs_input.fasta"
    
    # Read all sequences
    sequences = list(SeqIO.parse(input_file, "fasta"))
    print(f"\nTotal homologs in training set: {len(sequences)}")
    
    # Filter by length (same as Tier 1: 300-500 aa)
    filtered = []
    for record in sequences:
        seq_len = len(record.seq)
        if 300 <= seq_len <= 500:
            filtered.append(record)
    
    print(f"After length filter (300-500 aa): {len(filtered)}")
    print(f"\nUsing ALL {len(filtered)} sequences for complete analysis...")
    
    # Save filtered sequences
    os.makedirs("pipeline_results", exist_ok=True)
    SeqIO.write(filtered, output_file, "fasta")
    
    print(f"\nSaved {len(filtered)} homologs to: {output_file}")
    
    # Print length statistics
    lengths = [len(r.seq) for r in filtered]
    print(f"\nLength statistics:")
    print(f"  Min: {min(lengths)} aa")
    print(f"  Max: {max(lengths)} aa")
    print(f"  Mean: {sum(lengths)/len(lengths):.1f} aa")
    
    print(f"\n{'=' * 70}")
    print("DATASET PREPARATION COMPLETE")
    print(f"{'=' * 70}")
    
    return output_file, len(filtered)

if __name__ == "__main__":
    prepare_homolog_dataset()
