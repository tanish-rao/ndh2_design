#!/usr/bin/env python3
"""
Create the final training set for membrane-associated NDH-2 generation
"""
from Bio import SeqIO
from pathlib import Path
import random

def create_final_training_set():
    """Create a comprehensive training set for membrane NDH-2."""
    
    sequences = []
    
    # 1. Start with the L. plantarum seed (most important)
    for record in SeqIO.parse("/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/seed_Lplantarum_ndh2.fasta", "fasta"):
        sequences.append(record)
        print(f"Added seed: {record.id}")
    
    # 2. Add all strong membrane sequences (669 sequences)
    strong_count = 0
    for record in SeqIO.parse("strong_membrane_ndh2.fasta", "fasta"):
        if record.id != "Lplantarum_NDH2_seed":  # Avoid duplicates
            sequences.append(record)
            strong_count += 1
    
    print(f"Added {strong_count} strong membrane sequences")
    
    # 3. Add diverse membrane sequences to reach ~2000 total
    membrane_count = 0
    target_total = 2000
    
    # Shuffle for diversity
    all_membrane = list(SeqIO.parse("membrane_ndh2_large_set.fasta", "fasta"))
    random.shuffle(all_membrane)
    
    for record in all_membrane:
        if len(sequences) >= target_total:
            break
        
        # Skip if already added
        if record.id in [seq.id for seq in sequences]:
            continue
        
        sequences.append(record)
        membrane_count += 1
    
    print(f"Added {membrane_count} additional membrane sequences")
    
    # 4. Remove duplicates and save
    unique_sequences = []
    seen_ids = set()
    
    for record in sequences:
        if record.id not in seen_ids:
            unique_sequences.append(record)
            seen_ids.add(record.id)
    
    # Save final training set
    output_file = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/final_membrane_ndh2_training.fasta"
    SeqIO.write(unique_sequences, output_file, "fasta")
    
    print(f"\nFinal training set created:")
    print(f"  Total sequences: {len(unique_sequences)}")
    print(f"  Saved to: {output_file}")
    
    # Statistics
    print(f"\nTraining set statistics:")
    lengths = [len(seq.seq) for seq in unique_sequences]
    print(f"  Length range: {min(lengths)} - {max(lengths)}")
    print(f"  Mean length: {sum(lengths)/len(lengths):.1f}")
    
    # Check membrane features
    from collections import Counter
    hydrophobic = set('AILMFWYV')
    max_stretches = []
    cterm_hydrophobics = []
    
    for record in unique_sequences:
        seq = str(record.seq)
        
        # Max stretch
        max_stretch = 0
        current = 0
        for aa in seq:
            if aa in hydrophobic:
                current += 1
                max_stretch = max(max_stretch, current)
            else:
                current = 0
        max_stretches.append(max_stretch)
        
        # C-terminal
        if len(seq) >= 50:
            cterm = seq[-50:]
            cterm_hydrophobic = sum(1 for aa in cterm if aa in hydrophobic) / 50
        else:
            cterm_hydrophobic = 0
        cterm_hydrophobics.append(cterm_hydrophobic)
    
    print(f"  Mean max hydrophobic stretch: {sum(max_stretches)/len(max_stretches):.1f}")
    print(f"  Mean C-term hydrophobic: {sum(cterm_hydrophobics)/len(cterm_hydrophobics):.3f}")
    
    # Distribution of max stretches
    stretch_dist = Counter(max_stretches)
    print(f"\nMax hydrophobic stretch distribution:")
    for stretch in sorted(stretch_dist.keys()):
        count = stretch_dist[stretch]
        print(f"  {stretch:2d} aa: {count:4d} sequences ({100*count/len(unique_sequences):.1f}%)")
    
    return unique_sequences

if __name__ == "__main__":
    random.seed(42)  # For reproducibility
    create_final_training_set()
