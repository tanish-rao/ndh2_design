#!/usr/bin/env python3
"""
Create a training set for membrane-associated NDH-2 sequences
"""
from Bio import SeqIO
from pathlib import Path

def create_membrane_ndh2_training():
    """Create training set with membrane-associated NDH-2 sequences."""
    
    # Start with the L. plantarum seed
    sequences = []
    
    # Add L. plantarum NDH-2
    for record in SeqIO.parse("/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/seed_Lplantarum_ndh2.fasta", "fasta"):
        sequences.append(record)
        print(f"Added: {record.id}")
    
    # Add Lactobacillus NDH-2 with membrane features
    count = 0
    for record in SeqIO.parse("lactobacillus_simple_ndh2.fasta", "fasta"):
        seq = str(record.seq)
        hydrophobic = set('AILMFWYV')
        
        # Calculate max hydrophobic stretch
        max_stretch = 0
        current = 0
        for aa in seq:
            if aa in hydrophobic:
                current += 1
                max_stretch = max(max_stretch, current)
            else:
                current = 0
        
        # Check C-terminal hydrophobic content
        if len(seq) >= 50:
            cterm = seq[-50:]
            cterm_hydrophobic = sum(1 for aa in cterm if aa in hydrophobic) / 50
        else:
            cterm_hydrophobic = 0
        
        # Include if has membrane features
        if max_stretch >= 10 or cterm_hydrophobic >= 0.5:
            sequences.append(record)
            count += 1
            print(f"Added: {record.id} (max stretch: {max_stretch}, c-term: {cterm_hydrophobic:.2f})")
    
    # Add Listeria NDH-2 sequences
    for record in SeqIO.parse("lactobacillus_ndh2.fasta", "fasta"):
        if count >= 30:  # Limit total
            break
        seq = str(record.seq)
        hydrophobic = set('AILMFWYV')
        
        # Check C-terminal
        if len(seq) >= 50:
            cterm = seq[-50:]
            cterm_hydrophobic = sum(1 for aa in cterm if aa in hydrophobic) / 50
        else:
            cterm_hydrophobic = 0
        
        if cterm_hydrophobic >= 0.5:
            sequences.append(record)
            count += 1
            print(f"Added: {record.id} (Listeria, c-term: {cterm_hydrophobic:.2f})")
    
    # Save the training set
    output_file = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/membrane_ndh2_training_set.fasta"
    SeqIO.write(sequences, output_file, "fasta")
    
    print(f"\nCreated training set with {len(sequences)} sequences")
    print(f"Saved to: {output_file}")
    
    # Verify the sequences
    print("\nSequence verification:")
    for record in sequences[:5]:
        seq = str(record.seq)
        hydrophobic = set('AILMFWYV')
        max_stretch = 0
        current = 0
        for aa in seq:
            if aa in hydrophobic:
                current += 1
                max_stretch = max(max_stretch, current)
            else:
                current = 0
        
        hydrophobic_content = sum(1 for aa in seq if aa in hydrophobic) / len(seq)
        print(f"{record.id}: length={len(seq)}, hydrophobic={hydrophobic_content:.3f}, max_stretch={max_stretch}")

if __name__ == "__main__":
    create_membrane_ndh2_training()
