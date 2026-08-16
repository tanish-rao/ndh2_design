#!/usr/bin/env python3
"""
Extract membrane-bound NDH-2 sequences from existing datasets
Filter for sequences with transmembrane regions typical of membrane-associated NDH-2
"""
from Bio import SeqIO
import pandas as pd
from pathlib import Path

def has_tm_region(sequence, min_length=15, min_hydrophobic_fraction=0.7):
    """Check if sequence has a transmembrane region."""
    hydrophobic = set('AILMFWYV')
    
    # Check for hydrophobic stretches
    max_stretch = 0
    current_stretch = 0
    
    for aa in sequence:
        if aa in hydrophobic:
            current_stretch += 1
            max_stretch = max(max_stretch, current_stretch)
        else:
            current_stretch = 0
    
    # Also check overall hydrophobic content
    hydrophobic_content = sum(1 for aa in sequence if aa in hydrophobic) / len(sequence)
    
    return max_stretch >= min_length or hydrophobic_content >= 0.45

def has_cterminal_tm(sequence, last_n_aa=80, min_length=15):
    """Check for C-terminal transmembrane region."""
    if len(sequence) < last_n_aa:
        return False
    
    c_terminal = sequence[-last_n_aa:]
    hydrophobic = set('AILMFWYV')
    
    max_stretch = 0
    current_stretch = 0
    
    for aa in c_terminal:
        if aa in hydrophobic:
            current_stretch += 1
            max_stretch = max(max_stretch, current_stretch)
        else:
            current_stretch = 0
    
    return max_stretch >= min_length

def analyze_sequence_features(sequence):
    """Analyze various features of a sequence."""
    hydrophobic = set('AILMFWYV')
    length = len(sequence)
    
    # Overall hydrophobic content
    hydrophobic_content = sum(1 for aa in sequence if aa in hydrophobic) / length
    
    # Longest hydrophobic stretch
    max_stretch = 0
    current_stretch = 0
    for aa in sequence:
        if aa in hydrophobic:
            current_stretch += 1
            max_stretch = max(max_stretch, current_stretch)
        else:
            current_stretch = 0
    
    # C-terminal features
    has_cterm = has_cterminal_tm(sequence)
    
    return {
        'length': length,
        'hydrophobic_content': hydrophobic_content,
        'max_hydrophobic_stretch': max_stretch,
        'has_cterminal_tm': has_cterm
    }

def extract_membrane_ndh2(input_files, output_file, min_length=350, max_length=800):
    """Extract membrane-bound NDH-2 sequences from input files."""
    
    membrane_sequences = []
    all_analyses = []
    
    for input_file in input_files:
        print(f"\nProcessing {input_file}...")
        sequences = list(SeqIO.parse(input_file, "fasta"))
        print(f"  Found {len(sequences)} sequences")
        
        for record in sequences:
            seq = str(record.seq)
            
            # Length filter
            if not (min_length <= len(seq) <= max_length):
                continue
            
            # Analyze features
            features = analyze_sequence_features(seq)
            features['sequence_id'] = record.id
            all_analyses.append(features)
            
            # Check for membrane features
            # Criteria for membrane-associated NDH-2:
            # 1. Has significant hydrophobic content (>= 40%)
            # 2. Has long hydrophobic stretch (>= 12 aa)
            # 3. Preferably has C-terminal TM region
            
            is_membrane = (
                features['hydrophobic_content'] >= 0.40 and
                features['max_hydrophobic_stretch'] >= 12
            )
            
            if is_membrane:
                membrane_sequences.append(record)
    
    # Save membrane sequences
    SeqIO.write(membrane_sequences, output_file, "fasta")
    
    # Save analysis
    analysis_df = pd.DataFrame(all_analyses)
    analysis_df.to_csv('membrane_ndh2_analysis.csv', index=False)
    
    # Report results
    print(f"\n=== Extraction Results ===")
    print(f"Total sequences analyzed: {len(all_analyses)}")
    print(f"Membrane-bound sequences extracted: {len(membrane_sequences)}")
    print(f"Percentage: {100*len(membrane_sequences)/len(all_analyses):.1f}%")
    
    # Statistics
    membrane_ids = {r.id for r in membrane_sequences}
    membrane_df = analysis_df[analysis_df['sequence_id'].isin(membrane_ids)]
    
    print(f"\nAll sequences statistics:")
    print(f"  Mean length: {analysis_df['length'].mean():.1f}")
    print(f"  Mean hydrophobic content: {analysis_df['hydrophobic_content'].mean():.3f}")
    print(f"  Mean max hydrophobic stretch: {analysis_df['max_hydrophobic_stretch'].mean():.1f}")
    print(f"  Sequences with C-terminal TM: {analysis_df['has_cterminal_tm'].sum()} ({100*analysis_df['has_cterminal_tm'].sum()/len(analysis_df):.1f}%)")
    
    print(f"\nMembrane sequences statistics:")
    print(f"  Mean length: {membrane_df['length'].mean():.1f}")
    print(f"  Mean hydrophobic content: {membrane_df['hydrophobic_content'].mean():.3f}")
    print(f"  Mean max hydrophobic stretch: {membrane_df['max_hydrophobic_stretch'].mean():.1f}")
    print(f"  Sequences with C-terminal TM: {membrane_df['has_cterminal_tm'].sum()} ({100*membrane_df['has_cterminal_tm'].sum()/len(membrane_df):.1f}%)")
    
    print(f"\nOutput saved to: {output_file}")
    
    return membrane_sequences

if __name__ == "__main__":
    # Input files to process
    input_files = [
        "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/ref_close_firmicutes_len350-800_dedup.fasta",
        "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/ref_broad_bacteria_len350-800_dedup.fasta",
        "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/seed_Lplantarum_ndh2.fasta"
    ]
    
    output_file = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/membrane_bound_ndh2.fasta"
    
    membrane_sequences = extract_membrane_ndh2(input_files, output_file)
    
    print(f"\nExtracted {len(membrane_sequences)} membrane-bound NDH-2 sequences")
