#!/usr/bin/env python3
"""
Analyze the original 7520 NDH-2 sequences to determine membrane-bound vs soluble distribution
"""
from Bio import SeqIO
import re

def analyze_hydrophobicity(seq):
    """Analyze hydrophobic properties of a protein sequence"""
    # Count hydrophobic residues
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    total_hydro = sum(1 for aa in seq if aa in hydrophobic)
    
    # Find longest hydrophobic stretch
    max_stretch = 0
    current_stretch = 0
    for aa in seq:
        if aa in hydrophobic:
            current_stretch += 1
            max_stretch = max(max_stretch, current_stretch)
        else:
            current_stretch = 0
    
    # Check C-terminal hydrophobicity (last 30 aa)
    if len(seq) > 30:
        c_term = seq[-30:]
        c_term_hydro = sum(1 for aa in c_term if aa in hydrophobic)
        c_term_percent = (c_term_hydro / 30) * 100
    else:
        c_term_percent = 0
    
    return {
        'total_hydrophobic': total_hydro,
        'hydrophobic_percent': (total_hydro / len(seq)) * 100 if seq else 0,
        'max_hydro_stretch': max_stretch,
        'c_term_hydrophobic_percent': c_term_percent
    }

def classify_membrane_association(analysis):
    """
    Classify protein as membrane-associated or soluble based on hydrophobicity
    Using criteria similar to what we used in broad_ndh2_search.py
    """
    # Criteria for membrane association:
    # 1. Max hydrophobic stretch >= 20 OR
    # 2. C-terminal hydrophobicity >= 60%
    if (analysis['max_hydro_stretch'] >= 20 or 
        analysis['c_term_hydrophobic_percent'] >= 60):
        return "membrane"
    else:
        return "soluble"

def main():
    # Read the filtered FASTA file (this should be the source of the 7520 sequences)
    fasta_file = "/resnick/groups/shapirolab/trao2/ndh2_design/reference_data_old/ndh2_filtered.fasta"
    
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    print(f"Total sequences in FASTA: {len(sequences)}")
    
    # Analyze each sequence
    membrane_count = 0
    soluble_count = 0
    analyses = []
    
    for i, record in enumerate(sequences):
        seq = str(record.seq)
        analysis = analyze_hydrophobicity(seq)
        classification = classify_membrane_association(analysis)
        
        if classification == "membrane":
            membrane_count += 1
        else:
            soluble_count += 1
        
        analyses.append({
            'id': record.id,
            'classification': classification,
            'analysis': analysis
        })
        
        if i < 5:  # Print first few examples
            print(f"\nExample {i+1}: {record.id}")
            print(f"  Length: {len(seq)}")
            print(f"  Classification: {classification}")
            print(f"  Max hydro stretch: {analysis['max_hydro_stretch']}")
            print(f"  C-term hydro %: {analysis['c_term_hydrophobic_percent']:.1f}%")
    
    # Print summary statistics
    total = membrane_count + soluble_count
    print(f"\n{'='*60}")
    print("SUMMARY OF ORIGINAL DATASET")
    print(f"{'='*60}")
    print(f"Total sequences analyzed: {total}")
    print(f"Membrane-associated: {membrane_count} ({membrane_count/total*100:.1f}%)")
    print(f"Soluble: {soluble_count} ({soluble_count/total*100:.1f}%)")
    
    # Compare with current dataset
    print(f"\n{'='*60}")
    print("COMPARISON WITH CURRENT DATASET")
    print(f"{'='*60}")
    print("Current dataset (ndh2_training_balanced.fasta):")
    print("  - 2,275 sequences")
    print("  - Target: ~60% membrane, ~40% soluble")
    print("\nOriginal dataset:")
    print(f"  - {total} sequences") 
    print(f"  - {membrane_count/total*100:.1f}% membrane, {soluble_count/total*100:.1f}% soluble")
    
    # Save detailed results
    with open("/resnick/groups/shapirolab/trao2/ndh2_design/original_dataset_analysis.txt", "w") as f:
        f.write("id,classification,max_hydro_stretch,c_term_hydro_percent\n")
        for a in analyses:
            f.write(f"{a['id']},{a['classification']},{a['analysis']['max_hydro_stretch']},{a['analysis']['c_term_hydrophobic_percent']:.1f}\n")
    
    print(f"\nDetailed analysis saved to: original_dataset_analysis.txt")

if __name__ == "__main__":
    main()
