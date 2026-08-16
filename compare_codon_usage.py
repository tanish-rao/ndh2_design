#!/usr/bin/env python3
"""
Compare codon usage between real DNA sequences and back-translated sequences
"""
from Bio import SeqIO
import json

def analyze_codon_usage(dna_sequences, max_codons_per_seq=1000):
    """Analyze codon usage in DNA sequences"""
    codon_counts = {}
    total_codons = 0
    
    for seq_id, dna_seq in dna_sequences.items():
        # Analyze first part of sequence (avoid including entire genomes)
        max_len = min(len(dna_seq), max_codons_per_seq * 3)
        for i in range(0, max_len, 3):
            codon = dna_seq[i:i+3]
            if len(codon) == 3:
                codon_counts[codon] = codon_counts.get(codon, 0) + 1
                total_codons += 1
    
    return codon_counts, total_codons

def load_backtranslated_sequences():
    """Load the back-translated sequences used for training"""
    codon_counts = {}
    total_codons = 0
    
    try:
        with open("ndh2_balanced_for_genslm.txt", "r") as f:
            for line in f:
                codons = line.strip().split()
                for codon in codons:
                    if len(codon) == 3:
                        codon_counts[codon] = codon_counts.get(codon, 0) + 1
                        total_codons += 1
    except FileNotFoundError:
        print("Warning: ndh2_balanced_for_genslm.txt not found")
        return {}, 0
    
    return codon_counts, total_codons

def load_real_dna_sequences():
    """Load real DNA sequences"""
    dna_sequences = {}
    
    for record in SeqIO.parse("ndh2_sample_real_dna.fasta", "fasta"):
        # Extract UniProt ID from header
        header = record.description
        if '|' in header:
            uniprot_id = header.split('|')[1]
        else:
            uniprot_id = header.split()[0].replace('>', '')
        
        dna_sequences[uniprot_id] = str(record.seq)
    
    return dna_sequences

def main():
    print("=" * 70)
    print("Codon Usage Comparison: Real DNA vs Back-translated")
    print("=" * 70)
    
    # Load real DNA sequences
    print("Loading real DNA sequences...")
    real_dna = load_real_dna_sequences()
    print(f"Loaded {len(real_dna)} real DNA sequences")
    
    # Analyze real DNA codon usage
    real_codons, real_total = analyze_codon_usage(real_dna)
    print(f"Analyzed {real_total} codons from real DNA")
    
    # Load back-translated sequences
    print("\nLoading back-translated sequences...")
    back_codons, back_total = load_backtranslated_sequences()
    print(f"Analyzed {back_total} codons from back-translated sequences")
    
    # Compare codon usage
    print("\n" + "=" * 70)
    print("TOP 20 CODONS - REAL DNA")
    print("=" * 70)
    real_sorted = sorted(real_codons.items(), key=lambda x: x[1], reverse=True)
    for i, (codon, count) in enumerate(real_sorted[:20]):
        print(f"{i+1:2d}. {codon}: {count:4d} ({count/real_total*100:5.1f}%)")
    
    print("\n" + "=" * 70)
    print("TOP 20 CODONS - BACK-TRANSLATED")
    print("=" * 70)
    back_sorted = sorted(back_codons.items(), key=lambda x: x[1], reverse=True)
    for i, (codon, count) in enumerate(back_sorted[:20]):
        print(f"{i+1:2d}. {codon}: {count:4d} ({count/back_total*100:5.1f}%)")
    
    # Calculate differences
    print("\n" + "=" * 70)
    print("CODON USAGE DIFFERENCES")
    print("=" * 70)
    
    # Get all unique codons
    all_codons = set(real_codons.keys()).union(set(back_codons.keys()))
    
    differences = []
    for codon in all_codons:
        real_pct = real_codons.get(codon, 0) / real_total * 100
        back_pct = back_codons.get(codon, 0) / back_total * 100
        diff = back_pct - real_pct
        if abs(diff) > 0.5:  # Only show differences > 0.5%
            differences.append((codon, real_pct, back_pct, diff))
    
    differences.sort(key=lambda x: abs(x[3]), reverse=True)
    
    print("Codons with largest usage differences (>0.5%):")
    for codon, real_pct, back_pct, diff in differences[:15]:
        direction = "↑" if diff > 0 else "↓"
        print(f"  {codon}: Real={real_pct:4.1f}%, Back={back_pct:4.1f}% {direction} ({abs(diff):4.1f}% diff)")
    
    # Amino acid analysis
    print("\n" + "=" * 70)
    print("AMINO ACID USAGE COMPARISON")
    print("=" * 70)
    
    # Standard genetic code
    genetic_code = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
    }
    
    # Calculate amino acid usage
    real_aa = {}
    back_aa = {}
    
    for codon, count in real_codons.items():
        aa = genetic_code.get(codon, 'X')
        real_aa[aa] = real_aa.get(aa, 0) + count
    
    for codon, count in back_codons.items():
        aa = genetic_code.get(codon, 'X')
        back_aa[aa] = back_aa.get(aa, 0) + count
    
    print("Amino acid usage (%):")
    for aa in sorted(set(real_aa.keys()).union(set(back_aa.keys()))):
        if aa != '*':  # Skip stop codons
            real_pct = real_aa.get(aa, 0) / real_total * 100
            back_pct = back_aa.get(aa, 0) / back_total * 100
            diff = back_pct - real_pct
            if abs(diff) > 0.5:
                direction = "↑" if diff > 0 else "↓"
                print(f"  {aa}: Real={real_pct:4.1f}%, Back={back_pct:4.1f}% {direction} ({abs(diff):4.1f}% diff)")
    
    # Summary
    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"Real DNA sequences: {len(real_dna)}")
    print(f"Codons analyzed (real): {real_total:,}")
    print(f"Codons analyzed (back-translated): {back_total:,}")
    
    if differences:
        max_diff = max(abs(d[3]) for d in differences)
        print(f"Maximum codon usage difference: {max_diff:.1f}%")
        
        if max_diff > 2.0:
            print("⚠️  Significant codon usage differences detected!")
            print("   Consider using real DNA sequences for training")
        elif max_diff > 1.0:
            print("⚡ Moderate codon usage differences")
            print("   Back-translation is acceptable but could be improved")
        else:
            print("✅ Codon usage is similar")
            print("   Back-translation is reasonable")
    
    print("\nRecommendation:")
    if max_diff > 2.0:
        print("- Fetch more real DNA sequences and retrain the model")
    elif max_diff > 1.0:
        print("- Current model is acceptable, but real DNA would be better")
    else:
        print("- Continue with current back-translated approach")

if __name__ == "__main__":
    main()
