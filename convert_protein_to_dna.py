#!/usr/bin/env python3
"""
Convert protein sequences to DNA using standard bacterial codon usage
"""
from Bio import SeqIO
import random

# Standard bacterial codon usage (optimized for E. coli / Gram-positive bacteria)
# Using most frequent codons for each amino acid
CODON_TABLE = {
    'A': 'GCT',  # Alanine
    'R': 'CGT',  # Arginine  
    'N': 'AAT',  # Asparagine
    'D': 'GAT',  # Aspartic acid
    'C': 'TGT',  # Cysteine
    'Q': 'CAA',  # Glutamine
    'E': 'GAA',  # Glutamic acid
    'G': 'GGT',  # Glycine
    'H': 'CAT',  # Histidine
    'I': 'ATT',  # Isoleucine
    'L': 'CTG',  # Leucine
    'K': 'AAA',  # Lysine
    'M': 'ATG',  # Methionine (Start)
    'F': 'TTT',  # Phenylalanine
    'P': 'CCT',  # Proline
    'S': 'AGC',  # Serine
    'T': 'ACT',  # Threonine
    'W': 'TGG',  # Tryptophan
    'Y': 'TAT',  # Tyrosine
    'V': 'GTT',  # Valine
    '*': 'TGA',  # Stop codon
}

# Alternative codons for variety (20% chance to use)
ALTERNATIVE_CODONS = {
    'A': ['GCC', 'GCG', 'GCA'],
    'R': ['CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
    'N': ['AAC'],
    'D': ['GAC'],
    'C': ['TGC'],
    'Q': ['CAG'],
    'E': ['GAG'],
    'G': ['GGC', 'GGA', 'GGG'],
    'H': ['CAC'],
    'I': ['ATC', 'ATA'],
    'L': ['CTT', 'CTC', 'CTA', 'TTA', 'TTG'],
    'K': ['AAG'],
    'F': ['TTC'],
    'P': ['CCA', 'CCG', 'CCU'],
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT'],
    'T': ['ACC', 'ACA', 'ACG'],
    'Y': ['TAC'],
    'V': ['GTC', 'GTG', 'GTA'],
    '*': ['TAA', 'TAG'],
}

def protein_to_dna(protein_seq, variety=0.2):
    """Convert protein sequence to DNA with codon variety."""
    dna_seq = []
    
    for aa in protein_seq:
        if aa not in CODON_TABLE:
            # Handle unknown amino acids
            if aa == 'U':  # Selenocysteine - use cysteine codon
                aa = 'C'
            elif aa == 'O':  # Pyrrolysine - use lysine codon
                aa = 'K'
            elif aa == 'B':  # Asparagine/Aspartic acid - use asparagine
                aa = 'N'
            elif aa == 'Z':  # Glutamine/Glutamic acid - use glutamine
                aa = 'Q'
            elif aa == 'J':  # Leucine/Isoleucine - use leucine
                aa = 'L'
            elif aa == 'X':  # Unknown - use alanine
                aa = 'A'
            else:
                continue  # Skip invalid characters
        
        # Use alternative codon sometimes for variety
        if random.random() < variety and aa in ALTERNATIVE_CODONS:
            codon = random.choice(ALTERNATIVE_CODONS[aa])
        else:
            codon = CODON_TABLE[aa]
        
        dna_seq.append(codon)
    
    return ''.join(dna_seq)

def convert_protein_fasta_to_dna(input_fasta, output_fasta, output_txt):
    """Convert protein FASTA to DNA FASTA and GenSLM training format."""
    
    protein_sequences = list(SeqIO.parse(input_fasta, "fasta"))
    print(f"Converting {len(protein_sequences)} protein sequences to DNA...")
    
    # Write DNA FASTA
    with open(output_fasta, "w") as f_fasta, open(output_txt, "w") as f_txt:
        for i, record in enumerate(protein_sequences):
            if i % 100 == 0:
                print(f"  Processed {i}/{len(protein_sequences)}...")
            
            protein_seq = str(record.seq).upper()
            
            # Convert to DNA
            dna_seq = protein_to_dna(protein_seq)
            
            # Write to FASTA
            f_fasta.write(f">{record.id}\n")
            f_fasta.write(f"{dna_seq}\n")
            
            # Write to GenSLM format (space-separated codons)
            codons = [dna_seq[i:i+3] for i in range(0, len(dna_seq), 3)]
            f_txt.write(" ".join(codons) + "\n")
    
    print(f"Conversion complete!")
    print(f"  DNA FASTA: {output_fasta}")
    print(f"  Training text: {output_txt}")

def main():
    """Convert the membrane NDH-2 training set to DNA."""
    
    input_fasta = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/final_membrane_ndh2_training.fasta"
    output_fasta = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/membrane_ndh2_dna.fasta"
    output_txt = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/membrane_ndh2_train.txt"
    
    # Set seed for reproducibility
    random.seed(42)
    
    convert_protein_fasta_to_dna(input_fasta, output_fasta, output_txt)

if __name__ == "__main__":
    main()
