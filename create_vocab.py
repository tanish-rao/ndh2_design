#!/usr/bin/env python3
"""
Create vocabulary file from training data
"""

def main():
    # Read all codons from training data
    codons = set()
    
    print("Reading training data...")
    with open("ndh2_balanced_for_genslm.txt", "r") as f:
        for line in f:
            for codon in line.strip().split():
                if len(codon) == 3:
                    codons.add(codon)
    
    print(f"Found {len(codons)} unique codons")
    
    # Add all 64 possible codons
    all_codons = []
    bases = ['A', 'T', 'G', 'C']
    for b1 in bases:
        for b2 in bases:
            for b3 in bases:
                codon = b1 + b2 + b3
                all_codons.append(codon)
    
    # Sort: start with codons from training, then add missing ones
    training_codons = [c for c in all_codons if c in codons]
    missing_codons = [c for c in all_codons if c not in codons]
    
    final_vocab = training_codons + missing_codons
    
    print(f"Training codons: {len(training_codons)}")
    print(f"Missing codons: {len(missing_codons)}")
    print(f"Total vocabulary: {len(final_vocab)}")
    
    # Save vocabulary
    with open("ndh2_balanced_vocabulary.txt", "w") as f:
        for codon in final_vocab:
            f.write(codon + "\n")
    
    print("✓ Saved vocabulary to ndh2_balanced_vocabulary.txt")
    
    # Show first few
    print("\nFirst 20 codons in vocabulary:")
    for i, codon in enumerate(final_vocab[:20]):
        print(f"  {i+1:2d}. {codon}")

if __name__ == "__main__":
    main()
