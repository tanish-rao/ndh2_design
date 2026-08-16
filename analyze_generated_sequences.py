#!/usr/bin/env python3
"""
Analyze generated NDH-2 sequences for membrane-bound characteristics
"""
from Bio import SeqIO

def analyze_hydrophobicity(seq):
    """Analyze hydrophobic properties of a protein sequence"""
    # Hydrophobic residues
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    
    # Count hydrophobic residues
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
    Classify protein as membrane-associated or soluble
    Criteria: max hydrophobic stretch >= 20 OR C-terminal hydrophobicity >= 60%
    """
    if (analysis['max_hydro_stretch'] >= 20 or 
        analysis['c_term_hydrophobic_percent'] >= 60):
        return "membrane"
    else:
        return "soluble"

def main():
    # Read generated sequences
    generated_file = "ndh2_balanced_generated_proteins.fasta"
    
    print("=" * 70)
    print("Analysis of Generated NDH-2 Sequences")
    print("=" * 70)
    
    sequences = list(SeqIO.parse(generated_file, "fasta"))
    print(f"Total sequences: {len(sequences)}\n")
    
    # Analyze each sequence
    membrane_count = 0
    soluble_count = 0
    analyses = []
    
    for record in sequences:
        seq = str(record.seq)
        analysis = analyze_hydrophobicity(seq)
        classification = classify_membrane_association(analysis)
        
        if classification == "membrane":
            membrane_count += 1
        else:
            soluble_count += 1
        
        analyses.append({
            'id': record.id,
            'length': len(seq),
            'classification': classification,
            'max_hydro_stretch': analysis['max_hydro_stretch'],
            'c_term_hydro_percent': analysis['c_term_hydrophobic_percent'],
            'total_hydro_percent': analysis['hydrophobic_percent']
        })
    
    # Print summary statistics
    total = len(sequences)
    print("=" * 70)
    print("CLASSIFICATION SUMMARY")
    print("=" * 70)
    print(f"Membrane-associated: {membrane_count} ({membrane_count/total*100:.1f}%)")
    print(f"Soluble: {soluble_count} ({soluble_count/total*100:.1f}%)")
    
    # Compare with training data
    print("\n" + "=" * 70)
    print("COMPARISON WITH TRAINING DATA")
    print("=" * 70)
    print("Training dataset (balanced):")
    print("  - 60% membrane-bound target")
    print("  - 40% soluble target")
    print("\nGenerated sequences:")
    print(f"  - {membrane_count/total*100:.1f}% membrane-bound")
    print(f"  - {soluble_count/total*100:.1f}% soluble")
    
    # Statistics on hydrophobic properties
    membrane_seqs = [a for a in analyses if a['classification'] == 'membrane']
    soluble_seqs = [a for a in analyses if a['classification'] == 'soluble']
    
    print("\n" + "=" * 70)
    print("HYDROPHOBIC PROPERTIES")
    print("=" * 70)
    
    if membrane_seqs:
        max_stretches = [a['max_hydro_stretch'] for a in membrane_seqs]
        c_term_hydros = [a['c_term_hydro_percent'] for a in membrane_seqs]
        print(f"\nMembrane-associated sequences ({len(membrane_seqs)}):")
        print(f"  Max hydrophobic stretch: {min(max_stretches)}-{max(max_stretches)} (avg: {sum(max_stretches)/len(max_stretches):.1f})")
        print(f"  C-term hydrophobicity: {min(c_term_hydros):.1f}-{max(c_term_hydros):.1f}% (avg: {sum(c_term_hydros)/len(c_term_hydros):.1f}%)")
    
    if soluble_seqs:
        max_stretches = [a['max_hydro_stretch'] for a in soluble_seqs]
        c_term_hydros = [a['c_term_hydro_percent'] for a in soluble_seqs]
        print(f"\nSoluble sequences ({len(soluble_seqs)}):")
        print(f"  Max hydrophobic stretch: {min(max_stretches)}-{max(max_stretches)} (avg: {sum(max_stretches)/len(max_stretches):.1f})")
        print(f"  C-term hydrophobicity: {min(c_term_hydros):.1f}-{max(c_term_hydros):.1f}% (avg: {sum(c_term_hydros)/len(c_term_hydros):.1f}%)")
    
    # Show some examples
    print("\n" + "=" * 70)
    print("EXAMPLE SEQUENCES")
    print("=" * 70)
    
    print("\nMembrane-associated examples (first 5):")
    for i, a in enumerate(membrane_seqs[:5]):
        print(f"  {a['id']}: length={a['length']}, max_hydro_stretch={a['max_hydro_stretch']}, c_term_hydro={a['c_term_hydro_percent']:.1f}%")
    
    print("\nSoluble examples (first 5):")
    for i, a in enumerate(soluble_seqs[:5]):
        print(f"  {a['id']}: length={a['length']}, max_hydro_stretch={a['max_hydro_stretch']}, c_term_hydro={a['c_term_hydro_percent']:.1f}%")
    
    # Save detailed results
    output_file = "generated_sequences_analysis.csv"
    with open(output_file, "w") as f:
        f.write("id,length,classification,max_hydro_stretch,c_term_hydro_percent,total_hydro_percent\n")
        for a in analyses:
            f.write(f"{a['id']},{a['length']},{a['classification']},{a['max_hydro_stretch']},{a['c_term_hydro_percent']:.1f},{a['total_hydro_percent']:.1f}\n")
    
    print(f"\n✓ Detailed analysis saved to {output_file}")
    
    # Separate sequences by classification
    membrane_fasta = "ndh2_generated_membrane.fasta"
    soluble_fasta = "ndh2_generated_soluble.fasta"
    
    membrane_records = [sequences[i] for i, a in enumerate(analyses) if a['classification'] == 'membrane']
    soluble_records = [sequences[i] for i, a in enumerate(analyses) if a['classification'] == 'soluble']
    
    SeqIO.write(membrane_records, membrane_fasta, "fasta")
    SeqIO.write(soluble_records, soluble_fasta, "fasta")
    
    print(f"✓ Membrane sequences saved to {membrane_fasta}")
    print(f"✓ Soluble sequences saved to {soluble_fasta}")

if __name__ == "__main__":
    main()
