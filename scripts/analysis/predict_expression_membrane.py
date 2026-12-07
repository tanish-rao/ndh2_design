#!/usr/bin/env python3
"""
In-silico predictions for expression and membrane insertion
"""
from Bio import SeqIO
import sys

def calculate_hydrophobicity(sequence):
    """Calculate overall hydrophobicity"""
    hydrophobic = set('AILMFWYV')
    count = sum(1 for aa in sequence if aa in hydrophobic)
    return count / len(sequence) * 100

def predict_tm_helices_simple(sequence):
    """Simple TM helix prediction (hydrophobic stretches)"""
    hydrophobic = set('AILMFWYV')
    tm_helices = []
    
    i = 0
    while i < len(sequence):
        if sequence[i] in hydrophobic:
            start = i
            hydro_count = 0
            total_count = 0
            
            while i < len(sequence) and total_count < 30:
                if sequence[i] in hydrophobic:
                    hydro_count += 1
                total_count += 1
                i += 1
                
                if 15 <= total_count <= 25 and hydro_count / total_count >= 0.6:
                    tm_helices.append((start + 1, i))
                    break
                elif total_count > 25:
                    break
        else:
            i += 1
    
    return tm_helices

def predict_solubility(sequence):
    """Simple solubility prediction based on charge and hydrophobicity"""
    positive = sum(1 for aa in sequence if aa in 'KRH')
    negative = sum(1 for aa in sequence if aa in 'DE')
    hydrophobic = calculate_hydrophobicity(sequence)
    
    # Net charge
    net_charge = positive - negative
    
    # Simple heuristic
    if hydrophobic > 45:
        solubility = "Low (membrane protein)"
    elif net_charge > 5 or net_charge < -5:
        solubility = "Low (high net charge)"
    else:
        solubility = "Moderate"
    
    return solubility, net_charge, hydrophobic

# Load AI sequences
print("=" * 70)
print("IN-SILICO PREDICTIONS FOR EXPRESSION AND MEMBRANE INSERTION")
print("=" * 70)

ai_sequences = {
    'ndh2_10k_generated_1023': None,
    'ndh2_10k_generated_5506': None,
    'ndh2_10k_generated_2405': None
}

for record in SeqIO.parse("pipeline_results/tier6_docking.fasta", "fasta"):
    if record.id in ai_sequences:
        ai_sequences[record.id] = str(record.seq)

# Load parent
parent_seq = None
for record in SeqIO.parse("parent_enzyme.fasta", "fasta"):
    parent_seq = str(record.seq)

print("\n" + "=" * 70)
print("PREDICTIONS")
print("=" * 70)

for seq_id, sequence in ai_sequences.items():
    if sequence is None:
        continue
    
    print(f"\n{seq_id}:")
    print(f"  Length: {len(sequence)} aa")
    
    # TM helices
    tm_helices = predict_tm_helices_simple(sequence)
    print(f"  Predicted TM helices: {len(tm_helices)}")
    for i, (start, end) in enumerate(tm_helices, 1):
        print(f"    TM{i}: {start}-{end} ({end-start+1} aa)")
    
    # Solubility
    solubility, charge, hydro = predict_solubility(sequence)
    print(f"  Hydrophobicity: {hydro:.1f}%")
    print(f"  Net charge: {charge}")
    print(f"  Predicted solubility: {solubility}")

print(f"\n{'=' * 70}")
print("PARENT ENZYME (for comparison)")
print(f"{'=' * 70}")
print(f"\nparent_ndh2_lactobacillus:")
print(f"  Length: {len(parent_seq)} aa")

tm_helices = predict_tm_helices_simple(parent_seq)
print(f"  Predicted TM helices: {len(tm_helices)}")
for i, (start, end) in enumerate(tm_helices, 1):
    print(f"    TM{i}: {start}-{end} ({end-start+1} aa)")

solubility, charge, hydro = predict_solubility(parent_seq)
print(f"  Hydrophobicity: {hydro:.1f}%")
print(f"  Net charge: {charge}")
print(f"  Predicted solubility: {solubility}")

print(f"\n{'=' * 70}")
print("PREDICTIONS COMPLETE")
print(f"{'=' * 70}")
print("\nNOTE: These are simple predictions. For more accurate results:")
print("  - Use DeepTMHMM (https://biolib.com/deeptmhmm/deeptmhmm)")
print("  - Use Protein-Sol (https://protein-sol.manchester.ac.uk/)")
print("  - Use OPM database (https://opm.phar.umich.edu/)")
