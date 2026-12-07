#!/usr/bin/env python3
"""
Search for NDH-2 sequences with membrane-associated features
"""
from Bio import SeqIO
import pandas as pd

def analyze_membrane_features(sequence):
    """Analyze membrane features of a sequence."""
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
    
    # Check C-terminal region specifically
    if length >= 50:
        c_terminal = sequence[-50:]
        cterm_hydrophobic = sum(1 for aa in c_terminal if aa in hydrophobic) / 50
        cterm_max_stretch = 0
        current = 0
        for aa in c_terminal:
            if aa in hydrophobic:
                current += 1
                cterm_max_stretch = max(cterm_max_stretch, current)
            else:
                current = 0
    else:
        cterm_hydrophobic = 0
        cterm_max_stretch = 0
    
    return {
        'length': length,
        'hydrophobic_content': hydrophobic_content,
        'max_hydrophobic_stretch': max_stretch,
        'cterm_hydrophobic': cterm_hydrophobic,
        'cterm_max_stretch': cterm_max_stretch
    }

def find_membrane_ndh2(input_file):
    """Find NDH-2 sequences with membrane features."""
    
    membrane_candidates = []
    all_analyses = []
    
    print(f"Analyzing NDH-2 sequences in {input_file}...")
    
    for record in SeqIO.parse(input_file, "fasta"):
        seq = str(record.seq)
        
        # Only look at Type II NADH dehydrogenases
        if 'Type II' not in record.description and 'NAD(P)H-quinone' not in record.description:
            continue
        
        features = analyze_membrane_features(seq)
        features['sequence_id'] = record.id
        features['description'] = record.description
        all_analyses.append(features)
        
        # Look for membrane-associated features
        # More lenient criteria since most NDH-2 are soluble
        is_membrane_candidate = (
            features['max_hydrophobic_stretch'] >= 10 or
            features['cterm_max_stretch'] >= 8 or
            features['hydrophobic_content'] >= 0.50
        )
        
        if is_membrane_candidate:
            membrane_candidates.append({
                'record': record,
                'features': features
            })
    
    # Sort candidates by hydrophobic content
    membrane_candidates.sort(key=lambda x: x['features']['hydrophobic_content'], reverse=True)
    
    print(f"\nFound {len(membrane_candidates)} membrane-associated NDH-2 candidates")
    
    # Show top candidates
    print("\nTop 10 membrane-associated NDH-2 candidates:")
    print("=" * 100)
    for i, candidate in enumerate(membrane_candidates[:10]):
        record = candidate['record']
        features = candidate['features']
        print(f"\n{i+1}. {record.id}")
        print(f"   {record.description[:80]}...")
        print(f"   Length: {features['length']}")
        print(f"   Hydrophobic content: {features['hydrophobic_content']:.3f}")
        print(f"   Max hydrophobic stretch: {features['max_hydrophobic_stretch']}")
        print(f"   C-term hydrophobic: {features['cterm_hydrophobic']:.3f}")
        print(f"   C-term max stretch: {features['cterm_max_stretch']}")
        print(f"   Last 30 aa: {str(record.seq)[-30:]}")
    
    # Save all candidates
    if membrane_candidates:
        output_file = "membrane_ndh2_candidates.fasta"
        with open(output_file, "w") as f:
            for candidate in membrane_candidates:
                record = candidate['record']
                f.write(f">{record.id}\n")
                f.write(f"{str(record.seq)}\n")
        print(f"\nSaved {len(membrane_candidates)} candidates to {output_file}")
    
    # Save analysis
    df = pd.DataFrame(all_analyses)
    df.to_csv('ndh2_membrane_analysis.csv', index=False)
    
    return membrane_candidates

if __name__ == "__main__":
    input_file = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/ref_broad_bacteria_len350-800_dedup.fasta"
    candidates = find_membrane_ndh2(input_file)
