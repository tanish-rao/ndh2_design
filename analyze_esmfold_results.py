#!/usr/bin/env python3
"""
Analyze ESMFold PDB files to assess quality distribution
"""
import os
import glob
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt

def extract_plddt_from_pdb(pdb_file):
    """Extract mean pLDDT from a PDB file."""
    plddt_scores = []
    sequence_length = 0
    
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith('ATOM'):
                # B-factor column contains pLDDT score
                try:
                    bfactor = float(line[60:66].strip())
                    if bfactor > 0:
                        plddt_scores.append(bfactor)
                        sequence_length = max(sequence_length, int(line[22:26].strip()))
                except:
                    continue
    
    if plddt_scores:
        return {
            'mean_plddt': np.mean(plddt_scores),
            'min_plddt': np.min(plddt_scores),
            'max_plddt': np.max(plddt_scores),
            'std_plddt': np.std(plddt_scores),
            'length': sequence_length,
            'num_atoms': len(plddt_scores)
        }
    else:
        return None

def analyze_pdb_quality(output_dir):
    """Analyze all PDB files in the output directory."""
    pdb_files = glob.glob(os.path.join(output_dir, "*.pdb"))
    
    results = []
    print(f"Found {len(pdb_files)} PDB files to analyze...")
    
    for i, pdb_file in enumerate(pdb_files):
        if i % 100 == 0:
            print(f"  Analyzing {i+1}/{len(pdb_files)}...")
        
        seq_id = os.path.basename(pdb_file).replace('.pdb', '')
        quality = extract_plddt_from_pdb(pdb_file)
        
        if quality:
            results.append({
                'sequence_id': seq_id,
                **quality
            })
    
    df = pd.DataFrame(results)
    
    # Summary statistics
    print("\n=== ESMFold Quality Analysis ===")
    print(f"Total sequences analyzed: {len(df)}")
    print(f"\npLDDT Statistics:")
    print(f"  Mean: {df['mean_plddt'].mean():.1f}")
    print(f"  Std:  {df['mean_plddt'].std():.1f}")
    print(f"  Min:  {df['mean_plddt'].min():.1f}")
    print(f"  Max:  {df['mean_plddt'].max():.1f}")
    print(f"  Median: {df['mean_plddt'].median():.1f}")
    
    # Quality categories
    high_quality = (df['mean_plddt'] >= 90).sum()
    good_quality = ((df['mean_plddt'] >= 70) & (df['mean_plddt'] < 90)).sum()
    moderate_quality = ((df['mean_plddt'] >= 50) & (df['mean_plddt'] < 70)).sum()
    low_quality = (df['mean_plddt'] < 50).sum()
    
    print(f"\nQuality Distribution:")
    print(f"  High quality (pLDDT ≥ 90): {high_quality} ({100*high_quality/len(df):.1f}%)")
    print(f"  Good quality (70-90):     {good_quality} ({100*good_quality/len(df):.1f}%)")
    print(f"  Moderate (50-70):        {moderate_quality} ({100*moderate_quality/len(df):.1f}%)")
    print(f"  Low quality (< 50):       {low_quality} ({100*low_quality/len(df):.1f}%)")
    
    # Length vs pLDDT correlation
    correlation = df['length'].corr(df['mean_plddt'])
    print(f"\nLength vs pLDDT correlation: {correlation:.3f}")
    
    # Save detailed results
    df.to_csv('pipeline_results/esmfold_quality_analysis.csv', index=False)
    print(f"\nDetailed results saved to: pipeline_results/esmfold_quality_analysis.csv")
    
    # Show examples of best and worst structures
    best_structures = df.nlargest(5, 'mean_plddt')
    worst_structures = df.nsmallest(5, 'mean_plddt')
    
    print(f"\nTop 5 structures by pLDDT:")
    for _, row in best_structures.iterrows():
        print(f"  {row['sequence_id']}: pLDDT={row['mean_plddt']:.1f}, length={row['length']}")
    
    print(f"\nBottom 5 structures by pLDDT:")
    for _, row in worst_structures.iterrows():
        print(f"  {row['sequence_id']}: pLDDT={row['mean_plddt']:.1f}, length={row['length']}")
    
    return df

if __name__ == "__main__":
    output_dir = "pipeline_results/esmfold_full_output"
    df = analyze_pdb_quality(output_dir)
