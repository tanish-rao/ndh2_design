#!/usr/bin/env python3
"""
Create Tier 3 filtered dataset based on ESMFold pLDDT scores
"""
import pandas as pd
from Bio import SeqIO
from pathlib import Path
import shutil

def create_tier3_filtered():
    # Load the quality analysis
    df = pd.read_csv('pipeline_results/esmfold_quality_analysis.csv')
    
    # Filter by pLDDT ≥ 70 (good structural confidence)
    high_quality_seqs = df[df['mean_plddt'] >= 70]
    
    print(f"=== Tier 3 Filtering Results ===")
    print(f"Total sequences analyzed: {len(df)}")
    print(f"Sequences with pLDDT ≥ 70: {len(high_quality_seqs)} ({100*len(high_quality_seqs)/len(df):.1f}%)")
    print(f"Sequences filtered out: {len(df) - len(high_quality_seqs)} ({100*(len(df) - len(high_quality_seqs))/len(df):.1f}%)")
    
    # Get the sequence IDs that passed
    passed_ids = set(high_quality_seqs['sequence_id'])
    
    # Filter the original FASTA file
    passed_records = []
    failed_records = []
    
    for record in SeqIO.parse('pipeline_results/tier2_blast.fasta', 'fasta'):
        if record.id in passed_ids:
            passed_records.append(record)
        else:
            failed_records.append(record)
    
    # Write the filtered FASTA
    SeqIO.write(passed_records, 'pipeline_results/tier3_esmfold.fasta', 'fasta')
    SeqIO.write(failed_records, 'pipeline_results/tier3_esmfold_failed.fasta', 'fasta')
    
    print(f"\nOutput files:")
    print(f"  - tier3_esmfold.fasta: {len(passed_records)} sequences (passed)")
    print(f"  - tier3_esmfold_failed.fasta: {len(failed_records)} sequences (failed)")
    
    # Copy high-quality PDB files to a separate directory
    high_quality_dir = Path('pipeline_results/tier3_esmfold_pdbs')
    high_quality_dir.mkdir(exist_ok=True)
    
    pdb_copied = 0
    for seq_id in passed_ids:
        src = Path(f'pipeline_results/esmfold_full_output/{seq_id}.pdb')
        dst = high_quality_dir / f'{seq_id}.pdb'
        if src.exists():
            shutil.copy2(src, dst)
            pdb_copied += 1
    
    print(f"  - tier3_esmfold_pdbs/: {pdb_copied} PDB files copied")
    
    # Save detailed scores for passed sequences
    high_quality_seqs.to_csv('pipeline_results/tier3_plddt_scores.csv', index=False)
    print(f"  - tier3_plddt_scores.csv: Detailed pLDDT scores")
    
    # Statistics for passed sequences
    print(f"\n=== Statistics for Tier 3 (Passed) Sequences ===")
    print(f"Mean pLDDT: {high_quality_seqs['mean_plddt'].mean():.1f}")
    print(f"Median pLDDT: {high_quality_seqs['mean_plddt'].median():.1f}")
    print(f"Min pLDDT: {high_quality_seqs['mean_plddt'].min():.1f}")
    print(f"Max pLDDT: {high_quality_seqs['mean_plddt'].max():.1f}")
    
    # Count by quality categories within passed sequences
    very_high = (high_quality_seqs['mean_plddt'] >= 90).sum()
    high = ((high_quality_seqs['mean_plddt'] >= 80) & (high_quality_seqs['mean_plddt'] < 90)).sum()
    good = ((high_quality_seqs['mean_plddt'] >= 70) & (high_quality_seqs['mean_plddt'] < 80)).sum()
    
    print(f"\nQuality breakdown (Tier 3):")
    print(f"  Very High (≥90): {very_high} ({100*very_high/len(high_quality_seqs):.1f}%)")
    print(f"  High (80-90): {high} ({100*high/len(high_quality_seqs):.1f}%)")
    print(f"  Good (70-80): {good} ({100*good/len(high_quality_seqs):.1f}%)")
    
    return len(passed_records)

if __name__ == "__main__":
    n_passed = create_tier3_filtered()
    print(f"\n✅ Tier 3 filtering complete! {n_passed} sequences ready for Tier 4.")
