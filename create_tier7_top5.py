#!/usr/bin/env python3
"""
Create top 5 candidates for Tier 7 DFT analysis
Based on dual binding performance (both NADH and DHNA)
"""
import pandas as pd
from Bio import SeqIO

# Load analysis
df = pd.read_csv("pipeline_results/tier6_candidate_analysis.csv")

# Select top 5 based on dual binding (strong in both NADH and DHNA)
# Prioritize: NADH < -9.0 AND DHNA < -7.2
df_filtered = df[(df['nadh_energy'] < -9.0) & (df['dhna_energy'] < -7.2)].copy()

# Sort by combined energy (most negative = best)
df_filtered = df_filtered.sort_values('combined_energy')

# Take top 5
top5 = df_filtered.head(5)

print("=" * 70)
print("TOP 5 CANDIDATES FOR TIER 7 DFT ANALYSIS")
print("=" * 70)
print(f"\nSelection criteria:")
print(f"  - NADH binding < -9.0 kcal/mol")
print(f"  - DHNA binding < -7.2 kcal/mol")
print(f"  - Ranked by combined binding energy")

print(f"\nSelected sequences:")
for i, (_, row) in enumerate(top5.iterrows(), 1):
    seq_id = row['sequence_id'].replace('ndh2_10k_generated_', '')
    print(f"  {i}. {seq_id}: NADH={row['nadh_energy']:.2f}, DHNA={row['dhna_energy']:.2f}, pLDDT={row['plddt']:.1f}")

# Load full sequences
all_seqs = {r.id: r for r in SeqIO.parse("pipeline_results/tier6_docking.fasta", "fasta")}

# Extract top 5
top5_seqs = [all_seqs[seq_id] for seq_id in top5['sequence_id'] if seq_id in all_seqs]

# Write to file
output_file = "pipeline_results/tier7_top5.fasta"
SeqIO.write(top5_seqs, output_file, "fasta")

print(f"\n✓ Saved {len(top5_seqs)} sequences to: {output_file}")

# Save metadata
top5[['sequence_id', 'nadh_energy', 'dhna_energy', 'combined_energy', 'plddt']].to_csv(
    "pipeline_results/tier7_top5_metadata.csv", index=False
)
print(f"✓ Saved metadata to: pipeline_results/tier7_top5_metadata.csv")

print(f"\n{'='*70}")
print(f"Ready for Tier 7 DFT analysis!")
print(f"{'='*70}")
