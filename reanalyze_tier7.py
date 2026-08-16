#!/usr/bin/env python3
"""
Reanalyze Tier 7 results with fixed parser
"""
import sys
sys.path.insert(0, '/resnick/groups/shapirolab/trao2/ndh2_design')

from filters.tier7_dft import parse_orca_output
from pathlib import Path
from Bio import SeqIO
import pandas as pd

work_dir = Path("pipeline_results/tier7_dft_work")
input_fasta = "pipeline_results/tier7_top5.fasta"
output_fasta = "pipeline_results/tier7_dft.fasta"
scores_file = "pipeline_results/tier7_dft_scores.csv"

sequences = {r.id: r for r in SeqIO.parse(input_fasta, "fasta")}

print("=" * 70)
print("TIER 7 DFT REANALYSIS (Fixed Parser)")
print("=" * 70)
print(f"\nInput: {len(sequences)} sequences")
print(f"Minimum HOMO-LUMO gap: 2.0 eV\n")

passed = []
failed = []
scores = []

for seq_id, record in sequences.items():
    out_file = work_dir / f"{seq_id}.out"
    
    if not out_file.exists():
        print(f"  {seq_id}: OUTPUT FILE NOT FOUND")
        failed.append(record)
        continue
    
    result = parse_orca_output(str(out_file))
    
    if result:
        gap = result['gap']
        scores.append({
            'sequence_id': seq_id,
            'homo_eV': result['homo'],
            'lumo_eV': result['lumo'],
            'gap_eV': gap
        })
        
        if gap >= 2.0:
            print(f"  ✓ {seq_id}: Gap = {gap:.2f} eV (PASS)")
            passed.append(record)
        else:
            print(f"  ✗ {seq_id}: Gap = {gap:.2f} eV (FAIL)")
            failed.append(record)
    else:
        print(f"  ✗ {seq_id}: PARSING FAILED")
        failed.append(record)

# Save passed sequences
SeqIO.write(passed, output_fasta, "fasta")

# Save scores
df = pd.DataFrame(scores)
df = df.sort_values('gap_eV', ascending=False)
df.to_csv(scores_file, index=False)

print(f"\n{'=' * 70}")
print("TIER 7 RESULTS")
print(f"{'=' * 70}")
print(f"\nInput:  {len(sequences)} sequences")
print(f"Passed: {len(passed)} sequences ({len(passed)/len(sequences)*100:.1f}%)")
print(f"Failed: {len(failed)} sequences ({len(failed)/len(sequences)*100:.1f}%)")
print(f"\nOutput FASTA: {output_fasta}")
print(f"Scores CSV:   {scores_file}")

print(f"\n{'=' * 70}")
print("TOP CANDIDATES (Sorted by HOMO-LUMO Gap)")
print(f"{'=' * 70}")

for i, row in df.iterrows():
    status = "✓ PASS" if row['gap_eV'] >= 2.0 else "✗ FAIL"
    print(f"\n{row['sequence_id']}:")
    print(f"  HOMO: {row['homo_eV']:.4f} eV")
    print(f"  LUMO: {row['lumo_eV']:.4f} eV")
    print(f"  Gap:  {row['gap_eV']:.4f} eV  {status}")

print(f"\n{'=' * 70}")
print("ANALYSIS COMPLETE")
print(f"{'=' * 70}")
