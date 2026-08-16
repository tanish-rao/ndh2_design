#!/usr/bin/env python3
"""
Run simple topology filter on homologs using hydrophobicity-based TM prediction
"""
import sys
sys.path.insert(0, '/resnick/groups/shapirolab/trao2/ndh2_design')

from filters.tier4_topology import predict_tm_helices_simple, has_cterminal_bias
from Bio import SeqIO
from pathlib import Path

input_fasta = "pipeline_results/homologs_input.fasta"
output_fasta = "pipeline_results/homologs_topology_passed.fasta"

print("=" * 70)
print("TOPOLOGY FILTER FOR HOMOLOGS (Simple Hydrophobicity Method)")
print("=" * 70)
print(f"\nInput: {input_fasta}")
print(f"Minimum TM helices: 4")
print(f"C-terminal bias: Required")

# Load sequences
sequences = list(SeqIO.parse(input_fasta, "fasta"))
print(f"\nTotal sequences: {len(sequences)}")

# Filter by topology
passed = []
failed_tm = []
failed_cterminal = []

for record in sequences:
    seq_id = record.id
    sequence = str(record.seq)
    seq_len = len(sequence)
    
    # Predict TM helices
    tm_helices = predict_tm_helices_simple(sequence)
    tm_count = len(tm_helices)
    
    # Check filters
    if tm_count < 4:
        failed_tm.append((seq_id, tm_count))
    elif not has_cterminal_bias(tm_helices, seq_len):
        failed_cterminal.append((seq_id, tm_count))
    else:
        passed.append(record)

# Save passed sequences
Path(output_fasta).parent.mkdir(parents=True, exist_ok=True)
SeqIO.write(passed, output_fasta, "fasta")

total = len(sequences)
print(f"\n{'=' * 70}")
print("TOPOLOGY FILTER RESULTS")
print(f"{'=' * 70}")
print(f"Input:                {total} sequences")
print(f"Passed:               {len(passed)} ({100*len(passed)/total:.1f}%)")
print(f"Failed (TM count):    {len(failed_tm)} (< 4 helices)")
print(f"Failed (C-terminal):  {len(failed_cterminal)} (helices not C-terminal biased)")
print(f"\nOutput: {output_fasta}")

# Print TM helix distribution
tm_counts = {}
for record in sequences:
    tm_helices = predict_tm_helices_simple(str(record.seq))
    tm_count = len(tm_helices)
    tm_counts[tm_count] = tm_counts.get(tm_count, 0) + 1

print(f"\nTM Helix Distribution:")
for count in sorted(tm_counts.keys()):
    print(f"  {count} helices: {tm_counts[count]} sequences")

print(f"\n{'=' * 70}")
print("FILTER COMPLETE")
print(f"{'=' * 70}")
