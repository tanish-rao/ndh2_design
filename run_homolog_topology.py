#!/usr/bin/env python3
"""
Run topology filter on homologs to check for membrane helices
"""
import sys
sys.path.insert(0, '/resnick/groups/shapirolab/trao2/ndh2_design')

from filters.tier4_topology import filter_by_topology
from Bio import SeqIO

input_fasta = "pipeline_results/homologs_input.fasta"
output_fasta = "pipeline_results/homologs_topology_passed.fasta"
structures_dir = "pipeline_results/homolog_structures"

print("=" * 70)
print("TOPOLOGY FILTER FOR HOMOLOGS")
print("=" * 70)
print(f"\nInput: {input_fasta}")
print(f"Structures: {structures_dir}")

# Count input sequences
sequences = list(SeqIO.parse(input_fasta, "fasta"))
print(f"Total sequences: {len(sequences)}")

# Run topology filter
print("\nRunning topology filter...")
passed = filter_by_topology(
    input_fasta,
    output_fasta,
    structures_dir,
    min_helices=2,
    max_helices=6
)

# Count passed sequences
passed_sequences = list(SeqIO.parse(output_fasta, "fasta"))
print(f"\nPassed topology filter: {len(passed_sequences)}")
print(f"Failed topology filter: {len(sequences) - len(passed_sequences)}")
print(f"Pass rate: {len(passed_sequences)/len(sequences)*100:.1f}%")

print(f"\n{'=' * 70}")
print("TOPOLOGY FILTER COMPLETE")
print(f"{'=' * 70}")
print(f"\nOutput: {output_fasta}")
