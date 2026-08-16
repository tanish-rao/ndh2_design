#!/usr/bin/env python3
"""
Prepare sequences for DeepTMHMM analysis
"""
from Bio import SeqIO

# Top sequences to analyze
sequences_to_analyze = [
    "ndh2_10k_generated_1023",
    "tr|A0A3D8VD38|A0A3D8VD38_9GAMM",
    "tr|A0A1X1VIS4|A0A1X1VIS4_MYCGS",
    "tr|A0A0S2F4P5|A0A0S2F4P5_LYSAN",
    "tr|A0A0H2XDG6|A0A0H2XDG6_XANC8",
    "tr|A0A1C3NMB7|A0A1C3NMB7_9XANT",
    "parent_ndh2_lactobacillus"
]

# Combine into single FASTA for DeepTMHMM
output_file = "pipeline_results/top_sequences_for_tmhmm.fasta"

with open(output_file, "w") as out:
    # Add AI sequences
    for record in SeqIO.parse("pipeline_results/tier6_docking.fasta", "fasta"):
        if record.id in sequences_to_analyze:
            SeqIO.write(record, out, "fasta")
    
    # Add parent
    for record in SeqIO.parse("parent_enzyme.fasta", "fasta"):
        if record.id in sequences_to_analyze:
            SeqIO.write(record, out, "fasta")

print(f"Created {output_file} with {len(sequences_to_analyze)} sequences")
print("\nUpload this file to DeepTMHMM: https://biolib.com/deeptmhmm/deeptmhmm")
print("\nSequences included:")
for seq_id in sequences_to_analyze:
    print(f"  - {seq_id}")
