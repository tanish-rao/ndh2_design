#!/usr/bin/env python3
"""Test DeepTMHMM via BioLib"""
import biolib

# Test DeepTMHMM with a simple sequence
print("Loading DeepTMHMM...")
deeptmhmm = biolib.load('DTU/DeepTMHMM')

print("Running test prediction...")
test_seq = "MSTKFLVLALLFVATTATNAHSQDPNGLYFPAGHVDGTVTAAVAEGTLGQVVVSNKGAILLAGLGAVTEGSGTVDVVGTIASFGPGEIQRGLNLQDSYVFVNEHDPQYVAGTSNLAVVGVDVYFLNGSLQNVNHDRFLTAIQMGNRLADYYFQQISEEPMNRFWQYVDGFGLQAAKNASAFSQRLLVYGAPNGGAVAAVAAEGQSTVDGVVRDAFAGTVAAGFQPEQGIRMVTVNRFDSQAFYWQNVNVEQDHAV"

# Create temporary FASTA
with open('test_tmhmm.fasta', 'w') as f:
    f.write(">test_sequence\n")
    f.write(test_seq + "\n")

# Run DeepTMHMM
print("Predicting topology...")
result = deeptmhmm-cli('test_tmhmm.fasta', '--output-gff3')

print("Result saved to output files")
print("Done!")
