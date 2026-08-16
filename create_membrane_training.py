#!/usr/bin/env python3
"""
Create a training set for membrane-associated NDH-2
Since most NDH-2 are soluble, we'll create a hybrid approach:
1. Use the L. plantarum NDH-2 as the primary template
2. Add synthetic membrane anchors to existing soluble NDH-2 sequences
"""
from Bio import SeqIO
from pathlib import Path

# C-terminal membrane anchor from L. plantarum NDH-2
MEMBRANE_ANCHOR = "KAINWMYYVQIFSGYYLFQYFMHEFFRTRNNRNVFRGWVSRAGNVLWSVPLRFFYGAMWLWDCWTKVQGSESWFTDKLRLPFEWITVAATSGASQATKAAATSGASEAATSTAKAAKGVFSLSYMYGKEPLMVFDKMPHWFESITKVFIPNMQMALFFQKFMTCVEIVIALCIFFGLFTWFANAVTIGLVVVFCLSGMFYWVNIWMIFVALALMNGSGRTFGLDYWVVPWMQKHLGHWWYGNVRSHYDGVKTR"

def create_membrane_training_set():
    """Create a training set with membrane-associated NDH-2 sequences."""
    
    # Start with the L. plantarum seed
    output_sequences = []
    
    # Add the original L. plantarum sequence
    for record in SeqIO.parse("/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/seed_Lplantarum_ndh2.fasta", "fasta"):
        output_sequences.append(record)
        print(f"Added: {record.id}")
    
    # Add soluble NDH-2 sequences with membrane anchor
    input_file = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/ref_close_firmicutes_len350-800_dedup.fasta"
    
    count = 0
    for record in SeqIO.parse(input_file, "fasta"):
        seq = str(record.seq)
        
        # Skip if already has membrane regions
        if len(seq) > 600:  # Likely already has membrane regions
            continue
        
        # Remove any existing C-terminal tail if too short
        if len(seq) > 500:
            seq = seq[:450]  # Keep the N-terminal catalytic domain
        
        # Add membrane anchor
        new_seq = seq + MEMBRANE_ANCHOR
        new_record = record
        new_record.seq = new_seq
        new_record.id = record.id + "_with_anchor"
        new_record.description = record.description + " (with synthetic membrane anchor)"
        
        output_sequences.append(new_record)
        count += 1
        
        if count >= 50:  # Limit to 50 modified sequences
            break
    
    # Save the training set
    output_file = "/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_ref/model/membrane_ndh2_training.fasta"
    SeqIO.write(output_sequences, output_file, "fasta")
    
    print(f"\nCreated training set with {len(output_sequences)} sequences:")
    print(f"  - 1 original L. plantarum NDH-2")
    print(f"  - {count} soluble NDH-2 with membrane anchor")
    print(f"Saved to: {output_file}")
    
    # Verify the sequences
    print("\nVerifying sequences:")
    for record in output_sequences[:3]:
        seq = str(record.seq)
        hydrophobic = set('AILMFWYV')
        max_stretch = 0
        current = 0
        for aa in seq:
            if aa in hydrophobic:
                current += 1
                max_stretch = max(max_stretch, current)
            else:
                current = 0
        print(f"{record.id}: length={len(seq)}, max hydrophobic stretch={max_stretch}")

if __name__ == "__main__":
    create_membrane_training_set()
