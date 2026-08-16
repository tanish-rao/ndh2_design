#!/usr/bin/env python3
"""
Get DNA sequences for bacterial NDH-2 family members
"""
from Bio import SeqIO
import requests
import time

def filter_bacterial_sequences(input_fasta, output_fasta):
    """Filter for bacterial sequences only."""
    bacterial = []
    
    for record in SeqIO.parse(input_fasta, "fasta"):
        # Check if it's bacterial (not mitochondrial, not plant)
        desc = record.description.upper()
        if ('MITOCHONDRIAL' in desc or 'CHLOROPLAST' in desc or 
            'ARABIDOPSIS' in desc or 'HOMO SAPIENS' in desc or
            'MUS MUSCULUS' in desc or 'SACCHAROMYCES' in desc):
            continue
        
        # Keep bacterial sequences
        bacterial.append(record)
    
    SeqIO.write(bacterial, output_fasta, "fasta")
    print(f"Filtered to {len(bacterial)} bacterial sequences")
    return bacterial

def get_dna_for_accessions(accessions):
    """Get DNA sequences for given accessions."""
    dna_sequences = {}
    
    print(f"Fetching DNA for {len(accessions)} accessions...")
    
    # Process in batches
    batch_size = 50
    for i in range(0, len(accessions), batch_size):
        batch = accessions[i:i+batch_size]
        batch_num = (i // batch_size) + 1
        total_batches = (len(accessions) + batch_size - 1) // batch_size
        
        print(f"\nBatch {batch_num}/{total_batches}: {len(batch)} accessions")
        
        # Try to get from EMBL/ENA
        embl_ids = []
        for acc in batch:
            # Simple mapping - many UniProt accessions are the same as EMBL protein IDs
            embl_ids.append(acc)
        
        # Fetch from ENA
        url = f"https://www.ebi.ac.uk/ena/browser/api/fasta/{','.join(embl_ids)}"
        
        try:
            response = requests.get(url)
            if response.status_code == 200:
                fasta_text = response.text
                
                # Parse the response
                current_id = None
                current_seq = []
                
                for line in fasta_text.split('\n'):
                    if line.startswith('>'):
                        # Save previous sequence
                        if current_id and current_seq:
                            seq = ''.join(current_seq)
                            # Match to original accession
                            for acc in batch:
                                if acc in current_id:
                                    dna_sequences[acc] = seq
                                    print(f"  ✓ {acc} ({len(seq)} bp)")
                                    break
                        
                        current_id = line
                        current_seq = []
                    else:
                        current_seq.append(line.strip())
                
                # Don't forget the last sequence
                if current_id and current_seq:
                    seq = ''.join(current_seq)
                    for acc in batch:
                        if acc in current_id:
                            dna_sequences[acc] = seq
                            print(f"  ✓ {acc} ({len(seq)} bp)")
                            break
                        
            else:
                print(f"  Error fetching batch: {response.status_code}")
        
        except Exception as e:
            print(f"  Error: {e}")
        
        time.sleep(1)  # Rate limiting
    
    return dna_sequences

def main():
    """Main function."""
    
    # Filter bacterial sequences
    bacterial = filter_bacterial_sequences(
        'ndh2_family_filtered.fasta',
        'ndh2_bacterial.fasta'
    )
    
    if not bacterial:
        print("No bacterial sequences found")
        return
    
    # Get accessions
    accessions = []
    for record in bacterial:
        parts = record.id.split('|')
        if len(parts) >= 2:
            accessions.append(parts[1])
        else:
            accessions.append(record.id)
    
    print(f"Found {len(accessions)} bacterial accessions")
    
    # Get DNA sequences
    dna_sequences = get_dna_for_accessions(accessions)
    
    print(f"\nSuccessfully fetched {len(dna_sequences)} DNA sequences")
    
    if dna_sequences:
        # Save DNA sequences
        with open('ndh2_bacterial_dna.fasta', 'w') as f_fasta, \
             open('ndh2_bacterial_train.txt', 'w') as f_txt:
            
            for acc, seq in dna_sequences.items():
                # FASTA format
                f_fasta.write(f">{acc}\n")
                f_fasta.write(f"{seq}\n")
                
                # Training format (space-separated codons)
                # Ensure complete codons
                codon_length = (len(seq) // 3) * 3
                trimmed_seq = seq[:codon_length]
                codons = [trimmed_seq[i:i+3] for i in range(0, len(trimmed_seq), 3)]
                
                if len(codons) > 0:
                    f_txt.write(" ".join(codons) + "\n")
        
        print(f"\nSaved to:")
        print(f"  DNA FASTA: ndh2_bacterial_dna.fasta")
        print(f"  Training text: ndh2_bacterial_train.txt")
        
        success_rate = len(dna_sequences) / len(accessions) * 100
        print(f"\nSuccess rate: {success_rate:.1f}% ({len(dna_sequences)}/{len(accessions)})")
    else:
        print("\nNo DNA sequences fetched. Using protein sequences for training...")
        # Fallback to protein sequences
        with open('ndh2_protein_train.txt', 'w') as f:
            for record in bacterial:
                f.write(str(record.seq) + '\n')
        print("Saved protein sequences to ndh2_protein_train.txt")

if __name__ == "__main__":
    main()
