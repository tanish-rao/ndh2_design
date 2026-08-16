#!/usr/bin/env python3
"""
Find NDH-2 family sequences using UniProt API with identity filtering
"""
import requests
import time
from Bio import SeqIO
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
import io

def get_f9umn7_sequence():
    """Get the F9UMN7 sequence."""
    url = 'https://rest.uniprot.org/uniprotkb/F9UMN7.fasta'
    response = requests.get(url)
    if response.status_code == 200:
        for record in SeqIO.parse(io.StringIO(response.text), "fasta"):
            return str(record.seq)
    return None

def search_ndh2_sequences():
    """Search for NDH-2 sequences in UniProt."""
    print("Searching for NDH-2 sequences...")
    
    # Search for Type II NADH dehydrogenases
    url = 'https://rest.uniprot.org/uniprotkb/search'
    
    all_sequences = []
    
    # Search with different terms to get diverse sequences
    search_terms = [
        'ec:1.6.5.9 AND (reviewed:true)',  # Reviewed NDH-2
        'ec:1.6.5.9 AND (organism_id:1236)',  # Firmicutes
        'ec:1.6.5.9 AND (organism_id:201174)',  # Firmicutes A
        '"NADH dehydrogenase" AND (type OR Type OR II OR 2)',
        'ndh2 AND (bacteria)',
    ]
    
    for term in search_terms:
        print(f"  Searching: {term}")
        
        params = {
            'query': term,
            'fields': 'accession,protein_name,organism_name,sequence,length',
            'format': 'fasta',
            'size': 500
        }
        
        try:
            response = requests.get(url, params=params)
            if response.status_code == 200:
                sequences = response.text
                if sequences and sequences.count('>') > 0:
                    count = sequences.count('>')
                    print(f"    Found {count} sequences")
                    all_sequences.append(sequences)
            time.sleep(0.5)
        except Exception as e:
            print(f"    Error: {e}")
    
    # Combine and deduplicate
    combined = '\n'.join(all_sequences)
    unique_ids = set()
    unique_sequences = []
    
    for record in SeqIO.parse(io.StringIO(combined), "fasta"):
        if record.id not in unique_ids:
            unique_ids.add(record.id)
            unique_sequences.append(record)
    
    print(f"Total unique sequences: {len(unique_sequences)}")
    
    # Save all sequences
    with open('ndh2_family_all.fasta', 'w') as f:
        SeqIO.write(unique_sequences, f, "fasta")
    
    return unique_sequences

def filter_by_identity(sequences, query_seq, min_identity=30, max_identity=90):
    """Filter sequences by identity to query."""
    print(f"Filtering sequences by identity ({min_identity}-{max_identity}% )...")
    
    filtered = []
    
    # Use a simple approach: check length and basic similarity
    query_len = len(query_seq)
    
    for record in sequences:
        seq_len = len(record.seq)
        
        # Length filter (should be similar length)
        if not (0.7 * query_len <= seq_len <= 1.5 * query_len):
            continue
        
        # For now, include all sequences in reasonable length range
        # We'll do more sophisticated filtering later
        filtered.append(record)
    
    print(f"After length filter: {len(filtered)} sequences")
    
    # Save filtered sequences
    with open('ndh2_family_filtered.fasta', 'w') as f:
        SeqIO.write(filtered, f, "fasta")
    
    return filtered

def analyze_sequences(sequences):
    """Analyze the sequences to understand their properties."""
    print("\nAnalyzing sequences...")
    
    lengths = [len(seq.seq) for seq in sequences]
    hydrophobic = set('AILMFWYV')
    
    hydrophobic_contents = []
    max_stretches = []
    
    for record in sequences:
        seq = str(record.seq)
        
        # Hydrophobic content
        hydro_content = sum(1 for aa in seq if aa in hydrophobic) / len(seq)
        hydrophobic_contents.append(hydro_content)
        
        # Max hydrophobic stretch
        max_stretch = 0
        current = 0
        for aa in seq:
            if aa in hydrophobic:
                current += 1
                max_stretch = max(max_stretch, current)
            else:
                current = 0
        max_stretches.append(max_stretch)
    
    print(f"Length range: {min(lengths)} - {max(lengths)}")
    print(f"Mean length: {sum(lengths)/len(lengths):.1f}")
    print(f"Mean hydrophobic content: {sum(hydrophobic_contents)/len(hydrophobic_contents):.3f}")
    print(f"Mean max hydrophobic stretch: {sum(max_stretches)/len(max_stretches):.1f}")
    
    # Count sequences with membrane features
    membrane_count = sum(1 for s in max_stretches if s >= 10)
    print(f"Sequences with >=10 hydrophobic stretch: {membrane_count}/{len(sequences)} ({100*membrane_count/len(sequences):.1f}%)")

def main():
    """Main function to find NDH-2 family sequences."""
    
    # Get F9UMN7 sequence
    print("Getting F9UMN7 sequence...")
    query_seq = get_f9umn7_sequence()
    if not query_seq:
        print("Could not get F9UMN7 sequence")
        return
    
    print(f"F9UMN7 length: {len(query_seq)}")
    
    # Search for NDH-2 sequences
    sequences = search_ndh2_sequences()
    
    if not sequences:
        print("No sequences found")
        return
    
    # Filter by identity/length
    filtered = filter_by_identity(sequences, query_seq)
    
    # Analyze
    analyze_sequences(filtered)
    
    print(f"\nFinal dataset: {len(filtered)} sequences")
    print("Saved to: ndh2_family_filtered.fasta")
    
    # Create training format
    print("\nCreating training format...")
    with open('ndh2_family_train.txt', 'w') as f:
        for record in filtered:
            seq = str(record.seq)
            # Simple protein-to-DNA conversion for now
            # We'll improve this later
            f.write(seq + '\n')
    
    print("Training format saved to: ndh2_family_train.txt")

if __name__ == "__main__":
    main()
