#!/usr/bin/env python3
"""
Broad search for NDH-2 sequences to get thousands for training
"""
import requests
import time
from Bio import SeqIO
import io
import random
import os

def search_ndh2_broad():
    """Search broadly for NDH-2 sequences."""
    print("Running broad NDH-2 search...")
    
    all_sequences = []
    
    # Broad search terms to get maximum diversity
    search_terms = [
        # Core NDH-2 searches
        'ec:1.6.5.9',
        '"Type II NADH dehydrogenase"',
        '"NADH:quinone oxidoreductase"',
        'ndh2',
        'ndh',
        'ndi',
        
        # Bacterial searches
        'ec:1.6.5.9 AND (bacteria[organism] OR archaea[organism])',
        '"Type II NADH dehydrogenase" AND (bacteria OR archaea)',
        
        # Specific taxonomic groups (known to have diverse NDH-2)
        'ec:1.6.5.9 AND (proteobacteria OR firmicutes OR actinobacteria OR bacteroidetes OR cyanobacteria)',
        
        # Alternative names
        '"NADH dehydrogenase II"',
        '"NADH-quinone oxidoreductase"',
        '"quinone reductase"',
        
        # Include some eukaryotic for diversity (but filter later)
        'ec:1.6.5.9 AND (mitochondrial OR chloroplast)',
    ]
    
    seen_ids = set()
    
    for i, term in enumerate(search_terms):
        print(f"\nSearch {i+1}/{len(search_terms)}: {term}")
        
        # Search with pagination to get more results
        for offset in [0, 500, 1000, 1500]:
            url = 'https://rest.uniprot.org/uniprotkb/search'
            params = {
                'query': term,
                'fields': 'accession,protein_name,organism_name,sequence,length,organism_id',
                'format': 'fasta',
                'size': 500,
                'from': offset
            }
            
            try:
                response = requests.get(url, params=params)
                if response.status_code == 200:
                    sequences = response.text
                    if sequences and '>' in sequences:
                        # Parse and deduplicate
                        new_sequences = []
                        for record in SeqIO.parse(io.StringIO(sequences), "fasta"):
                            if record.id not in seen_ids:
                                seen_ids.add(record.id)
                                new_sequences.append(record)
                        
                        if new_sequences:
                            count = len(new_sequences)
                            print(f"  Offset {offset}: +{count} new sequences (total: {len(seen_ids)})")
                            all_sequences.extend(new_sequences)
                        else:
                            print(f"  Offset {offset}: no new sequences")
                            break  # No more new sequences
                    else:
                        break  # No more results
                else:
                    print(f"  Error: HTTP {response.status_code}")
                    break
                
                time.sleep(0.3)  # Rate limiting
                
            except Exception as e:
                print(f"  Error: {e}")
                break
    
    print(f"\nTotal unique sequences found: {len(all_sequences)}")
    return all_sequences

def analyze_and_filter(sequences):
    """Analyze sequences and identify membrane-bound vs soluble."""
    print("\nAnalyzing sequences...")
    
    hydrophobic = set('AILMFWYV')
    analyzed = []
    
    for record in sequences:
        seq = str(record.seq)
        
        # Basic filters
        if len(seq) < 300 or len(seq) > 1200:
            continue
        
        # Calculate features
        hydrophobic_content = sum(1 for aa in seq if aa in hydrophobic) / len(seq)
        
        max_stretch = 0
        current = 0
        for aa in seq:
            if aa in hydrophobic:
                current += 1
                max_stretch = max(max_stretch, current)
            else:
                current = 0
        
        # C-terminal analysis
        if len(seq) >= 50:
            cterm = seq[-50:]
            cterm_hydrophobic = sum(1 for aa in cterm if aa in hydrophobic) / 50
        else:
            cterm_hydrophobic = 0
        
        # Classify as membrane-associated or soluble
        is_membrane = (
            max_stretch >= 10 or 
            cterm_hydrophobic >= 0.5 or
            hydrophobic_content >= 0.48
        )
        
        analyzed.append({
            'record': record,
            'length': len(seq),
            'hydrophobic_content': hydrophobic_content,
            'max_stretch': max_stretch,
            'cterm_hydrophobic': cterm_hydrophobic,
            'is_membrane': is_membrane
        })
    
    # Statistics
    total = len(analyzed)
    membrane_count = sum(1 for a in analyzed if a['is_membrane'])
    soluble_count = total - membrane_count
    
    print(f"\nSequence analysis:")
    print(f"  Total sequences: {total}")
    print(f"  Membrane-associated: {membrane_count} ({100*membrane_count/total:.1f}%)")
    print(f"  Soluble: {soluble_count} ({100*soluble_count/total:.1f}%)")
    print(f"  Length range: {min(a['length'] for a in analyzed)} - {max(a['length'] for a in analyzed)}")
    print(f"  Mean hydrophobic content: {sum(a['hydrophobic_content'] for a in analyzed)/total:.3f}")
    print(f"  Mean max stretch: {sum(a['max_stretch'] for a in analyzed)/total:.1f}")
    
    return analyzed

def create_balanced_dataset(analyzed, target_size=5000, membrane_ratio=0.4):
    """Create a balanced dataset with target membrane:soluble ratio."""
    print(f"\nCreating balanced dataset (target: {target_size} sequences, {membrane_ratio*100:.0f}% membrane)")
    
    # Separate membrane and soluble
    membrane = [a for a in analyzed if a['is_membrane']]
    soluble = [a for a in analyzed if not a['is_membrane']]
    
    print(f"Available: {len(membrane)} membrane, {len(soluble)} soluble")
    
    # Calculate target numbers
    target_membrane = int(target_size * membrane_ratio)
    target_soluble = target_size - target_membrane
    
    # Sample sequences
    if len(membrane) >= target_membrane:
        selected_membrane = random.sample(membrane, target_membrane)
    else:
        selected_membrane = membrane
        print(f"Warning: Only {len(membrane)} membrane sequences available")
    
    if len(soluble) >= target_soluble:
        selected_soluble = random.sample(soluble, target_soluble)
    else:
        selected_soluble = soluble
        print(f"Warning: Only {len(soluble)} soluble sequences available")
    
    # Combine and shuffle
    final_dataset = selected_membrane + selected_soluble
    random.shuffle(final_dataset)
    
    print(f"Final dataset: {len(final_dataset)} sequences")
    print(f"  Membrane: {len(selected_membrane)}")
    print(f"  Soluble: {len(selected_soluble)}")
    
    return final_dataset

def main():
    """Main function."""
    random.seed(42)  # For reproducibility
    
    # 1. Broad search
    sequences = search_ndh2_broad()
    
    if not sequences:
        print("No sequences found!")
        return
    
    # 2. Analyze and classify
    analyzed = analyze_and_filter(sequences)
    
    # 3. Create balanced training set
    if len(analyzed) >= 1000:
        final_dataset = create_balanced_dataset(analyzed, target_size=5000, membrane_ratio=0.4)
    else:
        print(f"Only {len(analyzed)} sequences after filtering - using all")
        final_dataset = analyzed
    
    # 4. Save datasets
    print("\nSaving datasets...")
    # Resolve outputs directory relative to this script
    script_dir = os.path.dirname(os.path.abspath(__file__))
    output_dir = os.path.join(script_dir, 'outputs')
    os.makedirs(output_dir, exist_ok=True)
    
    # Save all analyzed sequences
    with open(os.path.join(output_dir, 'ndh2_broad_all.fasta'), 'w') as f:
        SeqIO.write([a['record'] for a in analyzed], f, "fasta")
    
    # Save balanced training set
    with open(os.path.join(output_dir, 'ndh2_training_balanced.fasta'), 'w') as f:
        SeqIO.write([a['record'] for a in final_dataset], f, "fasta")
    
    # Save training text (protein sequences for now)
    with open(os.path.join(output_dir, 'ndh2_training_balanced.txt'), 'w') as f:
        for item in final_dataset:
            f.write(str(item['record'].seq) + '\n')
    
    # Save metadata
    import json
    metadata = {
        'total_analyzed': len(analyzed),
        'membrane_count': sum(1 for a in analyzed if a['is_membrane']),
        'soluble_count': sum(1 for a in analyzed if not a['is_membrane']),
        'training_set_size': len(final_dataset),
        'training_membrane': sum(1 for a in final_dataset if a['is_membrane']),
        'training_soluble': sum(1 for a in final_dataset if not a['is_membrane'])
    }
    
    with open(os.path.join(output_dir, 'ndh2_training_metadata.json'), 'w') as f:
        json.dump(metadata, f, indent=2)
    
    print(f"\nDataset creation complete!")
    print(f"Files created:")
    print(f"  {os.path.join(output_dir, 'ndh2_broad_all.fasta')} ({len(analyzed)} sequences)")
    print(f"  {os.path.join(output_dir, 'ndh2_training_balanced.fasta')} ({len(final_dataset)} sequences)")
    print(f"  {os.path.join(output_dir, 'ndh2_training_balanced.txt')}")
    print(f"  {os.path.join(output_dir, 'ndh2_training_metadata.json')}")

if __name__ == "__main__":
    main()
