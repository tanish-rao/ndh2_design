#!/usr/bin/env python3
"""
Check for start and stop codons in generated DNA sequences
"""
from Bio import SeqIO

def check_start_stop_codons(dna_file):
    """Check if sequences have proper start and stop codons"""
    
    stop_codons = {'TAA', 'TAG', 'TGA'}
    start_codon = 'ATG'
    
    stats = {
        'total': 0,
        'has_start': 0,
        'has_stop': 0,
        'has_both': 0,
        'has_neither': 0,
        'start_positions': [],
        'stop_positions': [],
        'internal_stops': 0
    }
    
    print("Analyzing DNA sequences for start and stop codons...")
    print("=" * 70)
    
    with open(dna_file, 'r') as f:
        seq_id = None
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                seq_id = line[1:]
                continue
            
            # Parse codon sequence
            codons = line.split()
            stats['total'] += 1
            
            if not codons:
                continue
            
            # Check for start codon
            has_start = (codons[0] == start_codon)
            if has_start:
                stats['has_start'] += 1
                stats['start_positions'].append(0)
            else:
                # Check if ATG appears anywhere
                if start_codon in codons:
                    stats['start_positions'].append(codons.index(start_codon))
            
            # Check for stop codon at the end
            has_stop_at_end = (codons[-1] in stop_codons)
            if has_stop_at_end:
                stats['has_stop'] += 1
                stats['stop_positions'].append(len(codons) - 1)
            else:
                # Check if stop codon appears anywhere
                for i, codon in enumerate(codons):
                    if codon in stop_codons:
                        stats['stop_positions'].append(i)
                        break
            
            # Check for internal stop codons (not at the end)
            for i, codon in enumerate(codons[:-1]):
                if codon in stop_codons:
                    stats['internal_stops'] += 1
                    break
            
            # Both start and stop
            if has_start and has_stop_at_end:
                stats['has_both'] += 1
            elif not has_start and not has_stop_at_end:
                stats['has_neither'] += 1
    
    # Print results
    print(f"\nTotal sequences analyzed: {stats['total']}")
    print()
    print("START CODON (ATG) ANALYSIS:")
    print(f"  Sequences starting with ATG: {stats['has_start']} ({stats['has_start']/stats['total']*100:.1f}%)")
    print(f"  Sequences without start codon: {stats['total'] - stats['has_start']} ({(stats['total'] - stats['has_start'])/stats['total']*100:.1f}%)")
    print()
    print("STOP CODON (TAA/TAG/TGA) ANALYSIS:")
    print(f"  Sequences ending with stop codon: {stats['has_stop']} ({stats['has_stop']/stats['total']*100:.1f}%)")
    print(f"  Sequences without stop codon at end: {stats['total'] - stats['has_stop']} ({(stats['total'] - stats['has_stop'])/stats['total']*100:.1f}%)")
    print()
    print("COMBINED ANALYSIS:")
    print(f"  Sequences with BOTH start AND stop: {stats['has_both']} ({stats['has_both']/stats['total']*100:.1f}%)")
    print(f"  Sequences with NEITHER start NOR stop: {stats['has_neither']} ({stats['has_neither']/stats['total']*100:.1f}%)")
    print()
    print("INTERNAL STOP CODONS:")
    print(f"  Sequences with internal stop codons: {stats['internal_stops']} ({stats['internal_stops']/stats['total']*100:.1f}%)")
    print(f"  (Internal stops cause premature translation termination)")
    
    # Sample some sequences without proper start/stop
    print("\n" + "=" * 70)
    print("SAMPLE SEQUENCES WITHOUT PROPER START/STOP:")
    print("=" * 70)
    
    with open(dna_file, 'r') as f:
        count = 0
        seq_id = None
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                seq_id = line[1:]
                continue
            
            codons = line.split()
            if not codons:
                continue
            
            has_start = (codons[0] == start_codon)
            has_stop = (codons[-1] in stop_codons)
            
            if not has_start or not has_stop:
                count += 1
                if count <= 5:
                    print(f"\nSequence: {seq_id}")
                    print(f"  First codon: {codons[0]} {'✓ START' if has_start else '✗ NO START'}")
                    print(f"  Last codon: {codons[-1]} {'✓ STOP' if has_stop else '✗ NO STOP'}")
                    print(f"  Length: {len(codons)} codons")
                    print(f"  First 10 codons: {' '.join(codons[:10])}")
                    print(f"  Last 10 codons: {' '.join(codons[-10:])}")
                if count >= 5:
                    break
    
    return stats

def main():
    dna_file = "ndh2_10k_generated_dna.txt"
    stats = check_start_stop_codons(dna_file)
    
    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"The model {'DOES NOT' if stats['has_both'] < stats['total'] * 0.5 else 'DOES'} consistently generate proper start/stop codons.")
    print(f"Only {stats['has_both']/stats['total']*100:.1f}% of sequences have both ATG start and stop codons.")
    print()
    print("IMPLICATIONS:")
    if stats['has_both'] < stats['total'] * 0.1:
        print("  - Model was likely trained on protein sequences, not DNA")
        print("  - Sequences were back-translated without proper start/stop addition")
        print("  - For cloning, start (ATG) and stop codons need to be added manually")
    else:
        print("  - Model generates biologically valid DNA sequences")
        print("  - Sequences are ready for cloning with minimal modification")

if __name__ == "__main__":
    main()
