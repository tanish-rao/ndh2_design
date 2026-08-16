#!/usr/bin/env python3
"""
Generate 10,000 NDH-2 sequences using the trained model
"""
import torch
from transformers import GPT2LMHeadModel, GPT2Tokenizer
import random
import numpy as np
from datetime import datetime
import os

class CodonTokenizer:
    """Simple codon tokenizer for GenSLM"""
    def __init__(self, vocab_file):
        import json
        with open(vocab_file) as f:
            self.vocab = json.load(f)
        self.token_to_id = self.vocab
        self.id_to_token = {v: k for k, v in self.vocab.items()}
        self.pad_token_id = self.vocab.get('[PAD]', 3)
        self.eos_token_id = self.vocab.get('[SEP]', 2)
    
    def encode(self, text):
        """Encode space-separated codons to token IDs"""
        tokens = text.strip().split()
        return [self.token_to_id.get(token, self.token_to_id.get('[UNK]', 0)) for token in tokens]
    
    def decode(self, ids):
        """Decode token IDs back to codon sequence"""
        codons = []
        for token_id in ids:
            token = self.id_to_token.get(token_id, '[UNK]')
            # Skip special tokens
            if token not in ['[UNK]', '[CLS]', '[SEP]', '[PAD]', '[MASK]']:
                codons.append(token)
        return ' '.join(codons)

def codons_to_protein(codons):
    """Convert codons to protein sequence"""
    codon_table = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
    }
    
    protein = ""
    for codon in codons:
        if len(codon) == 3:
            aa = codon_table.get(codon, 'X')
            if aa == '*':  # Stop codon
                break
            protein += aa
    
    return protein

def generate_sequences(model, tokenizer, num_sequences, device, 
                      max_new_tokens=400, temperature=1.0, top_k=50, top_p=0.9):
    """Generate sequences using the model"""
    
    model.eval()
    generated_sequences = []
    
    # Start with [CLS] token like the successful script
    prompt_ids = [tokenizer.token_to_id.get('[CLS]', 1)]
    prompt_tensor = torch.tensor([prompt_ids], dtype=torch.long).to(device)
    
    with torch.no_grad():
        for i in range(num_sequences):
            # Generate sequence
            outputs = model.generate(
                prompt_tensor,
                max_new_tokens=max_new_tokens,
                temperature=temperature,
                top_k=top_k,
                top_p=top_p,
                do_sample=True,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=tokenizer.eos_token_id,
                num_return_sequences=1
            )
            
            # Decode the generated sequence
            generated_codons = tokenizer.decode(outputs[0].cpu().tolist())
            
            # Clean up and validate
            codons = generated_codons.split()
            # Remove any partial codon at the end
            if codons and len(codons[-1]) < 3:
                codons = codons[:-1]
            
            # Ensure we have complete codons
            valid_codons = [c for c in codons if len(c) == 3]
            
            if valid_codons:
                generated_sequences.append(valid_codons)
            
            # Progress update
            if (i + 1) % 1000 == 0:
                print(f"Generated {i + 1}/{num_sequences} sequences...")
    
    return generated_sequences

def analyze_membrane_properties(sequences):
    """Analyze sequences for membrane-bound characteristics"""
    hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
    membrane_count = 0
    
    for codons in sequences:
        protein = codons_to_protein(codons)
        
        # Find longest hydrophobic stretch
        max_stretch = 0
        current_stretch = 0
        for aa in protein:
            if aa in hydrophobic:
                current_stretch += 1
                max_stretch = max(max_stretch, current_stretch)
            else:
                current_stretch = 0
        
        # Check C-terminal hydrophobicity
        if len(protein) > 30:
            c_term = protein[-30:]
            c_term_hydro = sum(1 for aa in c_term if aa in hydrophobic)
            c_term_percent = (c_term_hydro / 30) * 100
        else:
            c_term_percent = 0
        
        # Classify
        if max_stretch >= 20 or c_term_percent >= 60:
            membrane_count += 1
    
    return membrane_count

def main():
    print("=" * 70)
    print("GENERATING 10,000 NDH-2 SEQUENCES")
    print(f"Started at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 70)
    
    # Check device
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Using device: {device}")
    
    # Load model and tokenizer
    print("Loading model from checkpoint-2500...")
    model_path = "ndh2_balanced_checkpoints/checkpoint-2500"
    model = GPT2LMHeadModel.from_pretrained(model_path)
    model.to(device)
    
    print("Loading tokenizer...")
    tokenizer = CodonTokenizer("genslm_25M_local/vocab.json")
    
    # Generation parameters
    num_sequences = 10000
    batch_size = 1000  # Save in batches
    
    print(f"\nGenerating {num_sequences:,} sequences...")
    print(f"Parameters: temperature=1.0, top_k=50, top_p=0.9")
    
    all_sequences = []
    membrane_counts = []
    
    # Generate in batches
    for batch_num in range(0, num_sequences, batch_size):
        batch_end = min(batch_num + batch_size, num_sequences)
        batch_sequences = batch_end - batch_num
        
        print(f"\nBatch {batch_num//batch_size + 1}: Generating {batch_sequences} sequences...")
        
        # Generate sequences
        sequences = generate_sequences(
            model, tokenizer, batch_sequences, device,
            max_new_tokens=400,
            temperature=1.0,
            top_k=50,
            top_p=0.9
        )
        
        all_sequences.extend(sequences)
        
        # Analyze batch
        membrane_count = analyze_membrane_properties(sequences)
        membrane_counts.append(membrane_count)
        
        print(f"  Generated: {len(sequences)} sequences")
        print(f"  Membrane-bound: {membrane_count} ({membrane_count/len(sequences)*100:.1f}%)")
        
        # Save batch
        batch_file = f"ndh2_generated_batch_{batch_num//batch_size + 1}.fasta"
        with open(batch_file, "w") as f:
            for i, codons in enumerate(sequences):
                protein = codons_to_protein(codons)
                f.write(f">ndh2_generated_{batch_num + i}_membrane_{('yes' if i < membrane_count else 'no')}_length_{len(protein)}\n")
                f.write(protein + "\n")
        
        print(f"  Saved to: {batch_file}")
    
    # Final analysis and save
    print("\n" + "=" * 70)
    print("FINAL ANALYSIS")
    print("=" * 70)
    
    total_membrane = sum(membrane_counts)
    total_generated = len(all_sequences)
    
    print(f"Total sequences generated: {total_generated:,}")
    print(f"Membrane-associated: {total_membrane:,} ({total_membrane/total_generated*100:.1f}%)")
    print(f"Soluble: {total_generated - total_membrane:,} ({(total_generated - total_membrane)/total_generated*100:.1f}%)")
    
    # Length distribution
    lengths = [len(codons_to_protein(seq)) for seq in all_sequences]
    print(f"\nProtein length statistics:")
    print(f"  Min: {min(lengths)} aa")
    print(f"  Max: {max(lengths)} aa")
    print(f"  Mean: {np.mean(lengths):.1f} aa")
    print(f"  Median: {np.median(lengths):.1f} aa")
    
    # Save combined file
    print("\nSaving combined files...")
    
    # Combined protein FASTA
    with open("ndh2_10k_generated_proteins.fasta", "w") as f:
        for i, codons in enumerate(all_sequences):
            protein = codons_to_protein(codons)
            f.write(f">ndh2_10k_generated_{i}_length_{len(protein)}\n")
            f.write(protein + "\n")
    
    # Combined DNA file
    with open("ndh2_10k_generated_dna.txt", "w") as f:
        for codons in all_sequences:
            f.write(" ".join(codons) + "\n")
    
    # Separate membrane and soluble
    membrane_sequences = []
    soluble_sequences = []
    
    for codons in all_sequences:
        protein = codons_to_protein(codons)
        
        hydrophobic = set(['A', 'V', 'I', 'L', 'M', 'F', 'Y', 'W'])
        max_stretch = 0
        current_stretch = 0
        
        for aa in protein:
            if aa in hydrophobic:
                current_stretch += 1
                max_stretch = max(max_stretch, current_stretch)
            else:
                current_stretch = 0
        
        if len(protein) > 30:
            c_term = protein[-30:]
            c_term_hydro = sum(1 for aa in c_term if aa in hydrophobic)
            c_term_percent = (c_term_hydro / 30) * 100
        else:
            c_term_percent = 0
        
        if max_stretch >= 20 or c_term_percent >= 60:
            membrane_sequences.append(codons)
        else:
            soluble_sequences.append(codons)
    
    # Save separated files
    with open("ndh2_10k_membrane.fasta", "w") as f:
        for i, codons in enumerate(membrane_sequences):
            protein = codons_to_protein(codons)
            f.write(f">ndh2_membrane_{i}_length_{len(protein)}\n")
            f.write(protein + "\n")
    
    with open("ndh2_10k_soluble.fasta", "w") as f:
        for i, codons in enumerate(soluble_sequences):
            protein = codons_to_protein(codons)
            f.write(f">ndh2_soluble_{i}_length_{len(protein)}\n")
            f.write(protein + "\n")
    
    print(f"✓ Combined proteins: ndh2_10k_generated_proteins.fasta")
    print(f"✓ Combined DNA: ndh2_10k_generated_dna.txt")
    print(f"✓ Membrane proteins: ndh2_10k_membrane.fasta ({len(membrane_sequences)})")
    print(f"✓ Soluble proteins: ndh2_10k_soluble.fasta ({len(soluble_sequences)})")
    
    # Save summary
    with open("ndh2_10k_generation_summary.txt", "w") as f:
        f.write(f"10K NDH-2 Generation Summary\n")
        f.write(f"============================\n")
        f.write(f"Generated at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Model: checkpoint-2500 (balanced training)\n")
        f.write(f"Parameters: temperature=1.0, top_k=50, top_p=0.9\n\n")
        f.write(f"Results:\n")
        f.write(f"  Total sequences: {total_generated:,}\n")
        f.write(f"  Membrane-associated: {total_membrane:,} ({total_membrane/total_generated*100:.1f}%)\n")
        f.write(f"  Soluble: {total_generated - total_membrane:,} ({(total_generated - total_membrane)/total_generated*100:.1f}%)\n\n")
        f.write(f"Protein length statistics:\n")
        f.write(f"  Min: {min(lengths)} aa\n")
        f.write(f"  Max: {max(lengths)} aa\n")
        f.write(f"  Mean: {np.mean(lengths):.1f} aa\n")
        f.write(f"  Median: {np.median(lengths):.1f} aa\n")
    
    print(f"\n✓ Summary saved to ndh2_10k_generation_summary.txt")
    print(f"\nGeneration completed at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    
    return total_generated

if __name__ == "__main__":
    main()
