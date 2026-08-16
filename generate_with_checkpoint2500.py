#!/usr/bin/env python3
"""
Generate NDH-2 sequences using checkpoint-2500 from balanced training
"""
import os
import sys
import json
import torch
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from transformers import GPT2LMHeadModel

class CodonTokenizer:
    """Simple codon tokenizer for space-separated codon sequences"""
    def __init__(self, vocab_file):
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
    
    def decode(self, token_ids):
        """Decode token IDs back to codon sequence"""
        codons = []
        for token_id in token_ids:
            token = self.id_to_token.get(token_id, '[UNK]')
            # Skip special tokens
            if token not in ['[UNK]', '[CLS]', '[SEP]', '[PAD]', '[MASK]']:
                codons.append(token)
        return ' '.join(codons)

def codons_to_protein(codon_sequence):
    """Convert space-separated codons to protein sequence"""
    dna_seq = codon_sequence.replace(' ', '')
    try:
        protein_seq = str(Seq(dna_seq).translate())
        protein_seq = protein_seq.replace('*', '')  # Remove stop codons
        return protein_seq
    except Exception as e:
        return None

def generate_sequences(model, tokenizer, num_sequences, device, 
                      max_new_tokens=400, temperature=1.0, top_k=50, top_p=0.9):
    """Generate sequences from the model"""
    
    model.eval()
    generated_sequences = []
    
    # Start with a simple prompt (just [CLS] token)
    prompt_ids = [tokenizer.token_to_id.get('[CLS]', 1)]
    prompt_tensor = torch.tensor([prompt_ids], dtype=torch.long).to(device)
    
    print(f"Generating {num_sequences} sequences...")
    print(f"Parameters: max_tokens={max_new_tokens}, temp={temperature}, top_k={top_k}, top_p={top_p}")
    
    with torch.no_grad():
        for i in range(num_sequences):
            if (i + 1) % 10 == 0:
                print(f"  Generated {i + 1}/{num_sequences} sequences...")
            
            # Generate sequence
            outputs = model.generate(
                prompt_tensor,
                max_new_tokens=max_new_tokens,
                do_sample=True,
                temperature=temperature,
                top_k=top_k,
                top_p=top_p,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=tokenizer.eos_token_id,
            )
            
            # Decode to codon sequence
            codon_sequence = tokenizer.decode(outputs[0].cpu().tolist())
            generated_sequences.append(codon_sequence)
    
    print(f"✓ Generated {len(generated_sequences)} sequences")
    return generated_sequences

def main():
    # Configuration
    checkpoint_path = "./ndh2_balanced_checkpoints/checkpoint-2500"
    vocab_file = "./genslm_25M_local/vocab.json"
    num_sequences = 10000
    output_prefix = "ndh2_10k_generated_600max"
    max_tokens = 600  # Increased to allow natural stop codon generation
    
    device = "cuda" if torch.cuda.is_available() else "cpu"
    
    print("=" * 70)
    print("NDH-2 Sequence Generation - Checkpoint 2500 (Balanced Training)")
    print("=" * 70)
    print(f"Checkpoint: {checkpoint_path}")
    print(f"Device: {device}")
    print(f"Number of sequences: {num_sequences}")
    print()
    
    # Load tokenizer
    print("Loading tokenizer...")
    tokenizer = CodonTokenizer(vocab_file)
    print(f"✓ Vocabulary size: {len(tokenizer.vocab)}")
    
    # Load model
    print("Loading model from checkpoint...")
    model = GPT2LMHeadModel.from_pretrained(checkpoint_path)
    model = model.to(device)
    print(f"✓ Model loaded ({model.num_parameters():,} parameters)")
    print()
    
    # Generate sequences
    generated_codons = generate_sequences(
        model, tokenizer, num_sequences, device,
        max_new_tokens=max_tokens,  # Allow longer sequences for natural stop codons
        temperature=1.0,
        top_k=50,
        top_p=0.9
    )
    
    # Save DNA sequences (codons)
    dna_output = f"{output_prefix}_dna.txt"
    with open(dna_output, "w") as f:
        for i, codon_seq in enumerate(generated_codons):
            f.write(f">{output_prefix}_{i}\n")
            f.write(codon_seq + "\n")
    print(f"✓ Saved DNA sequences to {dna_output}")
    
    # Convert to protein and save
    print("\nConverting to protein sequences...")
    protein_records = []
    valid_count = 0
    
    for i, codon_seq in enumerate(generated_codons):
        protein_seq = codons_to_protein(codon_seq)
        if protein_seq and len(protein_seq) > 50:  # Filter very short sequences
            record = SeqRecord(
                Seq(protein_seq),
                id=f"{output_prefix}_{i}",
                description=f"Generated NDH-2 variant from checkpoint-2500, length={len(protein_seq)}"
            )
            protein_records.append(record)
            valid_count += 1
    
    # Save protein FASTA
    protein_output = f"{output_prefix}_proteins.fasta"
    SeqIO.write(protein_records, protein_output, "fasta")
    print(f"✓ Saved {valid_count} protein sequences to {protein_output}")
    
    # Statistics
    print("\n" + "=" * 70)
    print("Generation Summary")
    print("=" * 70)
    print(f"Total sequences generated: {num_sequences}")
    print(f"Valid protein sequences: {valid_count}")
    
    if protein_records:
        lengths = [len(r.seq) for r in protein_records]
        print(f"Protein length range: {min(lengths)} - {max(lengths)} aa")
        print(f"Average protein length: {sum(lengths)/len(lengths):.1f} aa")
    
    print(f"\nOutput files:")
    print(f"  - {dna_output} (DNA codons)")
    print(f"  - {protein_output} (protein sequences)")
    print("\n✓ Generation complete!")

if __name__ == "__main__":
    main()
