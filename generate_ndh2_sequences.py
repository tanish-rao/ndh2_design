#!/usr/bin/env python3
"""
Generate NDH-2 Sequences using Fine-tuned GenSLM Model

Uses the trained model to generate novel NDH-2 protein sequences.
"""

import os
import json
import torch
import argparse
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from transformers import GPT2Config, GPT2LMHeadModel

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
    
    def __len__(self):
        return len(self.vocab)

def generate_sequences(model, tokenizer, prompt_text, num_sequences, device, 
                      max_new_tokens=511, temperature=1.0, top_k=50, top_p=0.8):
    """Generate sequences from the model"""
    
    model.eval()
    generated_sequences = []
    
    print(f"Generating {num_sequences} sequences...")
    print(f"Parameters: max_tokens={max_new_tokens}, temp={temperature}, top_k={top_k}, top_p={top_p}")
    
    # Encode the prompt
    prompt_ids = tokenizer.encode(prompt_text)
    prompt_tensor = torch.tensor([prompt_ids], dtype=torch.long).to(device)
    
    with torch.no_grad():
        for i in range(num_sequences):
            if (i + 1) % 100 == 0:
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

def codons_to_protein(codon_sequence):
    """Convert space-separated codons to protein sequence"""
    # Remove spaces and convert to DNA sequence
    dna_seq = codon_sequence.replace(' ', '')
    
    # Translate to protein
    try:
        protein_seq = str(Seq(dna_seq).translate())
        # Remove stop codons (*)
        protein_seq = protein_seq.replace('*', '')
        return protein_seq
    except Exception as e:
        return None

def save_to_fasta(sequences, output_file, prefix="ndh2_generated"):
    """Save protein sequences to FASTA file"""
    records = []
    for i, codon_seq in enumerate(sequences):
        protein_seq = codons_to_protein(codon_seq)
        if protein_seq:
            record = SeqRecord(
                Seq(protein_seq),
                id=f"{prefix}_{i}",
                description=f"Generated NDH-2 variant, length={len(protein_seq)}"
            )
            records.append(record)
    
    SeqIO.write(records, output_file, "fasta")
    print(f"✓ Saved {len(records)} sequences to {output_file}")
    return len(records)

def main():
    parser = argparse.ArgumentParser(description="Generate NDH-2 sequences using fine-tuned GenSLM")
    
    parser.add_argument("--model_path", default="./ndh2_final_model",
                       help="Path to fine-tuned model")
    parser.add_argument("--vocab_file", default="./genslm_25M_local/vocab.json",
                       help="Path to vocabulary file")
    parser.add_argument("--num_sequences", type=int, default=100,
                       help="Number of sequences to generate")
    parser.add_argument("--output", default="ndh2_generated.fasta",
                       help="Output FASTA file")
    parser.add_argument("--max_length", type=int, default=511,
                       help="Maximum length in codons (default: 511)")
    parser.add_argument("--temperature", type=float, default=1.0,
                       help="Sampling temperature (default: 1.0)")
    parser.add_argument("--top_k", type=int, default=50,
                       help="Top-k sampling (default: 50)")
    parser.add_argument("--top_p", type=float, default=0.8,
                       help="Nucleus sampling threshold (default: 0.8)")
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu",
                       help="Device (cuda/cpu)")
    parser.add_argument("--seed", type=int, default=None,
                       help="Random seed for reproducibility")
    
    args = parser.parse_args()
    
    # Set seed if provided
    if args.seed is not None:
        torch.manual_seed(args.seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(args.seed)
    
    print("=" * 70)
    print("NDH-2 Sequence Generation")
    print("=" * 70)
    print(f"Model: {args.model_path}")
    print(f"Output: {args.output}")
    print(f"Sequences: {args.num_sequences}")
    print(f"Device: {args.device}")
    print()
    
    # Load tokenizer
    print("[1/5] Loading tokenizer...")
    tokenizer = CodonTokenizer(args.vocab_file)
    print(f"✓ Vocabulary size: {len(tokenizer)}")
    
    # Load model
    print("\n[2/5] Loading model...")
    device = torch.device(args.device)
    config = GPT2Config.from_pretrained(args.model_path)
    model = GPT2LMHeadModel.from_pretrained(args.model_path)
    model = model.to(device)
    model.eval()
    print(f"✓ Model loaded on {device}")
    print(f"  Parameters: {sum(p.numel() for p in model.parameters()) / 1e6:.1f}M")
    
    # Generate sequences (starting with ATG - methionine start codon)
    print("\n[3/5] Generating sequences...")
    prompt = "ATG"  # Start codon
    generated_codons = generate_sequences(
        model=model,
        tokenizer=tokenizer,
        prompt_text=prompt,
        num_sequences=args.num_sequences,
        device=device,
        max_new_tokens=args.max_length,
        temperature=args.temperature,
        top_k=args.top_k,
        top_p=args.top_p
    )
    
    # Convert to protein and save
    print("\n[4/5] Converting to protein sequences...")
    n_saved = save_to_fasta(generated_codons, args.output)
    
    # Summary statistics
    print("\n[5/5] Summary...")
    print(f"  Generated: {len(generated_codons)} DNA sequences")
    print(f"  Saved: {n_saved} protein sequences")
    if n_saved < len(generated_codons):
        print(f"  Filtered: {len(generated_codons) - n_saved} (translation errors)")
    
    # Quick stats
    try:
        from Bio import SeqIO
        seqs = list(SeqIO.parse(args.output, "fasta"))
        lengths = [len(s.seq) for s in seqs]
        print(f"\n  Length statistics:")
        print(f"    Min: {min(lengths)} aa")
        print(f"    Max: {max(lengths)} aa")
        print(f"    Mean: {sum(lengths)/len(lengths):.1f} aa")
        print(f"    Median: {sorted(lengths)[len(lengths)//2]} aa")
    except:
        pass
    
    print("\n" + "=" * 70)
    print("Generation complete!")
    print("=" * 70)
    print(f"\nOutput file: {args.output}")
    print(f"Next step: Run filtering pipeline")
    print(f"  bash run_filtering_pipeline.sh {args.output} ndh2_filtered.fasta")

if __name__ == "__main__":
    main()
