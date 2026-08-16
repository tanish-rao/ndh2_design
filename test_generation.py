#!/usr/bin/env python3
"""
Test generation with smaller batch
"""
import torch
from transformers import GPT2LMHeadModel
import sys

def main():
    print("Testing model loading...")
    
    # Check device
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Using device: {device}")
    
    # Load model
    print("Loading model from checkpoint-2500...")
    try:
        model_path = "ndh2_balanced_checkpoints/checkpoint-2500"
        model = GPT2LMHeadModel.from_pretrained(model_path)
        model.to(device)
        print("✓ Model loaded successfully")
        print(f"Model parameters: {model.num_parameters():,}")
    except Exception as e:
        print(f"✗ Error loading model: {e}")
        return
    
    # Simple tokenizer
    class SimpleTokenizer:
        def __init__(self):
            # Just use first 64 codons
            self.vocab = [f"{a}{b}{c}" for a in "ATGC" for b in "ATGC" for c in "ATGC"]
            self.codon_to_id = {c: i for i, c in enumerate(self.vocab)}
            self.id_to_codon = {i: c for i, c in enumerate(self.vocab)}
        
        def encode(self, text):
            return [self.codon_to_id.get(codon, 0) for codon in text.split()]
        
        def decode(self, ids):
            return ' '.join([self.id_to_codon.get(id, 'AAA') for id in ids])
    
    tokenizer = SimpleTokenizer()
    print("✓ Tokenizer created")
    
    # Test generation
    print("\nTesting generation...")
    model.eval()
    
    start_tokens = tokenizer.encode("ATG")
    input_ids = torch.tensor([start_tokens], dtype=torch.long).to(device)
    
    print(f"Input shape: {input_ids.shape}")
    
    with torch.no_grad():
        try:
            outputs = model.generate(
                input_ids,
                max_new_tokens=50,  # Very short for test
                temperature=1.0,
                top_k=50,
                top_p=0.9,
                do_sample=True,
                pad_token_id=0,
                eos_token_id=None,
                num_return_sequences=1
            )
            print("✓ Generation successful")
            print(f"Output shape: {outputs.shape}")
            
            # Decode
            generated_ids = outputs[0][len(start_tokens):]
            generated_codons = tokenizer.decode(generated_ids.tolist())
            print(f"Generated codons: {generated_codons[:100]}...")
            
        except Exception as e:
            print(f"✗ Generation failed: {e}")
            import traceback
            traceback.print_exc()

if __name__ == "__main__":
    main()
