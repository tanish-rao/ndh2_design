import sys
import os
import torch
from transformers import GPT2LMHeadModel

# Add the correct path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, '/resnick/groups/shapirolab/trao2/ndh2_design')

# Import from the correct location
from genslm_25M_local.tokenizer_codon import CodonTokenizer

def generate_sequences(model, tokenizer, device, num_sequences=10000,
                      max_new_tokens=500, temperature=1.0, top_k=50, top_p=0.9):
    model.eval()
    generated_sequences = []
    prompt_ids = [tokenizer.token_to_id.get('[CLS]', 1)]
    prompt_tensor = torch.tensor([prompt_ids], dtype=torch.long).to(device)
    
    print(f"Generating {num_sequences} sequences...")
    print(f"Parameters: max_tokens={max_new_tokens}, temp={temperature}, top_k={top_k}, top_p={top_p}")
    
    with torch.no_grad():
        for i in range(num_sequences):
            if (i + 1) % 10 == 0:
                print(f"  Generated {i + 1}/{num_sequences} sequences...")
            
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
            
            codon_sequence = tokenizer.decode(outputs[0].cpu().tolist())
            generated_sequences.append(codon_sequence)
    
    print(f"✓ Generated {len(generated_sequences)} sequences")
    return generated_sequences

# Main execution
checkpoint_path = "./ndh2_balanced_checkpoints/checkpoint-2500"
vocab_file = "./genslm_25M_local/vocab.json"
device = "cuda" if torch.cuda.is_available() else "cpu"

print("=" * 70)
print("NDH-2 Sequence Generation - 500 Token Max")
print("=" * 70)
print(f"Checkpoint: {checkpoint_path}")
print(f"Device: {device}")
print()

# Load tokenizer
print("Loading tokenizer...")
tokenizer = CodonTokenizer(vocab_file)
print(f"✓ Vocabulary size: {tokenizer.vocab_size}")

# Load model
print("Loading model from checkpoint...")
model = GPT2LMHeadModel.from_pretrained(checkpoint_path)
model = model.to(device)
print(f"✓ Model loaded ({model.num_parameters():,} parameters)")
print()

# Generate sequences
generated_codons = generate_sequences(model, tokenizer, device, 10000, max_new_tokens=500)

# Save DNA sequences
dna_output = "ndh2_10k_generated_500max_dna.txt"
with open(dna_output, "w") as f:
    for i, codon_seq in enumerate(generated_codons):
        f.write(f">ndh2_10k_generated_500max_{i}\n")
        f.write(codon_seq + "\n")
print(f"✓ Saved DNA sequences to {dna_output}")

# Convert to protein
print("\nConverting to protein sequences...")
from Bio.Seq import Seq
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

protein_records = []
valid_count = 0

for i, codon_seq in enumerate(generated_codons):
    codons = codon_seq.split()
    dna_seq = "".join(codons)
    
    try:
        protein_seq = str(Seq(dna_seq).translate(to_stop=False))
        if len(protein_seq) > 0:
            record = SeqRecord(
                Seq(protein_seq),
                id=f"ndh2_10k_generated_500max_{i}",
                description=f"length={len(protein_seq)}"
            )
            protein_records.append(record)
            valid_count += 1
    except Exception as e:
        print(f"Warning: Could not translate sequence {i}: {e}")

protein_output = "ndh2_10k_generated_500max_proteins.fasta"
SeqIO.write(protein_records, protein_output, "fasta")
print(f"✓ Saved {valid_count} protein sequences to {protein_output}")

# Summary
lengths = [len(str(r.seq)) for r in protein_records]
print()
print("=" * 70)
print("Generation Summary")
print("=" * 70)
print(f"Total sequences generated: {len(generated_codons)}")
print(f"Valid protein sequences: {valid_count}")
print(f"Protein length range: {min(lengths)} - {max(lengths)} aa")
print(f"Average protein length: {sum(lengths)/len(lengths):.1f} aa")
print()
print("Output files:")
print(f"  - {dna_output} (DNA codons)")
print(f"  - {protein_output} (protein sequences)")
print("✓ Generation complete!")
