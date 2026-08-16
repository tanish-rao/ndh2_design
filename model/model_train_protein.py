#!/usr/bin/env python3
"""
Fine-tune GenSLM on protein sequences (converted to synthetic DNA)
"""
import os
import torch
from transformers import GPT2LMHeadModel, GPT2Tokenizer, Trainer, TrainingArguments, DataCollatorForLanguageModeling
from genslm import SequenceDataset
import random

# Standard bacterial codon usage (optimized for diverse bacteria)
CODON_TABLE = {
    'A': 'GCT',  # Alanine
    'R': 'CGT',  # Arginine  
    'N': 'AAT',  # Asparagine
    'D': 'GAT',  # Aspartic acid
    'C': 'TGT',  # Cysteine
    'Q': 'CAA',  # Glutamine
    'E': 'GAA',  # Glutamic acid
    'G': 'GGT',  # Glycine
    'H': 'CAT',  # Histidine
    'I': 'ATT',  # Isoleucine
    'L': 'CTG',  # Leucine
    'K': 'AAA',  # Lysine
    'M': 'ATG',  # Methionine (Start)
    'F': 'TTT',  # Phenylalanine
    'P': 'CCT',  # Proline
    'S': 'AGC',  # Serine
    'T': 'ACT',  # Threonine
    'W': 'TGG',  # Tryptophan
    'Y': 'TAT',  # Tyrosine
    'V': 'GTT',  # Valine
    '*': 'TGA',  # Stop codon
}

def protein_to_dna(protein_seq, variety=0.3):
    """Convert protein sequence to DNA with codon variety."""
    dna_seq = []
    
    for aa in protein_seq:
        if aa not in CODON_TABLE:
            # Handle unknown amino acids
            if aa == 'U':  # Selenocysteine
                aa = 'C'
            elif aa == 'O':  # Pyrrolysine
                aa = 'K'
            elif aa == 'B':  # Asparagine/Aspartic acid
                aa = 'N'
            elif aa == 'Z':  # Glutamine/Glutamic acid
                aa = 'Q'
            elif aa == 'J':  # Leucine/Isoleucine
                aa = 'L'
            elif aa == 'X':  # Unknown
                aa = 'A'
            else:
                continue  # Skip invalid characters
        
        codon = CODON_TABLE[aa]
        dna_seq.append(codon)
    
    return ''.join(dna_seq)

def prepare_training_data(protein_file, output_txt, max_sequences=None):
    """Convert protein sequences to training format."""
    print(f"Converting protein sequences from {protein_file}...")
    
    sequences = []
    count = 0
    
    with open(output_txt, "w") as out:
        for record in SeqIO.parse(protein_file, "fasta"):
            if max_sequences and count >= max_sequences:
                break
            
            protein_seq = str(record.seq).upper()
            
            # Convert to DNA
            dna_seq = protein_to_dna(protein_seq)
            
            # Write as space-separated codons
            codons = [dna_seq[i:i+3] for i in range(0, len(dna_seq), 3)]
            if len(codons) > 0:
                out.write(" ".join(codons) + "\n")
                count += 1
                
                if count % 50 == 0:
                    print(f"  Processed {count} sequences...")
    
    print(f"Created training data with {count} sequences")
    return count

def main():
    """Main training function."""
    
    # 1. Load the model
    model_path = "./genslm_25M_local" 
    
    print("Loading GenSLM model...")
    tokenizer = GPT2Tokenizer.from_pretrained(model_path, local_files_only=True)
    tokenizer.pad_token = tokenizer.eos_token
    
    model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)
    
    # 2. Prepare training data
    protein_file = "ndh2_bacterial.fasta"
    train_file = "ndh2_bacterial_for_genslm.txt"
    
    # Convert protein to DNA
    num_sequences = prepare_training_data(protein_file, train_file, max_sequences=200)
    
    # Load sequences
    with open(train_file, "r") as f:
        sequences = [line.strip() for line in f if line.strip()]
    
    print(f"Loaded {len(sequences)} sequences for training")
    
    # Create dataset
    dataset = SequenceDataset(sequences, tokenizer, block_size=2048)
    
    # 3. Training setup
    data_collator = DataCollatorForLanguageModeling(tokenizer=tokenizer, mlm=False)
    
    training_args = TrainingArguments(
        output_dir="./ndh2_bacterial_checkpoints",
        num_train_epochs=10,
        per_device_train_batch_size=2,
        gradient_accumulation_steps=4,
        learning_rate=3e-5,  # Slightly lower for fine-tuning
        fp16=torch.cuda.is_available(),
        logging_steps=10,
        save_total_limit=3,
        save_steps=200,
        push_to_hub=False,
        report_to="none",
        overwrite_output_dir=True,
        warmup_steps=50,
        weight_decay=0.01
    )
    
    trainer = Trainer(
        model=model,
        args=training_args,
        train_dataset=dataset,
        data_collator=data_collator,
    )
    
    print("Starting training on bacterial NDH-2 sequences...")
    print(f"Training on {num_sequences} sequences")
    
    # Start training
    trainer.train()
    
    # Save the final model
    trainer.save_model("./ndh2_bacterial_final")
    tokenizer.save_pretrained("./ndh2_bacterial_final")
    
    print("Training complete!")
    print("Model saved to: ./ndh2_bacterial_final")

if __name__ == "__main__":
    # Import here to avoid issues if BioPython not available
    try:
        from Bio import SeqIO
    except ImportError:
        print("Installing BioPython...")
        import subprocess
        subprocess.check_call(["pip", "install", "biopython"])
        from Bio import SeqIO
    
    main()
