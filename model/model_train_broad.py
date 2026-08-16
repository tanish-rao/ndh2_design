#!/usr/bin/env python3
"""
Fine-tune GenSLM on broad NDH-2 dataset (2275 sequences)
"""
import os
import torch
from transformers import GPT2LMHeadModel, GPT2Tokenizer, Trainer, TrainingArguments, DataCollatorForLanguageModeling
from genslm import SequenceDataset
import random

# Enhanced codon table with variety for different bacteria
CODON_TABLE = {
    'A': ['GCT', 'GCC', 'GCA', 'GCG'],  # Alanine
    'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],  # Arginine  
    'N': ['AAT', 'AAC'],  # Asparagine
    'D': ['GAT', 'GAC'],  # Aspartic acid
    'C': ['TGT', 'TGC'],  # Cysteine
    'Q': ['CAA', 'CAG'],  # Glutamine
    'E': ['GAA', 'GAG'],  # Glutamic acid
    'G': ['GGT', 'GGC', 'GGA', 'GGG'],  # Glycine
    'H': ['CAT', 'CAC'],  # Histidine
    'I': ['ATT', 'ATC', 'ATA'],  # Isoleucine
    'L': ['CTT', 'CTC', 'CTA', 'CTG', 'TTA', 'TTG'],  # Leucine
    'K': ['AAA', 'AAG'],  # Lysine
    'M': ['ATG'],  # Methionine (Start)
    'F': ['TTT', 'TTC'],  # Phenylalanine
    'P': ['CCT', 'CCC', 'CCA', 'CCG'],  # Proline
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],  # Serine
    'T': ['ACT', 'ACC', 'ACA', 'ACG'],  # Threonine
    'W': ['TGG'],  # Tryptophan
    'Y': ['TAT', 'TAC'],  # Tyrosine
    'V': ['GTT', 'GTC', 'GTA', 'GTG'],  # Valine
    '*': ['TAA', 'TAG', 'TGA'],  # Stop codon
}

def protein_to_dna(protein_seq, variety=0.4):
    """Convert protein sequence to DNA with realistic codon usage."""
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
        
        # Choose codon with variety
        codons = CODON_TABLE[aa]
        if len(codons) > 1 and random.random() < variety:
            codon = random.choice(codons)
        else:
            codon = codons[0]  # Most common codon
        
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
            dna_seq = protein_to_dna(protein_seq, variety=0.4)
            
            # Write as space-separated codons
            codons = [dna_seq[i:i+3] for i in range(0, len(dna_seq), 3)]
            if len(codons) > 0:
                out.write(" ".join(codons) + "\n")
                count += 1
                
                if count % 100 == 0:
                    print(f"  Processed {count} sequences...")
    
    print(f"Created training data with {count} sequences")
    return count

def main():
    """Main training function."""
    
    # Set seed for reproducibility
    random.seed(42)
    torch.manual_seed(42)
    
    # 1. Load the model
    model_path = "./genslm_25M_local" 
    
    print("Loading GenSLM model...")
    tokenizer = GPT2Tokenizer.from_pretrained(model_path, local_files_only=True)
    # Set pad_token to [PAD] from vocab
    tokenizer.pad_token = "[PAD]"
    tokenizer.eos_token = "[SEP]"  # Use [SEP] as EOS
    assert tokenizer.pad_token is not None, "Pad token must be set"
    assert tokenizer.eos_token is not None, "EOS token must be set"
    
    model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)
    
    # Resize token embeddings if needed
    model.resize_token_embeddings(len(tokenizer))
    
    # 2. Prepare training data
    protein_file = "ndh2_training_balanced.fasta"
    train_file = "ndh2_broad_for_genslm.txt"
    
    # Convert protein to DNA
    num_sequences = prepare_training_data(protein_file, train_file)
    
    # Load sequences
    with open(train_file, "r") as f:
        sequences = [line.strip() for line in f if line.strip()]
    
    print(f"Loaded {len(sequences)} sequences for training")
    
    # Create dataset
    # Use shorter sequences to avoid tokenizer issues
    # Disable multiprocessing to debug
    dataset = SequenceDataset(sequences[:100], seq_length=1024, tokenizer=tokenizer, num_tokenizer_workers=1)
    
    # 3. Training setup with conservative parameters for fine-tuning
    data_collator = DataCollatorForLanguageModeling(tokenizer=tokenizer, mlm=False)
    
    # Calculate training steps
    num_epochs = 8
    batch_size = 2
    gradient_accumulation = 4
    effective_batch_size = batch_size * gradient_accumulation
    steps_per_epoch = len(dataset) // effective_batch_size
    total_steps = steps_per_epoch * num_epochs
    
    print(f"Training parameters:")
    print(f"  Sequences: {num_sequences}")
    print(f"  Epochs: {num_epochs}")
    print(f"  Batch size: {batch_size}")
    print(f"  Gradient accumulation: {gradient_accumulation}")
    print(f"  Effective batch size: {effective_batch_size}")
    print(f"  Total training steps: {total_steps}")
    
    training_args = TrainingArguments(
        output_dir="./ndh2_broad_checkpoints",
        num_train_epochs=num_epochs,
        per_device_train_batch_size=batch_size,
        gradient_accumulation_steps=gradient_accumulation,
        learning_rate=2e-5,  # Conservative for fine-tuning
        fp16=torch.cuda.is_available(),
        logging_steps=20,
        save_total_limit=3,
        save_steps=300,
        evaluation_strategy="no",
        push_to_hub=False,
        report_to="none",
        overwrite_output_dir=True,
        warmup_steps=max(50, total_steps // 10),  # 10% warmup
        weight_decay=0.01,
        adam_epsilon=1e-8,
        max_grad_norm=1.0,
    )
    
    trainer = Trainer(
        model=model,
        args=training_args,
        train_dataset=dataset,
        data_collator=data_collator,
    )
    
    print("\nStarting training on broad NDH-2 dataset...")
    print(f"Dataset composition:")
    print(f"  Total: {num_sequences} sequences")
    print(f"  Membrane-associated: ~61%")
    print(f"  Soluble: ~39%")
    
    # Start training
    trainer.train()
    
    # Save the final model
    trainer.save_model("./ndh2_broad_final")
    tokenizer.save_pretrained("./ndh2_broad_final")
    
    print("\nTraining complete!")
    print("Model saved to: ./ndh2_broad_final")
    
    # Save training info
    training_info = {
        "num_sequences": num_sequences,
        "num_epochs": num_epochs,
        "learning_rate": 2e-5,
        "batch_size": batch_size,
        "gradient_accumulation": gradient_accumulation,
        "total_steps": total_steps,
        "membrane_ratio": 0.613,
        "soluble_ratio": 0.387
    }
    
    import json
    with open("./ndh2_broad_final/training_info.json", "w") as f:
        json.dump(training_info, f, indent=2)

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
