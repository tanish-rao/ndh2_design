#!/usr/bin/env python3
"""
Training script that mirrors the original approach but uses the new balanced dataset
This follows the exact same methodology as model_train.py that created checkpoint-9000
"""
import os
import sys
import torch
from transformers import GPT2LMHeadModel, GPT2Tokenizer, Trainer, TrainingArguments, DataCollatorForLanguageModeling

# Add the parent directory to Python path to import genslm
sys.path.insert(0, '/resnick/groups/shapirolab/trao2/ndh2_design')

def main():
    """Main training function following the original approach"""
    
    # 1. Load the model (same as original)
    model_path = "./genslm_25M_local" 
    
    print("Loading GenSLM model...")
    # Use the local model files
    tokenizer = GPT2Tokenizer.from_pretrained(model_path, local_files_only=True)
    
    # Fix tokenizer issues by setting proper tokens
    # Check what special tokens are available in the vocab
    vocab = tokenizer.get_vocab()
    print(f"Vocab size: {len(vocab)}")
    
    # Set special tokens based on what's available in the vocab
    if "[PAD]" in vocab:
        tokenizer.pad_token = "[PAD]"
    elif "<|pad|>" in vocab:
        tokenizer.pad_token = "<|pad|>"
    else:
        # Use eos_token as pad_token if no pad token
        tokenizer.pad_token = tokenizer.eos_token
    
    print(f"Pad token: {tokenizer.pad_token} (ID: {tokenizer.pad_token_id})")
    print(f"EOS token: {tokenizer.eos_token} (ID: {tokenizer.eos_token_id})")
    
    model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)
    
    # Resize embeddings if needed
    if len(tokenizer) != model.config.vocab_size:
        print(f"Resizing model embeddings from {model.config.vocab_size} to {len(tokenizer)}")
        model.resize_token_embeddings(len(tokenizer))
    
    # 2. Prepare the Dataset (using new balanced data)
    # Convert our protein FASTA to the DNA codon format expected by genslm
    protein_file = "ndh2_training_balanced.fasta"
    train_file = "ndh2_balanced_for_genslm.txt"
    
    print("Converting protein sequences to DNA codons...")
    # Define the protein to DNA conversion function here
    def protein_to_dna(protein_seq, variety=0.2):
        """Convert protein sequence to DNA using bacterial codon table"""
        # Enhanced codon table with more variety
        codon_table = {
            'A': ['GCT', 'GCC', 'GCA', 'GCC'],
            'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
            'N': ['AAT', 'AAC'],
            'D': ['GAT', 'GAC'],
            'C': ['TGT', 'TGC'],
            'Q': ['CAA', 'CAG'],
            'E': ['GAA', 'GAG'],
            'G': ['GGT', 'GGC', 'GGA', 'GGG'],
            'H': ['CAT', 'CAC'],
            'I': ['ATT', 'ATC', 'ATA'],
            'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],
            'K': ['AAA', 'AAG'],
            'M': ['ATG'],
            'F': ['TTT', 'TTC'],
            'P': ['CCT', 'CCC', 'CCA', 'CCG'],
            'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],
            'T': ['ACT', 'ACC', 'ACA', 'ACG'],
            'W': ['TGG'],
            'Y': ['TAT', 'TAC'],
            'V': ['GTT', 'GTC', 'GTA', 'GTG'],
            'X': ['TAA']  # Stop codon for unknown
        }
        
        import random
        dna_seq = []
        for aa in protein_seq:
            codons = codon_table.get(aa, ['TAA'])
            # Add variety by not always using the first codon
            if random.random() < variety and len(codons) > 1:
                codon = random.choice(codons[1:])
            else:
                codon = codons[0]
            dna_seq.append(codon)
        return ''.join(dna_seq)
    
    sequences = []
    with open(protein_file, "r") as f:
        current_seq = ""
        for line in f:
            if line.startswith(">"):
                if current_seq:
                    # Convert to DNA and add as space-separated codons
                    dna = protein_to_dna(current_seq, variety=0.2)
                    codons = " ".join([dna[i:i+3] for i in range(0, len(dna), 3)])
                    sequences.append(codons)
                current_seq = ""
            else:
                current_seq += line.strip()
        
        # Don't forget the last sequence
        if current_seq:
            dna = protein_to_dna(current_seq, variety=0.2)
            codons = " ".join([dna[i:i+3] for i in range(0, len(dna), 3)])
            sequences.append(codons)
    
    # Save the converted sequences
    with open(train_file, "w") as f:
        for seq in sequences:
            f.write(seq + "\n")
    
    print(f"Converted {len(sequences)} sequences to DNA codon format")
    
    # 3. Create dataset using genslm.SequenceDataset (same as original)
    # Use the same block_size as original: 2048
    try:
        from genslm import SequenceDataset
        print("Using genslm.SequenceDataset...")
        dataset = SequenceDataset(sequences, tokenizer, seq_length=2048)
    except Exception as e:
        print(f"Error with genslm.SequenceDataset: {e}")
        print("Falling back to simple dataset...")
        
        # Fallback: simple dataset without genslm
        from torch.utils.data import Dataset
        
        class SimpleDataset(Dataset):
            def __init__(self, sequences, tokenizer, max_length=2048):
                self.sequences = sequences
                self.tokenizer = tokenizer
                self.max_length = max_length
                
            def __len__(self):
                return len(self.sequences)
                
            def __getitem__(self, idx):
                text = self.sequences[idx]
                
                # Tokenize
                encoding = self.tokenizer(
                    text,
                    truncation=True,
                    max_length=self.max_length,
                    padding=False,
                    return_tensors=None
                )
                
                # Ensure we have valid token IDs
                input_ids = encoding['input_ids']
                if max(input_ids) >= len(tokenizer):
                    # Filter out invalid tokens
                    valid_ids = [i for i in input_ids if i < len(tokenizer)]
                    input_ids = valid_ids[:self.max_length-2]
                    # Add special tokens
                    input_ids = [tokenizer.bos_token_id if tokenizer.bos_token_id else 1] + input_ids + [tokenizer.eos_token_id if tokenizer.eos_token_id else 2]
                
                return {
                    'input_ids': input_ids,
                    'attention_mask': [1] * len(input_ids)
                }
        
        dataset = SimpleDataset(sequences, tokenizer, max_length=2048)
    
    print(f"Dataset created with {len(dataset)} sequences")
    
    # 4. Training setup (same parameters as original)
    data_collator = DataCollatorForLanguageModeling(tokenizer=tokenizer, mlm=False)
    
    training_args = TrainingArguments(
        output_dir="./ndh2_balanced_checkpoints",
        num_train_epochs=10,  # Same as original
        per_device_train_batch_size=2,  # Same as original
        gradient_accumulation_steps=4,  # Same as original
        learning_rate=5e-5,  # Same as original
        fp16=torch.cuda.is_available(),  # Same as original
        logging_steps=10,  # Same as original
        save_total_limit=2,  # Same as original
        save_steps=500,  # Same as original - this creates checkpoint-500, checkpoint-1000, etc.
        push_to_hub=False,
        report_to="none",
        overwrite_output_dir=True,
    )
    
    trainer = Trainer(
        model=model,
        args=training_args,
        train_dataset=dataset,
        data_collator=data_collator,
    )
    
    print("Starting training on balanced NDH-2 sequences...")
    print(f"Dataset: {len(dataset)} sequences")
    print(f"Training epochs: {training_args.num_train_epochs}")
    print(f"Batch size: {training_args.per_device_train_batch_size}")
    print(f"Gradient accumulation: {training_args.gradient_accumulation_steps}")
    print(f"Effective batch size: {training_args.per_device_train_batch_size * training_args.gradient_accumulation_steps}")
    
    trainer.train()
    
    # Save final model
    trainer.save_model("./ndh2_balanced_final")
    print("Training complete! Model saved to ./ndh2_balanced_final")
    print("Checkpoints saved in ./ndh2_balanced_checkpoints/")

if __name__ == "__main__":
    main()
