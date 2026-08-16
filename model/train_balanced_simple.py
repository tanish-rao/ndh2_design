#!/usr/bin/env python3
"""
Simple training that follows the exact original approach but with balanced dataset
This bypasses the tokenizer issues by using the same method as the original
"""
import os
import sys
import torch
import json
import random
from transformers import GPT2LMHeadModel, Trainer, TrainingArguments

# Add the parent directory to Python path
sys.path.insert(0, '/resnick/groups/shapirolab/trao2/ndh2_design')

def main():
    """Training following the exact original approach"""
    
    # Set seed for reproducibility
    random.seed(42)
    torch.manual_seed(42)
    
    # 1. Load model (same as original)
    model_path = "./genslm_25M_local"
    print("Loading GenSLM model...")
    
    model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)
    
    # Load vocabulary
    with open(f"{model_path}/vocab.json", "r") as f:
        vocab = json.load(f)
    
    print(f"Model vocab size: {model.config.vocab_size}")
    print(f"Vocabulary size: {len(vocab)}")
    
    # 2. Prepare data (convert protein to DNA codons)
    protein_file = "ndh2_training_balanced.fasta"
    
    print("Converting protein sequences to DNA codons...")
    
    # Codon table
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
    
    # Read and convert sequences
    sequences = []
    with open(protein_file, "r") as f:
        current_seq = ""
        for line in f:
            if line.startswith(">"):
                if current_seq:
                    # Convert to DNA
                    dna_seq = []
                    for aa in current_seq:
                        codons = codon_table.get(aa, ['TAA'])
                        if random.random() < 0.2 and len(codons) > 1:
                            codon = random.choice(codons[1:])
                        else:
                            codon = codons[0]
                        dna_seq.append(codon)
                    
                    # Convert to space-separated codons
                    dna = ''.join(dna_seq)
                    codons = " ".join([dna[i:i+3] for i in range(0, len(dna), 3)])
                    sequences.append(codons)
                current_seq = ""
            else:
                current_seq += line.strip()
        
        # Last sequence
        if current_seq:
            dna_seq = []
            for aa in current_seq:
                codons = codon_table.get(aa, ['TAA'])
                if random.random() < 0.2 and len(codons) > 1:
                    codon = random.choice(codons[1:])
                else:
                    codon = codons[0]
                dna_seq.append(codon)
            
            dna = ''.join(dna_seq)
            codons = " ".join([dna[i:i+3] for i in range(0, len(dna), 3)])
            sequences.append(codons)
    
    print(f"Converted {len(sequences)} sequences")
    
    # 3. Convert sequences to token IDs directly (bypassing tokenizer)
    print("Converting to token IDs...")
    
    unk_id = vocab.get("[UNK]", 0)
    cls_id = vocab.get("[CLS]", 1)
    sep_id = vocab.get("[SEP]", 2)
    pad_id = vocab.get("[PAD]", 3)
    
    tokenized_sequences = []
    max_length = 512  # Use shorter sequences to avoid issues
    
    for seq in sequences:
        tokens = seq.split()
        
        # Convert to IDs
        token_ids = []
        for token in tokens:
            if token in vocab:
                token_id = vocab[token]
                # Ensure token ID is valid
                if token_id < model.config.vocab_size:
                    token_ids.append(token_id)
                else:
                    token_ids.append(unk_id)
            else:
                token_ids.append(unk_id)
        
        # Add special tokens and truncate
        input_ids = [cls_id] + token_ids + [sep_id]
        if len(input_ids) > max_length:
            input_ids = input_ids[:max_length-1] + [sep_id]
        
        tokenized_sequences.append(input_ids)
    
    # 4. Create dataset
    from torch.utils.data import Dataset
    
    class DirectDataset(Dataset):
        def __init__(self, sequences):
            self.sequences = sequences
            
        def __len__(self):
            return len(self.sequences)
            
        def __getitem__(self, idx):
            input_ids = self.sequences[idx]
            return {
                'input_ids': torch.tensor(input_ids, dtype=torch.long),
                'attention_mask': torch.tensor([1] * len(input_ids), dtype=torch.long),
                'labels': torch.tensor(input_ids, dtype=torch.long)
            }
    
    dataset = DirectDataset(tokenized_sequences)
    print(f"Dataset created with {len(dataset)} sequences")
    
    # 5. Custom collator for padding
    def collate_fn(batch):
        max_len = max(len(item['input_ids']) for item in batch)
        
        input_ids = []
        attention_mask = []
        labels = []
        
        for item in batch:
            seq_len = len(item['input_ids'])
            padding = [pad_id] * (max_len - seq_len)
            
            input_ids.append(item['input_ids'].tolist() + padding)
            attention_mask.append(item['attention_mask'].tolist() + [0] * (max_len - seq_len))
            labels.append(item['labels'].tolist() + padding)
        
        return {
            'input_ids': torch.tensor(input_ids, dtype=torch.long),
            'attention_mask': torch.tensor(attention_mask, dtype=torch.long),
            'labels': torch.tensor(labels, dtype=torch.long)
        }
    
    # 6. Training setup (same as original)
    training_args = TrainingArguments(
        output_dir="./ndh2_balanced_checkpoints",
        num_train_epochs=10,  # Same as original
        per_device_train_batch_size=2,  # Same as original
        gradient_accumulation_steps=4,  # Same as original
        learning_rate=5e-5,  # Same as original
        fp16=torch.cuda.is_available(),  # Same as original
        logging_steps=10,  # Same as original
        save_total_limit=2,  # Same as original
        save_steps=500,  # Same as original - creates checkpoint-500, 1000, 1500, etc.
        push_to_hub=False,
        report_to="none",
        overwrite_output_dir=True,
    )
    
    trainer = Trainer(
        model=model,
        args=training_args,
        train_dataset=dataset,
        data_collator=collate_fn,
    )
    
    max_len = max(len(seq) for seq in tokenized_sequences)
    
    print("\nStarting training on balanced NDH-2 sequences...")
    print(f"Dataset: {len(dataset)} sequences")
    print(f"Max sequence length: {max_len}")
    print(f"Training epochs: {training_args.num_train_epochs}")
    print(f"Batch size: {training_args.per_device_train_batch_size}")
    print(f"Effective batch size: {training_args.per_device_train_batch_size * training_args.gradient_accumulation_steps}")
    
    trainer.train()
    
    # Save final model
    trainer.save_model("./ndh2_balanced_final")
    print("\nTraining complete!")
    print("Final model saved to ./ndh2_balanced_final")
    print("Checkpoints saved in ./ndh2_balanced_checkpoints/")
    print("\nExpected checkpoints: checkpoint-500, checkpoint-1000, checkpoint-1500, ...")
    print("Use the latest checkpoint (e.g., checkpoint-2000 or checkpoint-2500) for generation")

if __name__ == "__main__":
    main()
