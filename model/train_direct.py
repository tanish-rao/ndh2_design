#!/usr/bin/env python3
"""
Direct training without complex tokenizer
"""
import os
import torch
import json
from transformers import GPT2LMHeadModel, Trainer, TrainingArguments
from torch.utils.data import Dataset
import random

class DirectDataset(Dataset):
    """Dataset that directly uses token IDs"""
    def __init__(self, sequences, vocab, max_length=512):
        self.vocab = vocab
        self.max_length = max_length
        
        # Convert sequences to token IDs
        self.data = []
        unk_id = vocab.get("[UNK]", 0)
        
        for seq in sequences:
            tokens = seq.split()
            token_ids = []
            
            for token in tokens:
                token_id = vocab.get(token, unk_id)
                if token_id < len(vocab):  # Ensure valid ID
                    token_ids.append(token_id)
            
            # Add special tokens
            input_ids = [vocab.get("[CLS]", 1)] + token_ids + [vocab.get("[SEP]", 2)]
            
            # Truncate if needed
            if len(input_ids) > max_length:
                input_ids = input_ids[:max_length-1] + [vocab.get("[SEP]", 2)]
            
            self.data.append(input_ids)
    
    def __len__(self):
        return len(self.data)
    
    def __getitem__(self, idx):
        input_ids = self.data[idx]
        
        # Create attention mask
        attention_mask = [1] * len(input_ids)
        
        return {
            "input_ids": torch.tensor(input_ids, dtype=torch.long),
            "attention_mask": torch.tensor(attention_mask, dtype=torch.long),
            "labels": torch.tensor(input_ids, dtype=torch.long)  # For language modeling
        }

def collate_fn(batch):
    """Custom collate function to pad sequences"""
    max_len = max(len(item["input_ids"]) for item in batch)
    
    input_ids = []
    attention_mask = []
    labels = []
    
    pad_id = 3  # [PAD] token ID
    
    for item in batch:
        # Pad sequences
        seq_len = len(item["input_ids"])
        padding = [pad_id] * (max_len - seq_len)
        
        input_ids.append(item["input_ids"].tolist() + padding)
        attention_mask.append(item["attention_mask"].tolist() + [0] * (max_len - seq_len))
        labels.append(item["labels"].tolist() + padding)
    
    return {
        "input_ids": torch.tensor(input_ids, dtype=torch.long),
        "attention_mask": torch.tensor(attention_mask, dtype=torch.long),
        "labels": torch.tensor(labels, dtype=torch.long)
    }

def main():
    """Direct training function"""
    
    # Set seed
    random.seed(42)
    torch.manual_seed(42)
    
    # Load model
    model_path = "./genslm_25M_local"
    print("Loading model...")
    model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)
    
    # Load vocabulary
    with open("./genslm_25M_local/vocab.json", "r") as f:
        vocab = json.load(f)
    
    print(f"Model vocab size: {model.config.vocab_size}")
    print(f"Vocabulary size: {len(vocab)}")
    
    # Load sequences
    with open("ndh2_broad_for_genslm.txt", "r") as f:
        sequences = [line.strip() for line in f if line.strip()]
    
    print(f"Loaded {len(sequences)} sequences")
    
    # Use a subset for testing
    sequences = sequences[:100]
    print(f"Using {len(sequences)} sequences for testing")
    
    # Create dataset
    dataset = DirectDataset(sequences, vocab, max_length=256)
    
    print(f"Dataset created with {len(dataset)} sequences")
    
    # Test first sample
    sample = dataset[0]
    print(f"Sample input_ids shape: {sample['input_ids'].shape}")
    print(f"Max token ID: {sample['input_ids'].max().item()}")
    print(f"Model vocab size: {model.config.vocab_size}")
    
    if sample['input_ids'].max().item() >= model.config.vocab_size:
        print("ERROR: Token ID exceeds model vocabulary size!")
        # Filter out invalid tokens
        valid_vocab = {k: v for k, v in vocab.items() if v < model.config.vocab_size}
        print(f"Filtered vocab size: {len(valid_vocab)}")
        dataset = DirectDataset(sequences, valid_vocab, max_length=256)
    
    # Training arguments
    training_args = TrainingArguments(
        output_dir="./direct_training",
        num_train_epochs=1,
        per_device_train_batch_size=2,
        gradient_accumulation_steps=4,
        learning_rate=5e-5,
        fp16=torch.cuda.is_available(),
        logging_steps=10,
        save_steps=100,
        save_total_limit=2,
        overwrite_output_dir=True,
        report_to="none",
    )
    
    # Trainer
    trainer = Trainer(
        model=model,
        args=training_args,
        train_dataset=dataset,
        data_collator=collate_fn,
    )
    
    print("\nStarting training...")
    trainer.train()
    
    print("Training complete!")
    
    # Save model
    trainer.save_model("./ndh2_direct_trained")
    print("Model saved to ./ndh2_direct_trained")

if __name__ == "__main__":
    main()
