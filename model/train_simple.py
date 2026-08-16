#!/usr/bin/env python3
"""
Simple training script that mirrors the original working approach
"""
import os
import torch
from transformers import GPT2LMHeadModel, GPT2Tokenizer, Trainer, TrainingArguments, DataCollatorForLanguageModeling
from torch.utils.data import Dataset
import random

class SimpleTextDataset(Dataset):
    """Simple dataset for text sequences"""
    def __init__(self, sequences, tokenizer, max_length=1024):
        self.tokenizer = tokenizer
        self.sequences = sequences
        self.max_length = max_length
        
    def __len__(self):
        return len(self.sequences)
    
    def __getitem__(self, idx):
        text = self.sequences[idx]
        
        # Tokenize the text
        encoding = self.tokenizer(
            text,
            truncation=True,
            max_length=self.max_length,
            padding=False,  # Don't pad here, let the collator do it
            return_tensors=None
        )
        
        return encoding

def main():
    """Simple training function"""
    
    # Set seed
    random.seed(42)
    torch.manual_seed(42)
    
    # Load model
    model_path = "./genslm_25M_local"
    print("Loading model...")
    
    # Try to load as a regular GPT2 model
    model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)
    
    # Create a simple tokenizer
    tokenizer = GPT2Tokenizer.from_pretrained('gpt2')
    tokenizer.pad_token = tokenizer.eos_token
    
    # Load sequences
    with open("ndh2_broad_for_genslm.txt", "r") as f:
        sequences = [line.strip() for line in f if line.strip()]
    
    print(f"Loaded {len(sequences)} sequences")
    
    # Use a subset for testing
    sequences = sequences[:100]
    print(f"Using {len(sequences)} sequences for testing")
    
    # Create dataset
    dataset = SimpleTextDataset(sequences, tokenizer, max_length=512)
    
    # Data collator
    data_collator = DataCollatorForLanguageModeling(
        tokenizer=tokenizer,
        mlm=False,
        pad_to_multiple_of=None
    )
    
    # Training arguments
    training_args = TrainingArguments(
        output_dir="./test_training",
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
        data_collator=data_collator,
    )
    
    print("Starting training...")
    trainer.train()
    
    print("Training complete!")

if __name__ == "__main__":
    main()
