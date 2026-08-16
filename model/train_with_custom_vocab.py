#!/usr/bin/env python3
"""
Training with custom vocabulary that matches the model
"""
import os
import torch
import json
from transformers import GPT2LMHeadModel, GPT2Tokenizer, Trainer, TrainingArguments, DataCollatorForLanguageModeling
from torch.utils.data import Dataset
import random

class CustomTokenizer(GPT2Tokenizer):
    """Custom tokenizer for DNA codons"""
    def __init__(self, vocab_file, **kwargs):
        super().__init__(vocab_file, merges_file="", **kwargs)
        self.pad_token = "[PAD]"
        self.eos_token = "[SEP]"
        self.bos_token = "[CLS]"
        self.unk_token = "[UNK]"
        
    def build_inputs_with_special_tokens(self, token_ids_0, token_ids_1=None):
        # Add [CLS] at start and [SEP] at end
        output = [self.bos_token_id] + token_ids_0 + [self.eos_token_id]
        return output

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
        
        # Convert to tokens
        tokens = text.split()
        
        # Convert to IDs
        token_ids = []
        for token in tokens:
            if token in self.tokenizer.get_vocab():
                token_ids.append(self.tokenizer.get_vocab()[token])
            else:
                token_ids.append(self.tokenizer.unk_token_id)
        
        # Add special tokens
        input_ids = self.tokenizer.build_inputs_with_special_tokens(token_ids)
        
        # Truncate if too long
        if len(input_ids) > self.max_length:
            input_ids = input_ids[:self.max_length-1] + [self.tokenizer.eos_token_id]
        
        # Create attention mask
        attention_mask = [1] * len(input_ids)
        
        return {
            "input_ids": input_ids,
            "attention_mask": attention_mask
        }

def main():
    """Training function"""
    
    # Set seed
    random.seed(42)
    torch.manual_seed(42)
    
    # Load model
    model_path = "./genslm_25M_local"
    print("Loading model...")
    model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)
    
    # Create custom tokenizer
    tokenizer = CustomTokenizer("./genslm_25M_local/vocab.json")
    
    # Check vocab size matches model
    print(f"Tokenizer vocab size: {len(tokenizer)}")
    print(f"Model vocab size: {model.config.vocab_size}")
    
    if len(tokenizer) != model.config.vocab_size:
        print("WARNING: Vocab sizes don't match!")
        print(f"Resizing model embeddings from {model.config.vocab_size} to {len(tokenizer)}")
        model.resize_token_embeddings(len(tokenizer))
    
    # Load sequences
    with open("ndh2_broad_for_genslm.txt", "r") as f:
        sequences = [line.strip() for line in f if line.strip()]
    
    print(f"Loaded {len(sequences)} sequences")
    
    # Use a subset for testing
    sequences = sequences[:100]
    print(f"Using {len(sequences)} sequences for testing")
    
    # Test tokenization
    print("\nTesting tokenization...")
    test_seq = sequences[0]
    print(f"Test sequence: {test_seq[:50]}...")
    
    tokens = test_seq.split()[:5]
    print(f"First 5 tokens: {tokens}")
    
    token_ids = [tokenizer.get_vocab().get(t, tokenizer.unk_token_id) for t in tokens]
    print(f"Token IDs: {token_ids}")
    
    # Create dataset
    dataset = SimpleTextDataset(sequences, tokenizer, max_length=512)
    
    # Test dataset
    sample = dataset[0]
    print(f"\nSample input_ids length: {len(sample['input_ids'])}")
    print(f"Sample input_ids (first 10): {sample['input_ids'][:10]}")
    print(f"Max token ID in sample: {max(sample['input_ids'])}")
    print(f"Model vocab size: {model.config.vocab_size}")
    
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
    
    print("\nStarting training...")
    trainer.train()
    
    print("Training complete!")

if __name__ == "__main__":
    main()
