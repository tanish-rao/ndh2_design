#!/usr/bin/env python3
"""Test the tokenizer with different parameters"""
from transformers import GPT2Tokenizer

# Load tokenizer
tokenizer = GPT2Tokenizer.from_pretrained('./genslm_25M_local', local_files_only=True)
tokenizer.pad_token = "[PAD]"
tokenizer.eos_token = "[SEP]"

# Test with a simple sequence
test_seq = "ATG GCT GGT ATT"
print(f"Testing sequence: {test_seq}")

# Test 1: No tensors
print("\nTest 1: No return_tensors")
encoded = tokenizer(test_seq, max_length=20, padding="max_length")
print(f"Input IDs: {encoded['input_ids']}")
print(f"Attention mask: {encoded['attention_mask']}")

# Test 2: With tensors
print("\nTest 2: With return_tensors='pt'")
try:
    encoded = tokenizer(test_seq, max_length=20, padding="max_length", return_tensors="pt")
    print(f"Input IDs shape: {encoded['input_ids'].shape}")
    print(f"Success!")
except Exception as e:
    print(f"Error: {e}")

# Test 3: Individual tokens
print("\nTest 3: Individual tokens")
for token in test_seq.split():
    encoded = tokenizer(token, return_tensors="pt")
    print(f"  {token}: {encoded['input_ids'].tolist()}")
