#!/usr/bin/env python3
"""Test the tokenizer without padding"""
from transformers import GPT2Tokenizer

# Load tokenizer
tokenizer = GPT2Tokenizer.from_pretrained('./genslm_25M_local', local_files_only=True)
tokenizer.pad_token = "[PAD]"
tokenizer.eos_token = "[SEP]"

# Test with a simple sequence
test_seq = "ATG GCT GGT ATT"
print(f"Testing sequence: {test_seq}")

# Test 1: No padding, no max_length
print("\nTest 1: No padding, no max_length")
encoded = tokenizer(test_seq)
print(f"Input IDs: {encoded['input_ids']}")
print(f"Attention mask: {encoded['attention_mask']}")

# Test 2: With max_length but no padding
print("\nTest 2: With max_length but no padding")
try:
    encoded = tokenizer(test_seq, max_length=20, truncation=True)
    print(f"Input IDs: {encoded['input_ids']}")
    print(f"Success!")
except Exception as e:
    print(f"Error: {e}")

# Test 3: Single token
print("\nTest 3: Single token")
try:
    encoded = tokenizer("ATG", padding="max_length", max_length=10)
    print(f"Input IDs: {encoded['input_ids']}")
    print(f"Success!")
except Exception as e:
    print(f"Error: {e}")
