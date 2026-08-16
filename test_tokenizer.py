#!/usr/bin/env python3
"""Test the tokenizer with a simple sequence"""
from transformers import GPT2Tokenizer

# Load tokenizer
tokenizer = GPT2Tokenizer.from_pretrained('./genslm_25M_local', local_files_only=True)
tokenizer.pad_token = "[PAD]"
tokenizer.eos_token = "[SEP]"

print(f"Vocab size: {len(tokenizer)}")
print(f"Pad token: {tokenizer.pad_token} (id: {tokenizer.pad_token_id})")
print(f"EOS token: {tokenizer.eos_token} (id: {tokenizer.eos_token_id})")

# Test with a simple sequence
test_seq = "ATG GCT GGT ATT"
print(f"\nTesting sequence: {test_seq}")

# Tokenize
encoded = tokenizer(test_seq, max_length=20, padding="max_length", return_tensors="pt")
print(f"Input IDs shape: {encoded['input_ids'].shape}")
print(f"Input IDs: {encoded['input_ids']}")
print(f"Attention mask: {encoded['attention_mask']}")

# Test decode
decoded = tokenizer.decode(encoded['input_ids'][0])
print(f"Decoded: {decoded}")
