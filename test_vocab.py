#!/usr/bin/env python3
"""Check which tokens are missing from vocab"""
from transformers import GPT2Tokenizer

# Load tokenizer
tokenizer = GPT2Tokenizer.from_pretrained('./genslm_25M_local', local_files_only=True)

# Load vocab
import json
with open('./genslm_25M_local/vocab.json', 'r') as f:
    vocab = json.load(f)

print(f"Vocab size: {len(vocab)}")
print("\nFirst 20 tokens in vocab:")
for i, (token, idx) in enumerate(list(vocab.items())[:20]):
    print(f"  {token}: {idx}")

# Test sequence
test_seq = "ATG GCT GGT ATT"
tokens = test_seq.split()

print(f"\nTesting tokens in: {test_seq}")
for token in tokens:
    if token in vocab:
        print(f"  ✓ {token}: {vocab[token]}")
    else:
        print(f"  ✗ {token}: NOT FOUND")

# Find some valid codons
valid_codons = [token for token in vocab if len(token) == 3 and all(c in 'ATCG' for c in token)]
print(f"\nFound {len(valid_codons)} valid DNA codons in vocab:")
print(f"  First 10: {valid_codons[:10]}")
