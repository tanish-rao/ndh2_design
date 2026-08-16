import os
import sys
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer, Trainer, TrainingArguments, DataCollatorForLanguageModeling
from torch.utils.data import Dataset

print("=" * 60)
print("NDH-2 GenSLM Training Script")
print("=" * 60)

# Add genslm to path
sys.path.insert(0, os.path.dirname(__file__))

class SimpleSequenceDataset(Dataset):
    """Simple dataset for codon sequences"""
    def __init__(self, sequences, tokenizer, block_size=512):
        self.examples = []
        for seq in sequences:
            # Tokenize the space-separated codon sequence
            tokens = tokenizer.encode(seq, add_special_tokens=True)
            # Truncate if needed
            if len(tokens) > block_size:
                tokens = tokens[:block_size]
            self.examples.append({'input_ids': tokens})
    
    def __len__(self):
        return len(self.examples)
    
    def __getitem__(self, i):
        return {k: torch.tensor(v) for k, v in self.examples[i].items()}

# 1. Load the model and tokenizer
print("\n[1/5] Loading base GenSLM model...")
model_path = "./genslm_25M_local"

from transformers import GPT2Config, GPT2LMHeadModel, GPT2Tokenizer
import json

# Load config
with open(f"{model_path}/config.json") as f:
    config_dict = json.load(f)

config = GPT2Config(**config_dict)
model = GPT2LMHeadModel(config)
print(f"✓ Model initialized from config ({sum(p.numel() for p in model.parameters())/1e6:.1f}M parameters)")

# Create tokenizer from vocab
with open(f"{model_path}/vocab.json") as f:
    vocab = json.load(f)

tokenizer = GPT2Tokenizer(
    vocab_file=f"{model_path}/vocab.json",
    merges_file=f"{model_path}/merges.txt"
)
tokenizer.pad_token = tokenizer.eos_token
print(f"✓ Tokenizer loaded (vocab size: {len(tokenizer)})")

# 2. Load training data
print("\n[2/5] Loading NDH-2 training data...")
with open("ndh2_train.txt", "r") as f:
    sequences = [line.strip() for line in f if line.strip()]

print(f"✓ Loaded {len(sequences)} sequences")

# 3. Create dataset
print("\n[3/5] Preparing dataset...")
dataset = SimpleSequenceDataset(sequences, tokenizer, block_size=512)
print(f"✓ Dataset ready with {len(dataset)} examples")

# 4. Setup training
print("\n[4/5] Configuring training...")
data_collator = DataCollatorForLanguageModeling(tokenizer=tokenizer, mlm=False)

training_args = TrainingArguments(
    output_dir="./ndh2_genslm_checkpoints",
    num_train_epochs=10,
    per_device_train_batch_size=2,
    gradient_accumulation_steps=4,
    learning_rate=5e-5,
    fp16=torch.cuda.is_available(),
    logging_steps=10,
    save_total_limit=2,
    save_steps=500,
    push_to_hub=False,
    report_to="none",
    logging_dir="./logs",
)

trainer = Trainer(
    model=model,
    args=training_args,
    train_dataset=dataset,
    data_collator=data_collator,
)

print("✓ Trainer configured")

# 5. Train
print("\n[5/5] Starting training...")
print("=" * 60)
trainer.train()

# Save final model
print("\n" + "=" * 60)
print("Saving final model...")
trainer.save_model("./ndh2_final_model")
print("✓ Training complete! Model saved to ./ndh2_final_model")
print("=" * 60)
