import os
import torch
# These imports now point to the custom Zvyagin fork
from transformers import GPT2LMHeadModel, GPT2Tokenizer, Trainer, TrainingArguments, DataCollatorForLanguageModeling
from genslm import SequenceDataset

# 1. Bypassing the network issues with your local download
model_path = "./genslm_25M_local" 

print("Loading GenSLM with custom transformer logic...")
# Use the local files you downloaded earlier
tokenizer = GPT2Tokenizer.from_pretrained(model_path, local_files_only=True)
tokenizer.pad_token = tokenizer.eos_token

# The custom fork handles the weight loading into the modified GPT2 architecture
model = GPT2LMHeadModel.from_pretrained(model_path, local_files_only=True)

# 2. Prep the Dataset
# Use the SequenceDataset from the genslm package to handle codon formatting
with open("ndh2_train.txt", "r") as f:
    sequences = [line.strip() for line in f if line.strip()]

# 2048 is the native context length for the 25M model
dataset = SequenceDataset(sequences, tokenizer, block_size=2048)

# 3. Fine-Tuning Setup
data_collator = DataCollatorForLanguageModeling(tokenizer=tokenizer, mlm=False)

training_args = TrainingArguments(
    output_dir="./ndh2_genslm_checkpoints",
    num_train_epochs=10,
    per_device_train_batch_size=2,      # Small batch for VRAM safety
    gradient_accumulation_steps=4,      # Effective batch size of 8
    learning_rate=5e-5,
    fp16=torch.cuda.is_available(),    # Use mixed precision on cluster GPUs
    logging_steps=10,
    save_total_limit=2,
    save_steps=500,
    push_to_hub=False,
    report_to="none"
)

trainer = Trainer(
    model=model,
    args=training_args,
    train_dataset=dataset,
    data_collator=data_collator,
)

print("Starting training on NDH-2 sequences...")
trainer.train()
trainer.save_model("./ndh2_final_model")