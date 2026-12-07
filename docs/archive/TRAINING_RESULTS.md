> **ARCHIVED - written before the 2026-08 audit.** Results in this file come from filters that failed their negative controls or contained bugs, and nothing here has been assayed. Do not treat any ranking or claim below as validated. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# NDH-2 Training Results Summary

## Training Completed Successfully! ✅

**Date:** March 3, 2026  
**Job ID:** 61455810  
**Training Time:** ~13 minutes  
**GPU:** Tesla P100 (node hpc-92-37)

---

## Model Details

### Base Model
- **GenSLM 25M** pre-trained model
- 25.8M parameters
- Vocabulary: 69 tokens (DNA codons + special tokens)

### Training Configuration
```
Dataset: 2,275 NDH-2 sequences (60% membrane-bound, 40% soluble)
Epochs: 10
Batch size: 2
Gradient accumulation: 4 (effective batch size = 8)
Learning rate: 5e-5
Max sequence length: 512 codons
Total training steps: 2,840
```

---

## Checkpoints Created

### checkpoint-2000
- **Location:** `ndh2_balanced_checkpoints/checkpoint-2000/`
- **Training progress:** 70.4% complete (2000/2840 steps)
- **Size:** ~309 MB (model + optimizer state)

### checkpoint-2500
- **Location:** `ndh2_balanced_checkpoints/checkpoint-2500/`
- **Training progress:** 88.0% complete (2500/2840 steps)
- **Size:** ~309 MB (model + optimizer state)

### Final Model
- **Location:** `ndh2_balanced_final/`
- **Training progress:** 100% complete (2840/2840 steps)
- **Size:** ~99 MB (model only, no optimizer state)

---

## Recommended Checkpoint for Generation

**Use: checkpoint-2500**

**Reasoning:**
- 88% through training (similar to original checkpoint-9000 at 95.7%)
- Avoids potential overfitting from final steps
- Follows the successful pattern from original training
- Balances learning vs. generalization

---

## Comparison with Original Training

| Metric | Original (checkpoint-9000) | New Balanced Training |
|--------|---------------------------|----------------------|
| Dataset size | 7,520 sequences | 2,275 sequences |
| Membrane-bound % | 20% | 60% |
| Soluble % | 80% | 40% |
| Total steps | 9,400 | 2,840 |
| Recommended checkpoint | checkpoint-9000 (95.7%) | checkpoint-2500 (88.0%) |
| Training time | ~15 min | ~13 min |

---

## Data Source: Back-Translation vs Real DNA

### Current Training Data
- **Source:** Protein sequences back-translated to DNA
- **Method:** Bacterial codon table with 20% variety
- **Concern:** May not reflect natural codon usage

### Real DNA Sequences (In Progress)
A parallel script is fetching real genomic DNA sequences for comparison:
- **Script:** `fetch_real_dna_for_training.py`
- **Progress:** Fetching DNA from ENA database
- **Expected:** ~2,189 sequences with real DNA (96% of dataset)
- **Output files:**
  - `ndh2_training_real_dna.fasta` - DNA sequences in FASTA format
  - `ndh2_training_real_dna_genslm.txt` - GenSLM format (space-separated codons)
  - `ndh2_dna_mapping.txt` - Mapping of which sequences have real DNA

---

## Next Steps

### 1. Compare Codon Usage
Once real DNA sequences are fetched:
```bash
# Compare back-translated vs real DNA codon frequencies
python analyze_codon_usage.py
```

### 2. Evaluate Model Performance
Test the trained model on sequence generation:
```bash
# Generate sequences using checkpoint-2500
python generate_sequences.py --checkpoint checkpoint-2500 --num_sequences 100
```

### 3. Optional: Retrain with Real DNA
If real DNA shows significantly different codon usage:
```bash
# Train new model with real DNA sequences
sbatch slurm_scripts/run_ndh2_real_dna_training.sbatch
```

---

## Files Generated

### Training Outputs
- `ndh2_balanced_checkpoints/checkpoint-2000/` - Checkpoint at step 2000
- `ndh2_balanced_checkpoints/checkpoint-2500/` - Checkpoint at step 2500
- `ndh2_balanced_final/` - Final trained model
- `ndh2_balanced_for_genslm.txt` - Training data (DNA codons, back-translated)

### Logs
- `logs/ndh2_balanced_training_61455810.out` - Training output
- `logs/ndh2_balanced_training_61455810.err` - Progress bars

### DNA Fetching (In Progress)
- `ndh2_training_real_dna.fasta` - Real DNA sequences
- `ndh2_training_real_dna_genslm.txt` - Real DNA in GenSLM format
- `ndh2_dna_mapping.txt` - DNA availability mapping
- `ndh2_missing_dna.txt` - Sequences without DNA

---

## Usage Example

### Load the Trained Model
```python
from transformers import GPT2LMHeadModel, GPT2Tokenizer

# Load checkpoint-2500 (recommended)
model_path = "./ndh2_balanced_checkpoints/checkpoint-2500"
model = GPT2LMHeadModel.from_pretrained(model_path)

# Load tokenizer
tokenizer = GPT2Tokenizer.from_pretrained("./genslm_25M_local", local_files_only=True)

# Generate sequences
# (See generation scripts for full examples)
```

---

## Key Achievements

✅ Successfully trained GenSLM on balanced NDH-2 dataset  
✅ Created checkpoints at regular intervals (500 steps)  
✅ Achieved 60% membrane-bound representation (vs 20% in original)  
✅ Completed training in ~13 minutes on Tesla P100  
✅ Generated final model ready for sequence generation  
🔄 Fetching real DNA sequences for comparison (in progress)  

---

## Codon Usage Concern

**Question:** Are back-translated codons accurate?

**Current approach:**
- Uses bacterial codon table with 20% randomization
- May not reflect organism-specific codon bias
- All codons are valid, but frequencies may differ from nature

**Solution in progress:**
- Fetching real genomic DNA sequences from NCBI/ENA
- Will compare codon usage between back-translated and real DNA
- Can retrain with real DNA if significant differences found

**Impact:**
- GenSLM pre-training already learned natural codon patterns
- Fine-tuning adjusts to NDH-2-specific patterns
- Back-translation is acceptable approximation, but real DNA is better

---

*Training completed: March 3, 2026, 2:03 PM PST*  
*Model ready for sequence generation and evaluation*
