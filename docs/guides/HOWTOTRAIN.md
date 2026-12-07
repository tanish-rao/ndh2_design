# How to Train GenSLM for NDH-2 Sequence Generation

This document provides a complete guide for training the GenSLM model on NDH-2 sequences, including environment setup, data preparation, and training procedures.

## Table of Contents
1. [Environment Setup](#environment-setup)
2. [Data Preparation](#data-preparation)
3. [Training Process](#training-process)
4. [Monitoring Training](#monitoring-training)
5. [Using Trained Models](#using-trained-models)
6. [Troubleshooting](#troubleshooting)

---

## Environment Setup

### Conda Environment
We use the `my_esmfold` conda environment which has all necessary dependencies:

```bash
conda activate my_esmfold
```

**Key packages installed:**
- `transformers` (Hugging Face)
- `torch` (PyTorch with CUDA support)
- `h5py`
- `natsort`
- `pydantic` and `pydantic-settings`
- `biopython`

### GenSLM Module
The GenSLM module is located locally at `/resnick/groups/shapirolab/trao2/ndh2_design/genslm/`

**Important:** Add to PYTHONPATH before running:
```bash
export PYTHONPATH=/resnick/groups/shapirolab/trao2/ndh2_design:$PYTHONPATH
```

### Pre-trained Model
Base model: `genslm_25M_local/` (25M parameter GenSLM model)
- Location: `/resnick/groups/shapirolab/trao2/ndh2_design/genslm_25M_local/`
- Vocabulary: 69 tokens (DNA codons + special tokens)
- Special tokens: `[UNK]`, `[CLS]`, `[SEP]`, `[PAD]`, `[MASK]`

---

## Data Preparation

### Input Format
Training requires protein sequences in FASTA format, which are converted to DNA codon sequences.

**Example workflow:**

1. **Collect NDH-2 sequences** (e.g., from UniProt)
   - Use `broad_ndh2_search.py` to search and filter sequences
   - Creates balanced dataset with membrane-bound and soluble variants

2. **Protein FASTA format:**
   ```
   >UniProt_ID|Description
   MTTPLKKIVIVGGGAGGLEMATQLGHKLGRKKKAK...
   >Another_ID|Description
   MAQDRKKVLVLGAGYAGLQTVTKLQKAISTEEAEI...
   ```

3. **Conversion to DNA codons** (done automatically by training script)
   - Protein → DNA using bacterial codon table
   - Output: space-separated codons (e.g., "ATG GCT GGT ATT...")
   - Codon variety: 20% randomization for natural variation

### Dataset Statistics

**Original Dataset (checkpoint-9000):**
- 7,520 sequences
- 80% soluble, 20% membrane-bound
- File: `reference_data_old/ndh2_train.txt`

**Balanced Dataset (current):**
- 2,275 sequences
- 60% membrane-bound, 40% soluble
- File: `ndh2_training_balanced.fasta`

---

## Training Process

### Training Script
**Location:** `model/train_balanced_simple.py`

This script:
1. Loads the GenSLM 25M base model
2. Converts protein sequences to DNA codons
3. Tokenizes sequences using the GenSLM vocabulary
4. Trains the model using Hugging Face Trainer

### Training Parameters
These match the original successful training:

```python
num_train_epochs = 10
per_device_train_batch_size = 2
gradient_accumulation_steps = 4  # Effective batch size = 8
learning_rate = 5e-5
max_sequence_length = 512  # tokens (codons)
save_steps = 500  # Save checkpoint every 500 steps
save_total_limit = 2  # Keep only last 2 checkpoints
fp16 = True  # Mixed precision training (GPU only)
```

### SLURM Submission

**Script:** `slurm_scripts/run_ndh2_balanced_training.sbatch`

**Resource requirements:**
- Partition: `gpu`
- GPUs: 1 (Tesla P100 or better)
- Memory: 64GB
- CPUs: 8
- Time: 24 hours (actual: ~15 minutes for 2,275 sequences)

**Submit training:**
```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design
sbatch slurm_scripts/run_ndh2_balanced_training.sbatch
```

**Check job status:**
```bash
squeue -u $USER
```

---

## Monitoring Training

### Log Files
Logs are saved in `logs/` directory:
- `ndh2_balanced_training_<JOBID>.out` - Standard output
- `ndh2_balanced_training_<JOBID>.err` - Progress bars and warnings

**View progress:**
```bash
# Check output
tail -f logs/ndh2_balanced_training_<JOBID>.out

# Check training progress (shows step count)
tail -f logs/ndh2_balanced_training_<JOBID>.err
```

### Checkpoints
Checkpoints are saved in `ndh2_balanced_checkpoints/`:
- `checkpoint-500/` - After 500 training steps
- `checkpoint-1000/` - After 1000 training steps
- `checkpoint-1500/` - After 1500 training steps
- etc.

**Each checkpoint contains:**
- `pytorch_model.bin` - Model weights (~103 MB)
- `optimizer.pt` - Optimizer state (~206 MB)
- `config.json` - Model configuration
- `trainer_state.json` - Training state
- `scheduler.pt` - Learning rate scheduler state

### Training Progress
For 2,275 sequences with 10 epochs:
- Total steps: ~2,840
- Checkpoint every 500 steps
- Expected checkpoints: 500, 1000, 1500, 2000, 2500
- Training time: ~15 minutes on Tesla P100

---

## Using Trained Models

### Final Model Location
After training completes:
- Final model: `ndh2_balanced_final/`
- Last checkpoint: `ndh2_balanced_checkpoints/checkpoint-<LAST_STEP>/`

### Recommended Checkpoint
For generation, use a checkpoint near the end of training but before potential overfitting:
- **Original approach:** checkpoint-9000 (out of 9,400 steps = 95.7% complete)
- **For balanced dataset:** checkpoint-2500 or checkpoint-2000 (out of ~2,840 steps)

### Loading for Generation
```python
from transformers import GPT2LMHeadModel, GPT2Tokenizer

# Load from checkpoint
model_path = "./ndh2_balanced_checkpoints/checkpoint-2500"
model = GPT2LMHeadModel.from_pretrained(model_path)
tokenizer = GPT2Tokenizer.from_pretrained("./genslm_25M_local", local_files_only=True)
```

---

## Troubleshooting

### Common Issues

#### 1. **Tokenizer Errors**
**Problem:** `TypeError: '<' not supported between instances of 'NoneType' and 'int'`

**Solution:** The GenSLM tokenizer has specific requirements. Use the direct tokenization approach in `train_balanced_simple.py` which bypasses the standard tokenizer and directly converts codons to token IDs.

#### 2. **Import Errors**
**Problem:** `ModuleNotFoundError: No module named 'genslm'`

**Solution:** Ensure PYTHONPATH is set:
```bash
export PYTHONPATH=/resnick/groups/shapirolab/trao2/ndh2_design:$PYTHONPATH
```

#### 3. **Pydantic Errors**
**Problem:** `PydanticUserError` about deprecated validators

**Solution:** Already fixed in `genslm/config.py`:
- Changed import to `pydantic_settings`
- Added `skip_on_failure=True` to `@root_validator` decorators

#### 4. **CUDA Out of Memory**
**Problem:** GPU runs out of memory during training

**Solutions:**
- Reduce `per_device_train_batch_size` (currently 2)
- Reduce `max_sequence_length` (currently 512)
- Use gradient checkpointing (add to training args)

#### 5. **Job Fails Immediately**
**Problem:** SLURM job completes without training

**Check:**
- Conda environment is activated correctly
- PYTHONPATH is set in SLURM script
- Input files exist (`ndh2_training_balanced.fasta`)
- GPU is available on the node

---

## File Structure

```
ndh2_design/
├── genslm/                          # GenSLM module (local)
│   ├── __init__.py
│   ├── dataset.py
│   ├── config.py
│   └── ...
├── genslm_25M_local/                # Pre-trained base model
│   ├── pytorch_model.bin
│   ├── config.json
│   ├── vocab.json
│   └── ...
├── model/                           # Training scripts
│   ├── train_balanced_simple.py    # Main training script
│   ├── model_train.py              # Original training script
│   └── ...
├── slurm_scripts/                   # SLURM job scripts
│   └── run_ndh2_balanced_training.sbatch
├── logs/                            # Training logs
│   └── ndh2_balanced_training_*.{out,err}
├── ndh2_training_balanced.fasta     # Input protein sequences
├── ndh2_balanced_checkpoints/       # Training checkpoints
│   ├── checkpoint-500/
│   ├── checkpoint-1000/
│   └── ...
└── ndh2_balanced_final/             # Final trained model
```

---

## Training Comparison

### Original Training (checkpoint-9000)
- **Purpose:** General NDH-2 sequence generation
- **Dataset:** 7,520 sequences (80% soluble)
- **Result:** Generates mostly soluble NDH-2 variants
- **Location:** `checkpoints/checkpoint-9000/`

### Balanced Training (New)
- **Purpose:** Membrane-bound NDH-2 sequence generation
- **Dataset:** 2,275 sequences (60% membrane-bound)
- **Result:** Should generate more membrane-bound variants
- **Location:** `ndh2_balanced_checkpoints/checkpoint-XXXX/`

---

## Quick Start Guide

**To train a new model:**

1. **Prepare your data:**
   ```bash
   # Create balanced FASTA file with your sequences
   # File: ndh2_training_balanced.fasta
   ```

2. **Activate environment:**
   ```bash
   conda activate my_esmfold
   ```

3. **Submit training job:**
   ```bash
   cd /resnick/groups/shapirolab/trao2/ndh2_design
   sbatch slurm_scripts/run_ndh2_balanced_training.sbatch
   ```

4. **Monitor progress:**
   ```bash
   # Get job ID from sbatch output
   tail -f logs/ndh2_balanced_training_<JOBID>.err
   ```

5. **Check checkpoints:**
   ```bash
   ls -la ndh2_balanced_checkpoints/
   ```

6. **Use trained model:**
   ```python
   # Load checkpoint-2500 or final model
   model = GPT2LMHeadModel.from_pretrained("./ndh2_balanced_checkpoints/checkpoint-2500")
   ```

---

## Notes

- Training is deterministic (seed=42) for reproducibility
- Checkpoints include full training state (can resume if interrupted)
- GPU training is ~100x faster than CPU
- Model size: ~100 MB per checkpoint
- Disk space needed: ~500 MB for all checkpoints + final model

---

## Contact & References

**Original GenSLM Paper:** [Add citation if available]

**Training methodology:** Based on successful checkpoint-9000 training from February 2026

**For questions:** Refer to this document or check training logs in `logs/` directory

---

*Last updated: March 3, 2026*
*Training script: `model/train_balanced_simple.py`*
*SLURM script: `slurm_scripts/run_ndh2_balanced_training.sbatch`*
