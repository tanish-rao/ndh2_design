# NDH-2 Protein Design with GenSLM

This project uses GenSLM (Generative Sequence Language Model) to design novel NDH-2 (NADH:quinone oxidoreductase) variants for L. plantarum with potentially improved electron transfer properties.

## Project Overview

**Goal**: Generate and filter NDH-2 protein variants for faster electron transfer in L. plantarum bacteria.

**Approach**: Fine-tune GenSLM 25M model on 7,520 NDH-2 sequences, then generate and filter candidates using structure prediction and sequence analysis.

## Current Status

✅ **Data Collection Complete**: 7,520 NDH-2 DNA sequences from bacteria (EC 1.6.5.9)  
✅ **Data Formatted**: Codon-level tokenization for GenSLM training  
✅ **Environment Set Up**: Python 3.10 conda environment with all dependencies  
✅ **Base Model Ready**: GenSLM 25M downloaded and configured  
⏳ **Next Step**: Fine-tune model on NDH-2 sequences

## Environment Setup

### Conda Environment (`genslm_env`)

The project uses a Python 3.10 environment (required for compatibility):

```bash
conda activate genslm_env
```

**Installed packages**:
- PyTorch 2.10.0
- Transformers 4.30.0
- BioPython, NumPy, Pandas, SciPy
- H5PY, PyTorch-Lightning
- Matplotlib, Seaborn (for visualization)

## Project Structure

```
ndh2_design/
├── genslm_25M_local/          # Base GenSLM model files
│   ├── pytorch_model.bin       # Model weights (25M parameters)
│   ├── config.json             # Model configuration
│   ├── vocab.json              # Codon vocabulary (69 tokens)
│   └── merges.txt              # Tokenizer merges
├── genslm/                     # GenSLM library (from GenSLM-TrpB)
├── ndh2_train.txt              # Training data (7,520 sequences, codon-level)
├── ndh2_dna_all.fasta          # Original DNA sequences
├── ndh2_filtered.fasta         # Protein sequences (length filtered)
├── model_train_simple.py       # Simplified training script
├── setup_environment.sh        # Environment setup script
└── README.md                   # This file
```

## Data Files

- **ndh2_train.txt**: 7,520 NDH-2 sequences formatted as space-separated codons
  - Example: `ATG GCC GAT AAA ...`
  - Total size: 12MB
  
- **ndh2_dna_all.fasta**: Original DNA sequences from UniProt/EMBL
- **ndh2_filtered.fasta**: Protein sequences (300-450 amino acids)

## Training the Model

### Step 1: Activate Environment

```bash
conda activate genslm_env
cd /resnick/groups/shapirolab/trao2/ndh2_design
```

### Step 2: Run Training

```bash
python model_train_simple.py
```

**Training Parameters**:
- Epochs: 10
- Batch size: 2 (effective 8 with gradient accumulation)
- Learning rate: 5e-5
- Context length: 512 tokens
- Mixed precision (FP16) if GPU available

**Output**: Checkpoints saved to `./ndh2_genslm_checkpoints/`

**Expected Time**: ~1-2 hours on GPU, longer on CPU

### Step 3: Generate Sequences

After training, use the generation script (to be created):

```bash
python scripts/generation/generate_ndh2_sequences.py \
  --checkpoint ./ndh2_final_model \
  --num_sequences 10000 \
  --output ndh2_generated.fasta
```

## Next Steps: Filtering Pipeline

After generation, adapt the GenSLM-TrpB filtering pipeline:

1. **ESM-2 pLDDT Filter**: Structure quality prediction
2. **Length Check**: Validate against NDH-2 reference lengths
3. **BLAST Analysis**: Compare to known NDH-2 sequences
4. **Clustering**: Select diverse candidates
5. **Active Site Analysis**: Verify conserved FAD/NAD binding residues

## Key Differences from TrpB Pipeline

- **Target Protein**: NDH-2 (electron transfer) vs TrpB (tryptophan synthesis)
- **Selection Criteria**: 
  - Conserved FAD/NAD binding sites
  - Electron transfer efficiency (inferred from structure)
  - L. plantarum codon optimization (optional)
- **Reference Database**: NDH-2 sequences, especially L. plantarum

## Known Issues & Solutions

### Issue: Python 3.13 Compatibility
**Solution**: Use Python 3.10 environment (`genslm_env`)

### Issue: Tokenizers Compilation Errors
**Solution**: Pre-built wheels available in Python 3.10

### Issue: Model Loading with PyTorch 2.6+
**Solution**: Use `AutoModelForCausalLM` instead of `GPT2LMHeadModel`

## References

- **GenSLM**: Madani et al., "Large language models generate functional protein sequences across diverse families"
- **Original Pipeline**: GenSLM-TrpB project (GitHub import)
- **NDH-2**: NADH:quinone oxidoreductase (EC 1.6.5.9)
- **Data Source**: UniProt, filtered by EC number and taxonomy

## Contact
Tanish Rao
trao2@caltech.edu
Project: L. plantarum NDH-2 variant design  
Date: February 2026
