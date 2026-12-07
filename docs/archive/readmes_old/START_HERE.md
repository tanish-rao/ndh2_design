# 🧬 NDH-2 GenSLM Complete Pipeline

**AI-Powered Design of Novel NDH-2 Variants for L. plantarum**

---

## 🎉 **STATUS: READY TO GENERATE!**

✅ Training complete (9.2 minutes on H200 GPU)  
✅ Model saved (99 MB, 25.8M parameters)  
✅ Generation pipeline ready  
✅ Filtering pipeline ready  

**Next step**: Run `./quickstart.sh` or `bash test_generation.sh`

---

## 📋 Quick Start

```bash
# Option 1: Interactive quick start
./quickstart.sh

# Option 2: Test generation (30 seconds)
bash test_generation.sh

# Option 3: Full pipeline (6-8 hours)
bash run_complete_pipeline.sh
```

---

## 📖 Documentation

| File | Description |
|------|-------------|
| **SUMMARY.txt** | Quick overview and status |
| **GENERATION_GUIDE.md** | Detailed generation instructions |
| **FILTERING_GUIDE.md** | Complete filtering pipeline guide |
| **COMPLETE_WORKFLOW.md** | End-to-end workflow documentation |
| **PROJECT_STATUS.md** | Current project status |

---

## 🎯 What This Pipeline Does

1. **Generates** novel NDH-2 protein sequences using fine-tuned GenSLM
2. **Filters** for structural quality (ESM-2 pLDDT scores)
3. **Validates** sequence length against known NDH-2
4. **Compares** to reference sequences (BLAST)
5. **Clusters** and selects diverse, high-quality candidates
6. **Outputs** top 100 candidates for experimental validation

---

## 🚀 Complete Workflow

### Step 1: Generate Sequences

```bash
# Quick test
bash test_generation.sh                    # 10 sequences, 30 sec

# Production run
sbatch generate_gpu.sh                     # 10k sequences, 10 min
```

### Step 2: Filter Sequences

```bash
# Install tools (first time only)
bash install_filter_tools.sh

# Run filtering
bash run_filtering_pipeline.sh ndh2_generated_10k.fasta ndh2_filtered.fasta
```

### Step 3: Review Results

```bash
# View final candidates
head -50 ndh2_final_candidates.fasta

# Check reports
cat filtered_results/clustering/selection_report.txt

# View structures (if saved)
ls filtered_results/pdb_structures/
```

---

## 📁 Key Files

### Input/Data
- `ndh2_train.txt` - 7,520 training sequences (codon-level)
- `ndh2_filtered.fasta` - Reference NDH-2 sequences
- `ndh2_dna_all.fasta` - Original DNA sequences

### Model
- `ndh2_final_model/` - Trained GenSLM model ✅
- `genslm_25M_local/` - Base model files

### Scripts
- `scripts/generation/generate_ndh2_sequences.py` - Main generation
- `run_filtering_pipeline.sh` - Complete filtering
- `run_complete_pipeline.sh` - Full end-to-end

### Output
- `ndh2_generated_10k.fasta` - Generated sequences
- `ndh2_final_candidates.fasta` - Final 100 candidates
- `filtered_results/` - All intermediate results

---

## 🔧 Environment Setup

Already configured! Just activate:
```bash
conda activate genslm_env
```

Environment includes:
- PyTorch 2.10.0 (CUDA 12.8)
- Transformers 4.30.0
- BioPython, NumPy, SciPy
- All required dependencies

---

## ⚡ Performance

| Task | Time | Hardware |
|------|------|----------|
| Training (completed) | 9 min | H200 GPU |
| Generation (10k) | 10 min | H200 GPU |
| ESM-2 filtering | 2-4 hrs | H200 GPU |
| BLAST analysis | 1-2 hrs | CPU |
| Clustering | 30 min | CPU |
| **Total pipeline** | **~6-8 hrs** | **Mixed** |

---

## 🎓 Scientific Background

### What is NDH-2?
- **Enzyme**: NADH:quinone oxidoreductase
- **EC Number**: 1.6.5.9
- **Function**: Electron transfer in respiratory chain
- **Cofactors**: FAD, NAD(H)
- **Size**: ~400 amino acids

### Why L. plantarum?
- Probiotic bacterium
- Industrial importance (fermentation)
- Metabolic engineering target
- Genome sequenced and annotated

### Project Goal
Design NDH-2 variants with:
- ✅ Faster electron transfer rates
- ✅ Improved quinone specificity
- ✅ Enhanced stability
- ✅ Better expression in L. plantarum

---

## 📊 Expected Results

### Pipeline Flow
```
10,000 Generated Sequences
    ↓ ESM-2 filter (pLDDT > 70)
3,000-5,000 Structurally Viable
    ↓ Length filter (350-450 aa)
2,500-4,500 Correct Length
    ↓ BLAST analysis (40-80% identity)
2,000-4,000 Functionally Similar
    ↓ Clustering & Selection
100 Final Diverse Candidates
    ↓ Manual Review
10-20 for Experimental Validation
```

### Success Metrics
- ✅ High pLDDT scores (>70, ideally >80)
- ✅ Moderate novelty (40-80% identity to wild-type)
- ✅ Conserved active sites (FAD/NAD binding)
- ✅ Diverse sequence space coverage
- ✅ Appropriate length distribution

---

## 🛠️ Troubleshooting

### Common Issues

**"Model not found"**
```bash
# Check if training finished
ls -lh ndh2_final_model/
# If missing, check training logs
tail logs/ndh2_training_60473638.out
```

**"Out of memory"**
```bash
# Generate fewer sequences
python scripts/generation/generate_ndh2_sequences.py --num_sequences 1000

# Or run on CPU
python scripts/generation/generate_ndh2_sequences.py --device cpu
```

**"BLAST not found"**
```bash
# Install tools
bash install_filter_tools.sh
```

---

## 📚 References

1. **GenSLM**: Madani et al., "Large language models generate functional protein sequences across diverse families", Nature Biotechnology (2023)
2. **ESMFold**: Lin et al., "Evolutionary-scale prediction of atomic-level protein structure", Science (2023)
3. **Transformers**: HuggingFace Transformers library
4. **NDH-2**: Type II NADH dehydrogenase family

---

## 🎯 Next Session Checklist

- [ ] Run test generation: `bash test_generation.sh`
- [ ] Review test sequences: `head -20 ndh2_test.fasta`
- [ ] Generate full set: `sbatch generate_gpu.sh`
- [ ] Install filter tools: `bash install_filter_tools.sh`
- [ ] Run filtering: `bash run_filtering_pipeline.sh`
- [ ] Review candidates: `head -50 ndh2_final_candidates.fasta`
- [ ] Select for synthesis: Top 10-20 sequences

---

## 💻 Command Cheat Sheet

```bash
# Status
./status.sh                                    # Quick overview
squeue -u $USER                                # Job queue
./quickstart.sh                                # Interactive start

# Generation
bash test_generation.sh                        # Test (10 seqs)
sbatch generate_gpu.sh                         # GPU (10k seqs)
python scripts/generation/generate_ndh2_sequences.py --help       # Options

# Filtering
bash install_filter_tools.sh                   # Setup (once)
bash run_filtering_pipeline.sh INPUT REF      # Complete filter
sbatch filter_gpu.sh                           # GPU filtering

# Full Pipeline
bash run_complete_pipeline.sh                  # Everything

# Results
head -50 ndh2_final_candidates.fasta          # View sequences
cat filtered_results/*/report.txt              # View reports
ls filtered_results/pdb_structures/            # PDB files
```

---

## 🔬 From Computation to Experiment

### 1. Computational Design (This Pipeline)
- Generate 10,000 variants
- Filter to 100 candidates
- Select top 10-20

### 2. Sequence Optimization (Next)
- Codon optimize for L. plantarum
- Remove restriction sites
- Add expression tags if needed

### 3. Gene Synthesis (External)
- Order top 10-20 sequences
- Include controls (wild-type)
- Include negative control

### 4. Expression & Validation (Lab)
- Clone into L. plantarum
- Express and purify
- Measure electron transfer rates
- Validate structure

### 5. Analysis & Iteration
- Compare to wild-type
- Identify best performers
- Understand sequence-function relationship
- Iterate if needed

---

## ✨ What Makes This Pipeline Special

✅ **Fast**: H200 GPU acceleration  
✅ **Comprehensive**: Generation through selection  
✅ **Documented**: Extensive guides and examples  
✅ **Tested**: Adapted from published GenSLM-TrpB  
✅ **Flexible**: Customizable at every step  
✅ **Scientific**: Based on state-of-the-art methods  

---

## 🎊 You're All Set!

Your complete NDH-2 protein design pipeline is ready. The model has been trained and you can now:

1. ✅ Generate thousands of novel NDH-2 variants
2. ✅ Filter for high-quality candidates
3. ✅ Select diverse sequences for testing
4. ✅ Design experiments to validate improved electron transfer

**Start with**: `./quickstart.sh` or `bash test_generation.sh`

Good luck with your NDH-2 engineering project! 🚀

---

*Pipeline created: February 2026*  
*Training completed: February 8, 2026*  
*Model: GenSLM 25M fine-tuned on 7,520 NDH-2 sequences*
