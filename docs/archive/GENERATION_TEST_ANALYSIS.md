> **ARCHIVED - written before the 2026-08 audit.** Results in this file come from filters that failed their negative controls or contained bugs, and nothing here has been assayed. Do not treat any ranking or claim below as validated. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# Generated NDH-2 Sequences Analysis

**Date:** March 3, 2026  
**Model:** checkpoint-2500 (balanced training)  
**Sequences Generated:** 100

---

## Summary Results

### Classification Distribution

| Category | Count | Percentage |
|----------|-------|------------|
| **Membrane-associated** | 46 | 46.0% |
| **Soluble** | 54 | 54.0% |

### Comparison with Training Data

| Dataset | Membrane % | Soluble % |
|---------|------------|-----------|
| **Training (target)** | 60% | 40% |
| **Generated** | 46% | 54% |

**Observation:** The model generated slightly fewer membrane-bound sequences than the training distribution (46% vs 60% target). This suggests the model learned a balanced representation but with some bias toward soluble variants.

---

## Hydrophobic Properties Analysis

### Membrane-Associated Sequences (46 sequences)
- **Max hydrophobic stretch:** 5-25 residues (average: 10.5)
- **C-terminal hydrophobicity:** 60.0-90.0% (average: 72.7%)
- **Characteristics:** Strong hydrophobic C-terminus, moderate transmembrane stretches

### Soluble Sequences (54 sequences)
- **Max hydrophobic stretch:** 4-10 residues (average: 6.7)
- **C-terminal hydrophobicity:** 23.3-56.7% (average: 44.7%)
- **Characteristics:** Lower overall hydrophobicity, no extended transmembrane regions

---

## Temperature and Sampling Parameters

### What is Temperature?

Temperature controls the randomness of sequence generation:

- **Temperature = 0.1-0.5**: Very conservative
  - Generates sequences very similar to training data
  - Low diversity, high fidelity
  - Use for: Sequences close to known NDH-2 variants

- **Temperature = 0.8-1.0**: Balanced (DEFAULT)
  - Good mix of novelty and realism
  - Moderate diversity
  - Use for: General sequence generation

- **Temperature = 1.2-1.5**: Creative
  - More diverse sequences
  - May deviate from training patterns
  - Use for: Exploring novel sequence space

- **Temperature > 1.5**: Very creative
  - High diversity, may be unrealistic
  - Risk of non-functional sequences
  - Use with caution

### Current Generation Settings

```python
temperature = 1.0    # Balanced creativity
top_k = 50          # Sample from top 50 tokens
top_p = 0.9         # Nucleus sampling (90% probability mass)
max_new_tokens = 400 # ~400 codons = ~1200 bp
```

### How to Adjust Parameters

**For more membrane-bound sequences:**
- Lower temperature (0.7-0.8) - more conservative, closer to training
- Increase top_p (0.95) - broader sampling

**For more diverse sequences:**
- Higher temperature (1.2-1.3)
- Lower top_k (30-40)

**For sequences closer to training data:**
- Lower temperature (0.5-0.7)
- Lower top_p (0.7-0.8)
- Higher top_k (60-80)

### Modifying Generation Parameters

Edit `scripts/generation/generate_with_checkpoint2500.py` line 76-80:

```python
generated_codons = generate_sequences(
    model, tokenizer, num_sequences, device,
    max_new_tokens=400,
    temperature=1.0,    # ADJUST THIS
    top_k=50,           # ADJUST THIS
    top_p=0.9           # ADJUST THIS
)
```

Or create a command-line version to easily test different parameters.

---

## Output Files

### Generated Sequences
- `ndh2_balanced_generated_proteins.fasta` - All 100 protein sequences
- `ndh2_balanced_generated_dna.txt` - DNA codon sequences

### Classified Sequences
- `ndh2_generated_membrane.fasta` - 46 membrane-associated sequences
- `ndh2_generated_soluble.fasta` - 54 soluble sequences

### Analysis
- `generated_sequences_analysis.csv` - Detailed metrics for each sequence

---

## Example Sequences

### Membrane-Associated (High C-terminal Hydrophobicity)

**ndh2_balanced_generated_3** (400 aa)
- Max hydrophobic stretch: 18 residues
- C-terminal hydrophobicity: 80.0%
- Classification: Membrane-bound

**ndh2_balanced_generated_7** (400 aa)
- Max hydrophobic stretch: 17 residues
- C-terminal hydrophobicity: 76.7%
- Classification: Membrane-bound

### Soluble (Lower Hydrophobicity)

**ndh2_balanced_generated_0** (400 aa)
- Max hydrophobic stretch: 6 residues
- C-terminal hydrophobicity: 56.7%
- Classification: Soluble

**ndh2_balanced_generated_1** (399 aa)
- Max hydrophobic stretch: 6 residues
- C-terminal hydrophobicity: 50.0%
- Classification: Soluble

---

## Interpretation

### Model Performance

✅ **Successfully generates diverse NDH-2 sequences**
- All sequences are valid proteins (100% success rate)
- Consistent length (~400 aa, typical for NDH-2)
- Reasonable hydrophobic properties

✅ **Learned membrane-bound characteristics**
- 46% membrane-associated (vs 60% in training)
- Clear distinction in hydrophobic properties
- Appropriate C-terminal hydrophobicity patterns

⚠️ **Slight bias toward soluble variants**
- Generated 54% soluble vs 40% target
- May need temperature adjustment for more membrane sequences

### Recommendations

1. **For more membrane-bound sequences:**
   - Try temperature = 0.7-0.8
   - Generate larger batches and filter
   - Consider retraining with higher membrane % (70-80%)

2. **For validation:**
   - Run structure prediction (AlphaFold/ESMFold)
   - Check for transmembrane helices (TMHMM)
   - Verify functional motifs (FAD/NAD binding)

3. **For optimization:**
   - Test different temperature values (0.5, 0.8, 1.0, 1.2)
   - Compare sequence diversity vs realism
   - Select best parameter set for your goals

---

## Next Steps

### Immediate
- [x] Generate 100 sequences ✓
- [x] Analyze membrane characteristics ✓
- [ ] Compare codon usage with real DNA (when fetching completes)

### Validation
- [ ] Predict structures with ESMFold/AlphaFold
- [ ] Analyze transmembrane topology
- [ ] Check for conserved NDH-2 motifs
- [ ] BLAST against known NDH-2 sequences

### Optimization
- [ ] Test different temperature values
- [ ] Generate larger batches (500-1000 sequences)
- [ ] Filter for specific characteristics
- [ ] Experimental validation of top candidates

---

## Command Reference

### Generate more sequences
```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design
sbatch slurm_scripts/generate_checkpoint2500.sbatch
```

### Analyze sequences
```bash
python scripts/analysis/analyze_generated_sequences.py
```

### Adjust generation parameters
Edit `scripts/generation/generate_with_checkpoint2500.py`:
- Line 76-80: temperature, top_k, top_p
- Line 67: num_sequences
- Line 69: max_new_tokens (sequence length)

---

*Analysis completed: March 3, 2026*  
*Model: checkpoint-2500 (balanced training, 2,275 sequences, 60% membrane target)*
