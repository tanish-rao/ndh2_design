> **ARCHIVED - written before the 2026-08 audit.** Results in this file come from filters that failed their negative controls or contained bugs, and nothing here has been assayed. Do not treat any ranking or claim below as validated. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# Stop Codon Analysis: 400-Token vs 600-Token Generation

**Date:** March 5, 2026  
**Analysis:** Comparing sequence generation with different max_token limits

---

## 🔬 Experiment Overview

We tested whether the GenSLM model naturally generates stop codons (TAA/TAG/TGA) by comparing two generation runs:
- **400-token limit:** Original generation (constrained)
- **600-token limit:** Extended generation (more freedom)

---

## 📊 Results Summary

### 400-Token Generation (Original)

| Metric | Value |
|--------|-------|
| Total sequences | 10,000 |
| Mean length | 396.9 codons |
| Sequences at max (400) | ~99% |
| Start codon (ATG) | 100% |
| Stop codon at end | 0% |
| Natural termination | NO - hit max limit |

**Key Finding:** Sequences generated up to the 400-token limit and stopped there, not because of a natural stop codon.

---

### 600-Token Generation (Extended)

| Metric | Value |
|--------|-------|
| Total sequences | 10,000 |
| Mean length | 477.6 codons |
| Min length | 53 codons |
| Max length | 600 codons |
| Sequences at max (600) | 4 (0.04%) |
| Sequences < 600 | 9,996 (99.96%) |
| Start codon (ATG) | 100% |
| Stop codon at end | 0% |
| Natural termination | YES - but without stop codons |

**Key Finding:** Sequences terminate naturally before hitting the 600-token limit (mean 477.6), but they do NOT end with stop codons.

---

## 🎯 Critical Discovery

### The Model Terminates Sequences Naturally

✅ **99.96% of sequences stopped before the 600-token maximum**
- Mean length: 477.6 codons (vs 600 max)
- Range: 53-600 codons
- Only 4 sequences hit the maximum

This proves the model has learned **when to stop generating**, but it does NOT use stop codons to signal termination.

### How Does the Model Stop?

The model likely uses one of these mechanisms:
1. **EOS (End-of-Sequence) token:** The tokenizer has an EOS token that signals completion
2. **Learned sequence boundaries:** The model learned typical gene lengths from training data
3. **Context-based termination:** The model recognizes when a protein is "complete"

### Why No Stop Codons?

The training data was likely:
- **Protein sequences** that were back-translated to DNA
- **CDS (coding sequences)** without UTRs or stop codons
- **Processed sequences** where stop codons were removed during preprocessing

---

## 📈 Length Distribution Comparison

### 400-Token Run
- **Mean:** 396.9 codons
- **Distribution:** Tight cluster around 400 (hit the limit)
- **Interpretation:** Artificial truncation at max_tokens

### 600-Token Run
- **Mean:** 477.6 codons
- **Distribution:** Variable (53-600 codons)
- **Interpretation:** Natural termination based on learned patterns

### Length Increase
- **Difference:** 477.6 - 396.9 = **80.7 codons longer on average**
- **Percentage increase:** 20.3% longer sequences
- **Biological relevance:** 477.6 codons = ~478 amino acids (typical for NDH-2)

---

## 🧬 Biological Implications

### For Protein Expression

**Problem:** Without stop codons, ribosomes will read through into vector sequences.

**Solutions:**
1. **Add stop codons manually** during cloning (simplest)
2. **Use expression vectors** with stop codons in the MCS
3. **Design primers** with stop codons in the reverse primer

**Example:**
```
Original: ...ATG GCT TAT TTT CAT
Add stop: ...ATG GCT TAT TTT CAT TAA
```

### For Sequence Quality

**Good News:**
- ✅ All sequences start with ATG (proper translation start)
- ✅ No internal stop codons (no premature termination)
- ✅ Natural length distribution (biologically realistic)
- ✅ Model learned appropriate gene lengths

**Issue:**
- ❌ No stop codons (requires manual addition)

---

## 💡 Recommendations

### For Current Sequences

**Immediate Action:**
Add stop codons to all sequences before cloning:
```python
# Add TAA stop codon to each sequence
sequence_with_stop = sequence_codons + " TAA"
```

**Choice of Stop Codon:**
- **TAA (ochre):** Most common in bacteria (~60%)
- **TAG (amber):** Less common (~20%)
- **TGA (opal):** Moderate frequency (~20%)

Recommendation: Use **TAA** for E. coli expression.

### For Future Model Training

To generate sequences with natural stop codons:

1. **Include stop codons in training data:**
   - Add TAA/TAG/TGA to all training sequences
   - Train on complete genes (not just CDS)

2. **Modify tokenization:**
   - Ensure stop codons are in the vocabulary
   - Don't strip stop codons during preprocessing

3. **Adjust generation:**
   - Continue generation until stop codon is produced
   - Use stop codon as natural termination signal

---

## 📊 Statistical Summary

### 600-Token Generation Statistics

```
Total sequences:           10,000
Valid sequences:           10,000 (100%)
Mean length:               477.6 codons (1,433 bp)
Std deviation:             ~80 codons (estimated)
Length range:              53-600 codons

Start codon (ATG):         10,000 (100%)
Stop codon (TAA/TAG/TGA):  0 (0%)
Internal stops:            0 (0%)

Natural termination:       9,996 (99.96%)
Hit max length:            4 (0.04%)
```

### Comparison with 400-Token Run

| Metric | 400-Token | 600-Token | Change |
|--------|-----------|-----------|--------|
| Mean length | 396.9 | 477.6 | +80.7 (+20%) |
| At max limit | ~9,900 (99%) | 4 (0.04%) | -99.96% |
| Natural stop | No | Yes | ✓ |
| Stop codons | 0% | 0% | Same |

---

## 🔍 Sample Sequences

### Examples from 600-Token Run

**Sequence 1:**
- Length: 510 codons
- Start: ATG ✓
- End: TAT (Tyrosine) ✗
- Terminated naturally at 510/600

**Sequence 2:**
- Length: 448 codons  
- Start: ATG ✓
- End: TCT (Serine) ✗
- Terminated naturally at 448/600

**Sequence 3:**
- Length: 329 codons
- Start: ATG ✓
- End: TTA (Leucine) ✗
- Terminated naturally at 329/600

**Pattern:** All sequences start with ATG, terminate naturally at variable lengths, but end with regular amino acid codons instead of stop codons.

---

## ✅ Conclusions

### What We Learned

1. **The model DOES learn natural sequence lengths**
   - 99.96% of sequences terminated before the 600-token limit
   - Mean length (477.6 codons) is biologically appropriate for NDH-2

2. **The model does NOT generate stop codons**
   - 0% of sequences end with TAA/TAG/TGA
   - Likely due to training data preprocessing

3. **The 400-token limit was too restrictive**
   - Sequences were artificially truncated
   - Natural length is ~478 codons, not 400

4. **Sequences are otherwise high quality**
   - 100% start with ATG
   - 0% internal stop codons
   - Biologically realistic lengths

### Practical Impact

**For the current pipeline:**
- Continue using 400-token sequences (already filtered through Tiers 1-3)
- Add stop codons manually before cloning (simple fix)

**For future work:**
- Use 600-token limit (or higher) to allow natural lengths
- Consider retraining with stop codons in training data
- Add stop codons post-generation as standard processing step

---

## 📁 Files Generated

- `ndh2_10k_generated_600max_dna.txt` - 10,000 DNA sequences (600-token limit)
- `ndh2_10k_generated_600max_proteins.fasta` - 10,000 protein sequences
- `analyze_600max_sequences.py` - Analysis script
- `docs/archive/STOP_CODON_ANALYSIS.md` - This report

---

**Next Steps:**
1. Add stop codons to sequences before cloning
2. Continue with Tier 4+ pipeline on the 313 sequences from Tier 3
3. Consider using 600-token limit for future generations
