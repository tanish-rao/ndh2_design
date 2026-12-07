> **ARCHIVED - written before the 2026-08 audit.** Results in this file come from filters that failed their negative controls or contained bugs, and nothing here has been assayed. Do not treat any ranking or claim below as validated. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# 10K NDH-2 Sequence Generation & Analysis - Complete Summary

**Date:** March 4, 2026  
**Model:** checkpoint-2500 (balanced training)  
**Status:** ✅ COMPLETE

---

## 🎯 Generation Results

### Sequences Generated
- **Total sequences:** 10,000
- **Valid protein sequences:** 9,997 (99.97% success rate)
- **Average length:** 396.9 amino acids
- **Length range:** 76-400 aa
- **Runtime:** ~9 hours on GPU (Tesla P100)

### Output Files
- `ndh2_10k_generated_dna.txt` (16 MB) - DNA sequences in codon format
- `ndh2_10k_generated_proteins.fasta` (4.7 MB) - Protein FASTA format

---

## 📊 Comprehensive Analysis Results

### Classification Summary
- **Membrane-bound:** 3,806 sequences (38.1%)
- **Soluble:** 6,191 sequences (61.9%)

### Hydrophobicity Statistics
- **Mean overall hydrophobicity:** 46.2%
- **Mean max hydrophobic stretch:** 7.8 aa
- **Mean C-terminal hydrophobicity:** 55.2%
- **Mean N-terminal hydrophobicity:** 48.1%

### Membrane-Bound Sequences
- **Count:** 3,806
- **Mean length:** 399.0 aa
- **Mean hydrophobicity:** 47.6%
- **Mean max stretch:** 9.6 aa

### Soluble Sequences
- **Count:** 6,191
- **Mean length:** 395.6 aa
- **Mean hydrophobicity:** 45.3%
- **Mean max stretch:** 6.6 aa

### Top 10 Amino Acids
1. L: 9.57%
2. A: 8.90%
3. G: 8.24%
4. V: 7.93%
5. I: 7.39%
6. S: 5.98%
7. K: 5.96%
8. E: 5.93%
9. T: 5.87%
10. F: 5.32%

### Codon Usage Analysis
- **Total codons analyzed:** 3,967,965
- **Top codon:** TTA (8.49%)
- **Codon usage correlation with real DNA:** r = 0.592 (p = 4.91e-20)

---

## 📈 Figures Generated

1. **figure1_classification.png** (128 KB)
   - Pie chart showing membrane-bound vs soluble distribution

2. **figure2_distributions.png** (329 KB)
   - Length distribution histogram
   - Hydrophobicity distribution
   - Max hydrophobic stretch distribution
   - C-terminal hydrophobicity distribution

3. **figure3_amino_acid_composition.png** (98 KB)
   - Bar chart of amino acid frequencies
   - Hydrophobic residues highlighted in red

4. **figure4_codon_usage_comparison.png** (425 KB)
   - Top 30 codons: Generated vs Real DNA
   - Scatter plot showing correlation (r = 0.592)

5. **figure5_membrane_vs_soluble.png** (319 KB)
   - Comparative analysis of membrane vs soluble sequences
   - Length, hydrophobicity, and stretch distributions
   - Box plots for C-terminal hydrophobicity

---

## 📁 Analysis Output Files

- `ndh2_10k_analysis_detailed.csv` - Detailed per-sequence analysis
- `ndh2_10k_analysis_summary.txt` - Text summary report
- `ndh2_10k_membrane_only.fasta` - 3,806 membrane-bound sequences
- `ndh2_10k_soluble_only.fasta` - 6,191 soluble sequences

---

## 🔬 Pipeline Processing Status

### Tier 1: Length Filter ✅ COMPLETE
- **Input:** 9,997 sequences
- **Passed:** 9,668 sequences (96.7%)
- **Failed:** 329 sequences
- **Criteria:** 350-800 aa
- **Output:** `pipeline_results/tier1_length.fasta`
- **Duration:** 0.3 seconds

### Tier 2: BLAST Similarity ⏸️ PENDING
- **Status:** Requires BLAST tools installation
- **Criteria:** 30-90% identity to reference sequences
- **Reference:** `ndh2_ref/model/ref_close_firmicutes_len350-800_dedup.fasta`

### Tier 3+: Structural Analysis ⏸️ PENDING
- Tier 3: ESMFold pLDDT (>70 structural confidence)
- Tier 4: TM topology (>=4 helices, C-terminal bias)
- Tier 5: Clustering (70% identity, diversity selection)
- Tier 6: Molecular docking (NADH + DHNA binding)
- Tier 7: DFT (HOMO-LUMO gap, binding site electronics)

---

## 🔑 Key Findings

### 1. High Success Rate
- 99.97% of generated sequences are valid proteins
- 96.7% pass length filter (350-800 aa)

### 2. Membrane-Bound Characteristics
- 38.1% classified as membrane-bound
- Membrane sequences have higher hydrophobicity (47.6% vs 45.3%)
- Membrane sequences have longer hydrophobic stretches (9.6 vs 6.6 aa)

### 3. Codon Usage
- Moderate correlation with real DNA (r = 0.592)
- TTA is most frequent codon (8.49%) - higher than real DNA
- Some codon bias differences suggest room for improvement

### 4. Amino Acid Composition
- Leucine (L) is most abundant (9.57%)
- High hydrophobic content appropriate for membrane proteins
- Distribution consistent with NDH-2 family

---

## 🎓 Model Performance

### Strengths
- **High validity:** 99.97% valid sequences
- **Appropriate length:** Mean 396.9 aa (close to target 400 aa)
- **Membrane characteristics:** 38% membrane-bound (reasonable for NDH-2)
- **Hydrophobic properties:** Appropriate for membrane proteins

### Areas for Improvement
- **Codon usage:** Moderate correlation (r = 0.592) with real DNA
- **Codon bias:** Some overuse of TTA, GCT, GGT, GTT
- **Diversity:** Could benefit from varied sampling parameters

---

## 📝 Generation Parameters

- **Model:** GenSLM checkpoint-2500 (25.7M parameters)
- **Temperature:** 1.0
- **Top-k:** 50
- **Top-p:** 0.9
- **Max tokens:** 400
- **Device:** CUDA (Tesla P100-PCIE-16GB)
- **Batch size:** 1,000 sequences per batch

---

## 🚀 Next Steps

1. **Install BLAST tools** for Tier 2 filtering
2. **Run Tier 2-5** pipeline filtering
3. **Structural analysis** with ESMFold (Tier 3)
4. **Topology prediction** (Tier 4)
5. **Diversity clustering** (Tier 5)
6. **Select top candidates** for experimental validation

---

## 📚 Files Location

All files located in: `/resnick/groups/shapirolab/trao2/ndh2_design/`

### Key Files
- Generation: `ndh2_10k_generated_*.{fasta,txt}`
- Analysis: `ndh2_10k_analysis_*`
- Figures: `figure*.png`
- Classified: `ndh2_10k_{membrane,soluble}_only.fasta`
- Pipeline: `pipeline_results/tier1_length.fasta`

---

## 🔧 Technical Notes

### Issues Resolved
1. **Vocabulary file:** Fixed by using `genslm_25M_local/vocab.json`
2. **Conda activation:** Fixed by using correct conda path
3. **Python buffering:** Fixed with `-u` flag for unbuffered output
4. **Environment:** Used `my_esmfold` environment for analysis

### Known Issues
- BLAST tools not available in current environment
- Need to install BLAST+ for Tier 2 filtering

---

**Generated by:** GenSLM Fine-tuned Model (checkpoint-2500)  
**Analysis by:** Comprehensive analysis pipeline  
**Date:** March 4, 2026
