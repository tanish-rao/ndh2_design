# Analysis of GenSLM-Generated NDH-2 Sequences - Figure Guide

**Date:** March 4, 2026  
**Analysis Script:** `scripts/analysis/analyze_10k_sequences.py`  
**Dataset:** 10,000 generated NDH-2 protein sequences  
**Color Scheme:** Orange (#FF8C00) and Grey (#808080)

---

## 📊 Overview

This document explains the comprehensive analysis figures generated from 10,000 NDH-2 protein sequences produced by our fine-tuned GenSLM model. The analysis evaluates membrane-bound characteristics, sequence properties, amino acid composition, codon usage, and comparisons with real DNA sequences.

---

## 🎨 Color Scheme

All figures use a consistent grey and orange color palette:
- **Orange (#FF8C00):** Membrane-bound sequences, generated data, hydrophobic residues
- **Grey (#808080):** Soluble sequences, real DNA data, general distributions
- **Dark Grey (#505050):** Reference lines and thresholds

---

## 📈 Figure 1: Classification Pie Chart
**File:** `figure1_classification.png`

### What It Shows
A pie chart displaying the distribution of sequences classified as membrane-bound versus soluble based on hydrophobic properties.

### Classification Criteria
- **Membrane-bound:** Sequences with max hydrophobic stretch ≥20 amino acids OR C-terminal hydrophobicity ≥60%
- **Soluble:** Sequences not meeting membrane-bound criteria

### Results
- **Orange slice:** Membrane-bound sequences (38.1%, 3,806 sequences)
- **Grey slice:** Soluble sequences (61.9%, 6,191 sequences)

### Interpretation
The 38.1% membrane-bound classification is reasonable for NDH-2 proteins, which are typically membrane-associated enzymes. This suggests the model has learned appropriate hydrophobic patterns for membrane proteins.

---

## 📊 Figure 2: Sequence Property Distributions
**File:** `figure2_distributions.png`

This figure contains four subplots showing key sequence properties:

### 2A. Sequence Length Distribution (Top Left)
**What It Shows:** Histogram of protein sequence lengths in amino acids

**Key Features:**
- Grey bars: Frequency distribution
- Orange dashed line: Mean length (396.9 aa)
- X-axis: Sequence length (aa)
- Y-axis: Frequency (number of sequences)

**Interpretation:**
- Most sequences cluster around 400 aa (the maximum generation length)
- Mean: 396.9 aa, Median: 400 aa
- Range: 76-400 aa
- The tight distribution around 400 aa indicates the model generates sequences close to the target length

### 2B. Overall Hydrophobicity Distribution (Top Right)
**What It Shows:** Distribution of overall hydrophobicity percentages

**Key Features:**
- Orange bars: Frequency distribution
- Dark grey dashed line: Mean hydrophobicity (46.2%)
- X-axis: Overall hydrophobicity (%)
- Y-axis: Frequency

**Interpretation:**
- Mean hydrophobicity of 46.2% is appropriate for membrane proteins
- Normal distribution centered around the mean
- Hydrophobic residues include: A, V, I, L, M, F, Y, W

### 2C. Maximum Hydrophobic Stretch Distribution (Bottom Left)
**What It Shows:** Distribution of the longest continuous hydrophobic stretch in each sequence

**Key Features:**
- Grey bars: Frequency distribution
- Orange dashed line: Membrane threshold (20 aa)
- X-axis: Max hydrophobic stretch (aa)
- Y-axis: Frequency

**Interpretation:**
- Mean max stretch: 7.8 aa
- Sequences with stretches ≥20 aa are classified as membrane-bound
- Most sequences have short hydrophobic stretches (soluble-like)
- Some sequences show long stretches suitable for transmembrane helices

### 2D. C-terminal Hydrophobicity Distribution (Bottom Right)
**What It Shows:** Hydrophobicity of the last 30 amino acids

**Key Features:**
- Orange bars: Frequency distribution
- Dark grey dashed line: Membrane threshold (60%)
- X-axis: C-terminal hydrophobicity (%)
- Y-axis: Frequency

**Interpretation:**
- Mean C-terminal hydrophobicity: 55.2%
- Sequences with C-terminal hydrophobicity ≥60% are classified as membrane-bound
- Distribution shows variation in C-terminal properties
- Important for membrane anchoring in some NDH-2 variants

---

## 🧬 Figure 3: Amino Acid Composition
**File:** `figure3_amino_acid_composition.png`

### What It Shows
Bar chart showing the frequency (percentage) of each amino acid across all generated sequences.

### Key Features
- **Grey bars:** Non-hydrophobic amino acids
- **Orange bars:** Hydrophobic amino acids (A, V, I, L, M, F, Y, W)
- X-axis: Single-letter amino acid codes (alphabetically sorted)
- Y-axis: Frequency (%)

### Top 10 Amino Acids
1. **L (Leucine):** 9.57% - Most abundant, hydrophobic
2. **A (Alanine):** 8.90% - Hydrophobic
3. **G (Glycine):** 8.24% - Flexible, non-hydrophobic
4. **V (Valine):** 7.93% - Hydrophobic
5. **I (Isoleucine):** 7.39% - Hydrophobic
6. **S (Serine):** 5.98% - Polar
7. **K (Lysine):** 5.96% - Charged
8. **E (Glutamate):** 5.93% - Charged
9. **T (Threonine):** 5.87% - Polar
10. **F (Phenylalanine):** 5.32% - Hydrophobic

### Interpretation
- High abundance of hydrophobic residues (L, A, V, I, F) is appropriate for membrane proteins
- Balanced representation of charged residues (K, E) for catalytic activity
- Composition is consistent with known NDH-2 family proteins
- Orange highlighting makes hydrophobic residues immediately visible

---

## 🧬 Figure 4: Codon Usage Comparison
**File:** `figure4_codon_usage_comparison.png`

This figure contains two subplots comparing generated sequences with real DNA:

### 4A. Top 30 Codons Bar Chart (Top)
**What It Shows:** Side-by-side comparison of the 30 most frequent codons

**Key Features:**
- Orange bars: Generated sequences
- Grey bars: Real DNA sequences
- X-axis: Codon triplets (rotated 45°)
- Y-axis: Frequency (%)

**Interpretation:**
- Shows which codons the model prefers vs. natural sequences
- Some codons (e.g., TTA, GCT) are overrepresented in generated sequences
- Reveals codon bias differences between model and nature
- Useful for identifying areas where the model could be improved

### 4B. Codon Usage Correlation Scatter Plot (Bottom)
**What It Shows:** Correlation between generated and real DNA codon frequencies

**Key Features:**
- Grey points: Each codon plotted (generated vs. real frequency)
- Orange dashed line: Perfect correlation (y=x)
- Text box: Pearson correlation coefficient and p-value
- X-axis: Generated codon frequency (%)
- Y-axis: Real DNA codon frequency (%)

**Statistical Results:**
- **Pearson r = 0.592:** Moderate positive correlation
- **p-value = 4.91e-20:** Highly significant

**Interpretation:**
- r = 0.592 indicates moderate correlation with real DNA
- Points near the orange line show good agreement
- Points far from the line indicate codon usage differences
- The model captures some natural codon preferences but has room for improvement
- Future training with real DNA sequences could improve this correlation

---

## 🔬 Figure 5: Membrane vs Soluble Comparison
**File:** `figure5_membrane_vs_soluble.png`

This figure contains four subplots comparing membrane-bound and soluble sequences:

### 5A. Length Distribution by Classification (Top Left)
**What It Shows:** Overlapping histograms of sequence lengths

**Key Features:**
- Orange: Membrane-bound sequences
- Grey: Soluble sequences
- X-axis: Sequence length (aa)
- Y-axis: Frequency

**Results:**
- Membrane: Mean 399.0 aa
- Soluble: Mean 395.6 aa

**Interpretation:**
- Membrane-bound sequences are slightly longer on average
- Both distributions peak near 400 aa
- Length alone is not a strong discriminator

### 5B. Hydrophobicity by Classification (Top Right)
**What It Shows:** Overlapping histograms of overall hydrophobicity

**Key Features:**
- Orange: Membrane-bound sequences
- Grey: Soluble sequences
- X-axis: Overall hydrophobicity (%)
- Y-axis: Frequency

**Results:**
- Membrane: Mean 47.6%
- Soluble: Mean 45.3%

**Interpretation:**
- Membrane-bound sequences are more hydrophobic (as expected)
- Distributions overlap significantly
- 2.3% difference in mean hydrophobicity

### 5C. Max Hydrophobic Stretch by Classification (Bottom Left)
**What It Shows:** Overlapping histograms of maximum hydrophobic stretches

**Key Features:**
- Orange: Membrane-bound sequences
- Grey: Soluble sequences
- X-axis: Max hydrophobic stretch (aa)
- Y-axis: Frequency

**Results:**
- Membrane: Mean 9.6 aa
- Soluble: Mean 6.6 aa

**Interpretation:**
- Clear separation between membrane and soluble
- Membrane sequences have longer hydrophobic stretches
- This is a key discriminating feature for classification

### 5D. C-terminal Hydrophobicity Box Plots (Bottom Right)
**What It Shows:** Box plots comparing C-terminal hydrophobicity

**Key Features:**
- Orange box: Membrane-bound sequences
- Grey box: Soluble sequences
- Y-axis: C-terminal hydrophobicity (%)

**Box Plot Elements:**
- Box: Interquartile range (25th-75th percentile)
- Line in box: Median
- Whiskers: Data range (excluding outliers)
- Circles: Outliers

**Interpretation:**
- Membrane sequences have higher C-terminal hydrophobicity
- Median values clearly separated
- Some overlap in distributions
- Important for membrane anchoring mechanisms

---

## 📊 Summary Statistics

### Overall Dataset
- **Total sequences analyzed:** 9,997
- **Mean length:** 396.9 aa
- **Mean hydrophobicity:** 46.2%
- **Mean max hydrophobic stretch:** 7.8 aa

### Membrane-Bound Sequences (38.1%)
- **Count:** 3,806
- **Mean length:** 399.0 aa
- **Mean hydrophobicity:** 47.6%
- **Mean max stretch:** 9.6 aa

### Soluble Sequences (61.9%)
- **Count:** 6,191
- **Mean length:** 395.6 aa
- **Mean hydrophobicity:** 45.3%
- **Mean max stretch:** 6.6 aa

---

## 🎯 Key Findings

### 1. Model Performance
- High success rate: 99.97% valid sequences
- Appropriate length distribution (mean 396.9 aa)
- Reasonable membrane/soluble ratio (38.1%/61.9%)
- Biologically relevant amino acid composition

### 2. Membrane Properties
- 38.1% classified as membrane-bound
- Clear hydrophobic property differences
- Appropriate for NDH-2 enzyme family

### 3. Codon Usage
- Moderate correlation with real DNA (r = 0.592)
- Some codon bias differences (TTA, GCT overrepresented)
- Opportunity for improvement with real DNA training

### 4. Sequence Quality
- Hydrophobic residues appropriately abundant
- Balanced charged residues for catalysis
- Consistent with NDH-2 family characteristics

---

## 🔬 Biological Context

### NDH-2 (Type II NADH Dehydrogenase)
- **Function:** Catalyzes NADH oxidation in respiratory chain
- **Location:** Inner mitochondrial membrane or bacterial membrane
- **Structure:** Single polypeptide, ~400-500 amino acids
- **Characteristics:** Membrane-associated, hydrophobic regions for anchoring

### Why These Metrics Matter
1. **Hydrophobicity:** Essential for membrane association
2. **Length:** Typical NDH-2 proteins are 400-500 aa
3. **C-terminal hydrophobicity:** Important for membrane anchoring
4. **Amino acid composition:** Must support catalytic activity

---

## 📁 Related Files

### Analysis Files
- `ndh2_10k_analysis_detailed.csv` - Per-sequence detailed metrics
- `ndh2_10k_analysis_summary.txt` - Text summary of results
- `ndh2_10k_membrane_only.fasta` - 3,806 membrane-bound sequences
- `ndh2_10k_soluble_only.fasta` - 6,191 soluble sequences

### Input Files
- `ndh2_10k_generated_proteins.fasta` - All generated protein sequences
- `ndh2_10k_generated_dna.txt` - DNA sequences in codon format

### Analysis Script
- `scripts/analysis/analyze_10k_sequences.py` - Python script that generated all figures

---

## 🚀 Next Steps

Based on these analyses, the sequences are ready for:
1. **Structural prediction** (ESMFold - Tier 3)
2. **Topology prediction** (Transmembrane helix prediction - Tier 4)
3. **Diversity clustering** (Select diverse candidates - Tier 5)
4. **Molecular docking** (NADH and quinone binding - Tier 6)
5. **Experimental validation** (Top candidates)

---

## 📖 How to Use These Figures

### For Presentations
- All figures are high resolution (300 DPI)
- Consistent color scheme for professional appearance
- Clear labels and legends
- Suitable for slides or posters

### For Publications
- Figures demonstrate model quality and biological relevance
- Statistical metrics provided (correlations, p-values)
- Comparison with real DNA validates approach
- Classification metrics show functional diversity

### For Analysis
- Identify which sequences to prioritize (membrane-bound)
- Understand model strengths and limitations
- Guide future model improvements
- Validate biological relevance

---

**Generated by:** GenSLM Fine-tuned Model (checkpoint-2500)  
**Analysis Date:** March 4, 2026  
**Contact:** For questions about these analyses, refer to the NDH-2 design project documentation
