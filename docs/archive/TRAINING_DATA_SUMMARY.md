> **ARCHIVED - written before the 2026-08 audit.** Results in this file come from filters that failed their negative controls or contained bugs, and nothing here has been assayed. Do not treat any ranking or claim below as validated. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# Training Data Analysis Summary

**Date:** March 5, 2026
**Purpose:** Comprehensive analysis of all training datasets

---

## Original Dataset (checkpoint-9000)

- **Total Sequences:** 7,520
- **Membrane-bound:** 1,504 (20.0%)
- **Soluble:** 6,016 (80.0%)
- **Mean Length:** 407.9 aa
- **Median Length:** 425.0 aa
- **Length Range:** 301-451 aa
- **Std Deviation:** 42.2 aa
- **Mean Hydrophobicity:** 47.3%

**Top 10 Amino Acids:**
1. L: 10.19%
2. A: 10.10%
3. G: 8.80%
4. V: 8.09%
5. I: 6.38%
6. E: 5.41%
7. R: 5.38%
8. T: 5.07%
9. K: 4.87%
10. P: 4.86%

---

## Balanced Dataset (current)

- **Total Sequences:** 2,275
- **Membrane-bound:** 1,394 (61.3%)
- **Soluble:** 881 (38.7%)
- **Mean Length:** 506.6 aa
- **Median Length:** 501.0 aa
- **Length Range:** 300-1195 aa
- **Std Deviation:** 120.1 aa
- **Mean Hydrophobicity:** 45.4%

**Top 10 Amino Acids:**
1. L: 10.17%
2. A: 8.02%
3. G: 7.91%
4. V: 7.57%
5. I: 7.07%
6. S: 6.80%
7. E: 5.58%
8. T: 5.55%
9. K: 5.26%
10. F: 4.97%

---

## Combined Training Data

- **Total Sequences:** 9,795
- **Membrane-bound:** 2,898 (29.6%)
- **Soluble:** 6,897 (70.4%)
- **Mean Length:** 430.8 aa
- **Median Length:** 430.0 aa
- **Length Range:** 300-1195 aa
- **Std Deviation:** 80.4 aa
- **Mean Hydrophobicity:** 46.9%

**Top 10 Amino Acids:**
1. L: 10.19%
2. A: 9.53%
3. G: 8.56%
4. V: 7.95%
5. I: 6.57%
6. E: 5.46%
7. S: 5.32%
8. R: 5.22%
9. T: 5.20%
10. K: 4.98%

---

## Dataset Composition

### Original Dataset (checkpoint-9000)
- 7,520 sequences
- 80% soluble, 20% membrane-bound
- Source: `reference_data_old/ndh2_train.txt`

### Balanced Dataset (current)
- 2,275 sequences
- 60% membrane-bound, 40% soluble
- Source: `ndh2_training_balanced.fasta`

### Combined Training Data
- **Total: 9,795 sequences**
- Combines both original and balanced datasets
- Provides comprehensive coverage of NDH-2 sequence space
- Used for training the GenSLM model (checkpoint-2500)

