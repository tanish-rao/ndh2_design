> **ARCHIVED - written before the 2026-08 audit.** This is an internal working note and may be out of date. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# Python Files Deletion Safety Analysis

## 📋 File Categories

### ✅ SAFE TO DELETE (One-time setup/data collection scripts)

#### DNA Fetching Scripts (9 files) - **SAFE TO DELETE**
These were used to download DNA sequences from databases. The data is already downloaded.
- `continue_dna_fetch.py` - Resume interrupted DNA downloads
- `fetch_all_real_dna_efficient.py` - Efficient DNA fetching
- `fetch_all_real_dna.py` - Original DNA fetching
- `fetch_dna_corrected.py` - Corrected version
- `fetch_dna_from_ncbi.py` - NCBI-specific fetching
- `fetch_dna_from_uniprot.py` - UniProt-specific fetching
- `fetch_dna_robust.py` - Robust version with retries
- `fetch_dna_simple.py` - Simple version
- `fetch_dna_small.py` - Small batch version
- `fetch_real_dna_for_training.py` - Training data fetching

**Why safe:** DNA sequences already downloaded and in training datasets

#### Training Data Preparation (5 files) - **SAFE TO DELETE**
Used to create training datasets. Training data is already prepared.
- `scripts/training_data/create_final_training_set.py` - Created final training set
- `scripts/training_data/create_membrane_ndh2_training.py` - Created membrane NDH-2 training set
- `scripts/training_data/create_membrane_training.py` - Created membrane protein training set
- `scripts/training_data/extract_membrane_ndh2.py` - Extracted membrane NDH-2 sequences
- `scripts/training_data/find_ndh2_family.py` - Found NDH-2 family members

**Why safe:** Training datasets already created and saved

#### Data Processing/Conversion (3 files) - **SAFE TO DELETE**
One-time data processing scripts.
- `scripts/generation/convert_protein_to_dna.py` - Converted protein to DNA sequences
- `scripts/training_data/format_sequences.py` - Formatted sequences
- `scripts/training_data/create_vocab.py` - Created vocabulary for tokenizer

**Why safe:** Data already processed and formatted

#### Model/Environment Setup (1 file) - **SAFE TO DELETE**
- `scripts/structure_docking/download_esmfold.py` - Downloaded ESMFold model

**Why safe:** ESMFold model already downloaded (in esmfold_model/)

#### One-time Generation Scripts (2 files) - **SAFE TO DELETE**
- `generate_10k_cpu.py` - Generated sequences on CPU (superseded by GPU version)
- `scripts/generation/generate_500max_temp.py` - Temporary generation script

**Why safe:** Sequences already generated, using GPU scripts now

#### Intermediate Pipeline Scripts (1 file) - **SAFE TO DELETE**
- `scripts/structure_docking/create_tier3_filtered.py` - Created Tier 3 filtered set

**Why safe:** Tier 3 filtering now handled by `filters/tier3_esmfold.py`

---

### ⚠️ KEEP (May be useful for analysis/reference)

#### Analysis Scripts (2 files) - **CONSIDER KEEPING**
- `create_comparison_figures.py` - Creates comparison figures for 400 vs 600 token models
- `scripts/training_data/find_membrane_ndh2.py` - Analyzes membrane characteristics (used in your classification)

**Why keep:** 
- `create_comparison_figures.py` - You may want to regenerate figures
- `scripts/training_data/find_membrane_ndh2.py` - Contains your membrane classification logic (referenced in analysis)

---

## 📊 Summary

**Safe to delete:** 21 files
**Consider keeping:** 2 files

### Recommended Action

**Archive and delete the 21 one-time scripts:**
```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design

# Create archive of one-time scripts
tar -czf archives/one_time_scripts.tar.gz \
  continue_dna_fetch.py \
  scripts/generation/convert_protein_to_dna.py \
  scripts/training_data/create_final_training_set.py \
  scripts/training_data/create_membrane_ndh2_training.py \
  scripts/training_data/create_membrane_training.py \
  scripts/structure_docking/create_tier3_filtered.py \
  scripts/training_data/create_vocab.py \
  scripts/structure_docking/download_esmfold.py \
  scripts/training_data/extract_membrane_ndh2.py \
  fetch_all_real_dna_efficient.py \
  fetch_all_real_dna.py \
  fetch_dna_corrected.py \
  fetch_dna_from_ncbi.py \
  fetch_dna_from_uniprot.py \
  fetch_dna_robust.py \
  fetch_dna_simple.py \
  fetch_dna_small.py \
  fetch_real_dna_for_training.py \
  scripts/training_data/find_ndh2_family.py \
  scripts/training_data/format_sequences.py \
  generate_10k_cpu.py \
  scripts/generation/generate_500max_temp.py

# Delete after verifying archive
rm -f continue_dna_fetch.py scripts/generation/convert_protein_to_dna.py \
  scripts/training_data/create_final_training_set.py scripts/training_data/create_membrane_ndh2_training.py \
  scripts/training_data/create_membrane_training.py scripts/structure_docking/create_tier3_filtered.py \
  scripts/training_data/create_vocab.py scripts/structure_docking/download_esmfold.py scripts/training_data/extract_membrane_ndh2.py \
  fetch_all_real_dna_efficient.py fetch_all_real_dna.py \
  fetch_dna_corrected.py fetch_dna_from_ncbi.py \
  fetch_dna_from_uniprot.py fetch_dna_robust.py \
  fetch_dna_simple.py fetch_dna_small.py \
  fetch_real_dna_for_training.py scripts/training_data/find_ndh2_family.py \
  scripts/training_data/format_sequences.py generate_10k_cpu.py scripts/generation/generate_500max_temp.py
```

**Keep these 2 files:**
- `create_comparison_figures.py` - For regenerating analysis figures
- `scripts/training_data/find_membrane_ndh2.py` - Contains membrane classification logic

**Space saved:** ~500 KB (minimal, but reduces clutter)
