> **ARCHIVED - written before the 2026-08 audit.** This is an internal working note and may be out of date. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# NDH-2 Design Project Cleanup Plan

## Summary
Total project size: ~17 GB
Target: Reduce to ~3-4 GB by removing intermediate/redundant files

---

## 🗑️ SAFE TO DELETE (saves ~12 GB)

### 1. ESMFold Model Cache (7.9 GB)
**Path:** `esmfold_model/`
**Why:** Downloaded model weights, can be re-downloaded if needed
**Action:** Delete or move to archive
```bash
rm -rf esmfold_model/
```

### 2. ESMFold Environment (5.6 GB)
**Path:** `esmfold_env/`
**Why:** Old conda environment, you're using `my_esmfold` now
**Action:** Delete (conda env is separate)
```bash
rm -rf esmfold_env/
```

### 3. Intermediate ESMFold Outputs (1.5 GB in pipeline_results)
**Paths:**
- `pipeline_results/esmfold_50_output/` - Test run
- `pipeline_results/esmfold_full_output/` - Intermediate
- `pipeline_results/esmfold_output/` - Old output
- `pipeline_results/esmfold_temp/` - Temporary files
- `pipeline_results/tier3_esmfold_pdbs/` - Old structures (you have tier5_structures now)

**Why:** Intermediate/test outputs, superseded by final results
**Action:** Delete
```bash
cd pipeline_results
rm -rf esmfold_50_output esmfold_full_output esmfold_output esmfold_temp tier3_esmfold_pdbs
```

### 4. Old Training Checkpoints (1.2 GB)
**Paths:**
- `ndh2_balanced_checkpoints/` (591 MB)
- `ndh2_genslm_checkpoints/` (591 MB)

**Why:** Intermediate training checkpoints, you have final models
**Keep:** Only if you want to resume training from specific checkpoints
**Action:** Archive or delete
```bash
# Archive first (optional)
tar -czf ndh2_checkpoints_archive.tar.gz ndh2_balanced_checkpoints/ ndh2_genslm_checkpoints/
# Then delete
rm -rf ndh2_balanced_checkpoints/ ndh2_genslm_checkpoints/
```

### 5. Duplicate/Old Training Data (500 MB)
**Paths:**
- `reference_data_old/` (37 MB) - Old reference data
- `ndh2_real_dna_batch_1_25.fasta` (145 MB)
- `ndh2_real_dna_progress_50.fasta` (99 MB)
- Various checkpoint FASTA files

**Why:** Superseded by current training data
**Action:** Keep only final versions, delete intermediates

### 6. Old Pipeline Results (600max) (7.8 MB)
**Path:** `pipeline_results_600max/`
**Why:** Test run with 600-token model, you're using 400-token results
**Keep:** Only if you want to compare models
**Action:** Delete or archive

### 7. Tier 6 Docking Work Directory (will grow to ~500 MB)
**Path:** `pipeline_results/tier6_docking_work/`
**Why:** Intermediate docking files (receptor PDBQT, docking poses)
**Keep:** Only final scores CSV and output FASTA
**Action:** Delete after Tier 6 completes
```bash
# After Tier 6 finishes, keep only:
# - tier6_docking.fasta
# - tier6_docking_scores.csv
# Delete the rest:
rm -rf pipeline_results/tier6_docking_work/
```

---

## 📦 ARCHIVE (optional, saves space but keeps data)

### GenSLM Model (194 MB)
**Path:** `genslm_25M_local/`
**Why:** Pre-trained model, can re-download
**Action:** Archive if you might retrain
```bash
tar -czf genslm_25M_archive.tar.gz genslm_25M_local/
rm -rf genslm_25M_local/
```

### Old Training Runs
**Paths:**
- `ndh2_direct_trained/` (99 MB)
- `ndh2_balanced_final/` (99 MB)
- `ndh2_final_model/` (99 MB)

**Keep:** Current best model only
**Action:** Archive others

---

## ✅ KEEP (essential files, ~3 GB)

### Current Pipeline Results
**Path:** `pipeline_results/`
**Keep:**
- `tier1_length.fasta` (4.6 MB)
- `tier2_blast.fasta` (1.9 MB)
- `tier3_esmfold.fasta` (150 KB)
- `tier3_plddt_scores.csv` (119 KB)
- `tier4_topology.fasta` (16 KB)
- `tier5_clustered.fasta` (final 31 sequences)
- `tier5_structures/` (31 PDB files, ~7.5 MB)
- `tier6_docking.fasta` (when complete)
- `tier6_docking_scores.csv` (when complete)
- `figures/` (analysis plots)
- `pipeline_log.json`

### Generated Sequences
**Keep:**
- `ndh2_10k_generated_proteins.fasta` (current best)
- `ndh2_10k_generated_dna.txt` (DNA sequences)

### Training Data
**Keep:**
- `ndh2_training_balanced.fasta`
- `ndh2_training_metadata.json`
- `ndh2_ref/` (reference sequences)

### Scripts & Documentation
**Keep:**
- `filters/` (all tier scripts)
- `slurm_scripts/` (job scripts)
- `*.py` (analysis scripts)
- `*.md` (documentation)
- `*.sh` (test scripts)

### Logs
**Keep:** Recent logs only
**Action:** Delete logs older than 1 month
```bash
find logs/ -name "*.out" -mtime +30 -delete
find logs/ -name "*.err" -mtime +30 -delete
```

---

## 🔧 Cleanup Commands

### Quick Cleanup (saves ~12 GB)
```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design

# Delete large cached files
rm -rf esmfold_model/ esmfold_env/

# Delete intermediate ESMFold outputs
cd pipeline_results
rm -rf esmfold_50_output esmfold_full_output esmfold_output esmfold_temp tier3_esmfold_pdbs
cd ..

# Archive checkpoints (optional)
tar -czf archives/ndh2_checkpoints_archive.tar.gz ndh2_balanced_checkpoints/ ndh2_genslm_checkpoints/
rm -rf ndh2_balanced_checkpoints/ ndh2_genslm_checkpoints/

# Clean old logs
find logs/ -name "*.out" -mtime +30 -delete
find logs/ -name "*.err" -mtime +30 -delete
```

### After Tier 6 Completes
```bash
# Keep only final docking results
cd pipeline_results
rm -rf tier6_docking_work/
```

---

## 📊 Expected Results

**Before:** ~17 GB
**After:** ~3-4 GB

**Breakdown:**
- Pipeline results: ~2 GB
- Training data: ~500 MB
- Scripts/docs: ~100 MB
- Logs: ~100 MB
- Generated sequences: ~50 MB
- Archives (optional): ~1 GB
