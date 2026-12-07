> **ARCHIVED - written before the 2026-08 audit.** Results in this file come from filters that failed their negative controls or contained bugs, and nothing here has been assayed. Do not treat any ranking or claim below as validated. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# Tier 3 ESMFold Structural Predictions - Status

**Date:** March 4, 2026  
**Job ID:** 61509510  
**Status:** Running on GPU (hpc-89-35)

---

## 📊 Input Data

- **Input file:** `pipeline_results/tier2_blast.fasta`
- **Sequences to process:** 4,046
- **Filter criterion:** pLDDT > 70.0

---

## ⚙️ Job Configuration

- **Partition:** GPU
- **GPU:** 1x GPU on hpc-89-35
- **Memory:** 64 GB
- **CPUs:** 8
- **Time limit:** 24 hours
- **Environment:** my_esmfold conda environment

---

## 🔬 ESMFold Process

### What Tier 3 Does:
1. **Load ESMFold model** - Large language model for protein structure prediction
2. **Predict 3D structures** - For each of the 4,046 sequences
3. **Calculate pLDDT scores** - Per-residue confidence metric (0-100)
4. **Filter sequences** - Keep only those with mean pLDDT > 70
5. **Save structures** - PDB files for passing sequences

### Expected Timeline:
- **Model loading:** ~5-10 minutes
- **Per sequence prediction:** ~30-60 seconds each
- **Total estimated time:** 6-12 hours for 4,046 sequences
- **Batch processing:** Processes sequences in batches for efficiency

---

## 📈 Progress Monitoring

**Started:** 2:50 PM PST
**Current runtime:** 30+ minutes
**Status:** Model initialization and early processing

The job is currently in the initialization phase. ESMFold model loading and GPU setup can take significant time.

---

## 📁 Expected Output Files

- `pipeline_results/tier3_esmfold.fasta` - Sequences passing pLDDT filter
- `pipeline_results/tier3_esmfold_failed.fasta` - Sequences failing filter
- `pipeline_results/tier3_plddt_scores.csv` - Detailed pLDDT scores
- `pipeline_results/tier3_esmfold_pdbs/` - Directory with PDB structure files
- `pipeline_results/pipeline_log.json` - Updated with Tier 3 results

---

## 🎯 Success Criteria

- **pLDDT > 70:** High structural confidence
- **Expected retention:** ~60-80% of input sequences (2,400-3,200 sequences)
- **Quality structures:** Suitable for downstream topology and docking analysis

---

## 🚀 Next Steps After Tier 3

Once Tier 3 completes:
1. **Tier 4:** Topology prediction (≥4 TM helices)
2. **Tier 5:** Clustering for diversity
3. **Tier 6:** Molecular docking
4. **Tier 7:** DFT calculations

---

**Note:** This is a long-running job. Check progress periodically with:
```bash
squeue -u $USER -j 61509510
tail -100 logs/pipeline_t3_esmfold_61509510.out
```
