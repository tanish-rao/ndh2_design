> **ARCHIVED - written before the 2026-08 audit.** Results in this file come from filters that failed their negative controls or contained bugs, and nothing here has been assayed. Do not treat any ranking or claim below as validated. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# Tier 7 DFT Analysis - Setup Summary

## Overview

**Tier 7 Lite:** DFT analysis on top 5 dual-binding candidates
**Purpose:** Quantum mechanical validation of binding site electronic properties
**Tool:** ORCA 6.1.0 (already available via module)
**Estimated Runtime:** 5-10 hours total (1-2 hours per sequence)

---

## Top 5 Selected Candidates

Based on dual binding performance (NADH < -9.0 AND DHNA < -7.2 kcal/mol):

| Rank | Sequence ID | NADH (kcal/mol) | DHNA (kcal/mol) | Combined | pLDDT |
|------|-------------|-----------------|-----------------|----------|-------|
| 1 | ndh2_10k_generated_1023 | **-10.43** | -7.39 | -17.82 | 71.1 |
| 2 | ndh2_10k_generated_4856 | -10.16 | -7.24 | -17.40 | 71.4 |
| 3 | ndh2_10k_generated_1377 | -9.43 | **-7.58** | -17.01 | 71.6 |
| 4 | ndh2_10k_generated_2405 | -9.30 | -7.42 | -16.72 | 71.4 |
| 5 | ndh2_10k_generated_5506 | -9.31 | -7.25 | -16.56 | 71.3 |

**Selection Criteria:**
- Strong NADH binding (< -9.0 kcal/mol)
- Strong DHNA binding (< -7.2 kcal/mol)
- Ranked by combined binding energy

---

## DFT Analysis Details

### What Will Be Calculated:

1. **HOMO-LUMO Gap**
   - Energy difference between highest occupied and lowest unoccupied molecular orbitals
   - Indicates electronic stability of binding site
   - **Threshold:** ≥ 2.0 eV (larger = more stable)

2. **Electronic Properties**
   - Charge distribution in binding site
   - Orbital energies
   - Electronic structure stability

3. **Binding Site Geometry**
   - Residues within 6 Å of NADH docking pose
   - ~15-25 residues per binding site
   - Quantum mechanical optimization

### DFT Method:

- **Functional:** B3LYP (hybrid DFT)
- **Basis Set:** 6-31G* (double-zeta with polarization)
- **Optimization:** Geometry optimization of binding site
- **Cores:** 16 CPUs per calculation
- **Memory:** 64 GB RAM

---

## Files and Directories

### Input Files:
- `pipeline_results/tier7_top5.fasta` - Top 5 sequences
- `pipeline_results/tier7_top5_metadata.csv` - Binding energies and metadata
- `pipeline_results/tier5_structures/*.pdb` - ESMFold protein structures
- `pipeline_results/tier6_docking_work/*_nadh_out.pdbqt` - NADH docking poses

### Output Files (when complete):
- `pipeline_results/tier7_dft.fasta` - Sequences passing DFT filter
- `pipeline_results/tier7_dft_scores.csv` - HOMO-LUMO gaps and energies
- `pipeline_results/tier7_dft_work/*.inp` - ORCA input files
- `pipeline_results/tier7_dft_work/*.out` - ORCA output files

### Job Script:
- `tests/test_tier7_top5.sh` - SLURM submission script

---

## Running Tier 7

### Submit Job:
```bash
sbatch tests/test_tier7_top5.sh
```

### Monitor Progress:
```bash
# Check job status
squeue -u $USER

# Watch output
tail -f logs/tier7_dft_top5_<JOBID>.out

# Check for completed calculations
ls -lh pipeline_results/tier7_dft_work/*.out
```

### Expected Timeline:
- **Per sequence:** 1-2 hours
- **Total (5 sequences):** 5-10 hours
- **Queue time:** Variable (depends on HPC load)

---

## Interpretation of Results

### HOMO-LUMO Gap:

| Gap (eV) | Interpretation |
|----------|----------------|
| > 3.0 | Excellent stability |
| 2.0 - 3.0 | Good stability (acceptable) |
| 1.0 - 2.0 | Moderate stability |
| < 1.0 | Poor stability (may fail filter) |

### What Passing Means:

✅ **Pass (Gap ≥ 2.0 eV):**
- Binding site is electronically stable
- Good electron transfer properties
- Suitable for catalytic function
- Recommended for experimental validation

❌ **Fail (Gap < 2.0 eV):**
- Binding site may be electronically unstable
- Potential issues with electron transfer
- May have reduced catalytic activity
- Consider as lower priority

---

## Next Steps After Tier 7

### If 4-5 sequences pass:
✅ Excellent! Proceed to experimental validation with all passing candidates

### If 2-3 sequences pass:
✅ Good! Select passing candidates + 1-2 high-scoring failures for experiments

### If 0-1 sequences pass:
⚠️ Re-evaluate DFT threshold or proceed with top docking candidates anyway
(DFT is very stringent - good docking scores may be sufficient)

---

## Cost-Benefit Summary

**Computational Cost:** 5-10 hours HPC time
**Scientific Value:** 
- ✅ Quantum mechanical validation
- ✅ Electronic property confirmation
- ✅ Additional confidence in top candidates
- ✅ Publication-quality computational validation

**Recommendation:** 
This "teaser" run on top 5 provides excellent validation without the weeks-long commitment of full Tier 7. Results will help prioritize which candidates to synthesize first.

---

## Technical Notes

- ORCA 6.1.0 is loaded via: `module load orca/6.1.0`
- Calculations use RIJCOSX approximation for speed
- NMR module included for additional electronic properties
- Binding site extracted as 6 Å sphere around NADH pose
- Only NADH binding site analyzed (DHNA site could be added if needed)

