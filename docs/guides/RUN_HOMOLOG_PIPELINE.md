# NDH-2 Homolog Pipeline - Execution Guide

## Overview

This pipeline runs the NDH-2 training dataset (natural homologs) through the same filters as the generated sequences to identify the best natural sequences for experimental validation.

**Dataset:** 596 NDH-2 homologs from training set  
**Filtered:** 263 sequences (300-500 aa, complete dataset)  
**Pipeline:** Structure prediction → Molecular docking → Comparison

---

## Step 1: Prepare Dataset

**Already completed!** ✅

```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design
python scripts/analysis/analyze_homologs_pipeline.py
```

**Output:**
- `pipeline_results/homologs_input.fasta` - 263 homologs ready for analysis

---

## Step 2: Generate Structures with ESMFold

**Time:** ~20-30 hours (263 sequences on GPU)

```bash
sbatch scripts/structure_docking/run_homologs_structures.sh
```

**Monitor:**
```bash
# Check job status
squeue -u $USER

# Watch progress
tail -f logs/homolog_structures_<JOBID>.out
```

**Output:**
- `pipeline_results/homolog_structures/*.pdb` - 263 PDB structures
- `pipeline_results/homolog_plddt_scores.csv` - Structural quality scores

---

## Step 3: Run Molecular Docking

**Time:** ~60-120 hours (263 sequences × 2 ligands)

**IMPORTANT:** Wait for Step 2 to complete first!

```bash
sbatch scripts/structure_docking/run_homologs_docking.sh
```

**Monitor:**
```bash
# Check job status
squeue -u $USER

# Watch progress
tail -f logs/homolog_docking_<JOBID>.out
```

**Output:**
- `pipeline_results/homolog_docking_scores.csv` - NADH and DHNA binding energies
- `pipeline_results/homologs_docked.fasta` - Sequences passing filters
- `pipeline_results/homolog_docking_work/*.pdbqt` - Docking poses

---

## Step 4: Compare Homologs vs Generated Sequences

**Time:** ~1 minute

**IMPORTANT:** Wait for Step 3 to complete first!

```bash
conda activate my_esmfold
python scripts/analysis/compare_homologs_vs_generated.py
```

**Output:**
- `pipeline_results/homologs_vs_generated_comparison.png` - Comprehensive visualization
- `pipeline_results/all_sequences_comparison.csv` - Combined dataset
- `pipeline_results/top10_homologs.csv` - Best natural sequences
- `pipeline_results/top10_generated.csv` - Best AI-designed sequences

---

## Expected Results

### Questions Answered:

1. **Do natural homologs outperform generated sequences?**
   - Compare binding energies and structural quality

2. **Are there natural sequences better than the parent?**
   - Identify homologs with superior binding

3. **What's the best source for experimental validation?**
   - Natural homologs vs AI-designed vs parent enzyme

4. **How diverse are natural vs designed sequences?**
   - Compare binding energy distributions

---

## Quick Start (All Steps)

```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design

# Step 1: Already done
# python scripts/analysis/analyze_homologs_pipeline.py

# Step 2: Submit structure generation
STRUCT_JOB=$(sbatch scripts/structure_docking/run_homologs_structures.sh | awk '{print $4}')
echo "Structure job: $STRUCT_JOB"

# Step 3: Submit docking (depends on structures)
DOCK_JOB=$(sbatch --dependency=afterok:$STRUCT_JOB scripts/structure_docking/run_homologs_docking.sh | awk '{print $4}')
echo "Docking job: $DOCK_JOB"

# Step 4: Run comparison after docking completes
echo "After jobs complete, run:"
echo "conda activate my_esmfold && python scripts/analysis/compare_homologs_vs_generated.py"
```

---

## File Structure

```
pipeline_results/
├── homologs_input.fasta                    # Input: 100 homologs
├── homolog_structures/                     # ESMFold structures
│   └── *.pdb                              # 100 PDB files
├── homolog_plddt_scores.csv               # Structural quality
├── homolog_docking_work/                   # Docking outputs
│   ├── *.pdbqt                            # Receptor and ligand files
│   └── *_out.pdbqt                        # Docking poses
├── homolog_docking_scores.csv             # Binding energies
├── homologs_docked.fasta                  # Sequences passing filters
├── homologs_vs_generated_comparison.png   # Main visualization
├── all_sequences_comparison.csv           # Combined dataset
├── top10_homologs.csv                     # Best natural sequences
└── top10_generated.csv                    # Best AI sequences
```

---

## Troubleshooting

### Structure generation fails
- Check GPU availability: `squeue -p gpu`
- Check CUDA: `nvidia-smi`
- Reduce batch size if OOM errors

### Docking fails
- Verify structures exist: `ls pipeline_results/homolog_structures/*.pdb | wc -l`
- Check OpenBabel: `conda activate docking && which obabel`
- Check Vina: `python -c "from vina import Vina"`

### Comparison script fails
- Ensure all input files exist
- Check file paths in script
- Verify pandas/matplotlib installed

---

## Expected Timeline

| Step | Time | Dependencies |
|------|------|--------------|
| 1. Prepare dataset | 1 min | None |
| 2. Structure generation | 20-30 hours | GPU availability |
| 3. Molecular docking | 60-120 hours | Step 2 complete |
| 4. Comparison analysis | 1 min | Step 3 complete |
| **Total** | **~4-7 days** | - |

---

## Next Steps After Completion

1. **Review comparison results**
   - Check `homologs_vs_generated_comparison.png`
   - Examine `top10_homologs.csv` and `top10_generated.csv`

2. **Select candidates for experimental validation**
   - Best natural homologs
   - Best AI-designed sequences
   - Parent enzyme (control)

3. **Optional: Run DFT on top homologs**
   - Select top 5 homologs
   - Run through Tier 7 DFT analysis
   - Compare electronic stability

---

## Contact

For questions or issues, refer to:
- `docs/archive/TIER6_ANALYSIS_SUMMARY.md` - Generated sequences analysis
- `docs/archive/TIER7_FINAL_RESULTS.md` - DFT validation results
- `docs/archive/PARENT_VS_CANDIDATES_SUMMARY.md` - Parent enzyme comparison

---

**Created:** April 15, 2026  
**Status:** Ready to run
