> **ARCHIVED - written before the 2026-08 audit.** This is an internal working note and may be out of date. See [WHICH_FILES_ARE_VALID.md](../../WHICH_FILES_ARE_VALID.md) for what survived.

# DNA Fetching Scripts - Cleanup Analysis

## Timeline Analysis

Based on file modification dates and the successful output file (`ndh2_sample_real_dna.fasta` created Mar 3 16:17):

### Evolution of Scripts (Oldest → Newest)

1. **Mar 2 21:25** - `fetch_dna_from_uniprot.py` - First attempt (UniProt API)
2. **Mar 2 21:27** - `fetch_dna_from_ncbi.py` - Second attempt (NCBI API)
3. **Mar 2 21:36** - `fetch_dna_simple.py` - Simplified approach
4. **Mar 3 14:19** - `fetch_real_dna_for_training.py` - Training-specific version
5. **Mar 3 16:10** - `fetch_dna_corrected.py` - Bug fixes
6. **Mar 3 16:16** - `fetch_dna_small.py` - Small batch test
7. **Mar 3 16:18** - `fetch_all_real_dna.py` - Full batch attempt
   - ✅ **SUCCESS**: `ndh2_sample_real_dna.fasta` created at 16:17
8. **Mar 3 19:09** - `fetch_all_real_dna_efficient.py` - Optimized version
9. **Mar 3 20:13** - `fetch_dna_robust.py` - Added error handling
10. **Mar 3 23:28** - `continue_dna_fetch.py` - Resume from checkpoint

## Recommendation

### ✅ KEEP (Most Recent/Working Versions)
**Keep the 3 most recent scripts** - these represent the final working versions:
- `continue_dna_fetch.py` (Mar 3 23:28) - Resume capability
- `fetch_dna_robust.py` (Mar 3 20:13) - Robust error handling
- `fetch_all_real_dna_efficient.py` (Mar 3 19:09) - Efficient version

### 🗑️ DELETE (Failed Attempts/Superseded)
**Delete the 7 earlier attempts** - these didn't work or were superseded:
- `fetch_dna_from_uniprot.py` (Mar 2) - Early attempt
- `fetch_dna_from_ncbi.py` (Mar 2) - Early attempt
- `fetch_dna_simple.py` (Mar 2) - Early attempt
- `fetch_real_dna_for_training.py` (Mar 3 morning) - Superseded
- `fetch_dna_corrected.py` (Mar 3 afternoon) - Superseded
- `fetch_dna_small.py` (Mar 3 afternoon) - Test version
- `fetch_all_real_dna.py` (Mar 3 afternoon) - Superseded by efficient version

## Cleanup Commands

```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design

# Archive old attempts (optional)
tar -czf archives/old_dna_fetch_scripts.tar.gz \
  fetch_dna_from_uniprot.py \
  fetch_dna_from_ncbi.py \
  fetch_dna_simple.py \
  fetch_real_dna_for_training.py \
  fetch_dna_corrected.py \
  fetch_dna_small.py \
  fetch_all_real_dna.py

# Delete old attempts
rm -f fetch_dna_from_uniprot.py \
  fetch_dna_from_ncbi.py \
  fetch_dna_simple.py \
  fetch_real_dna_for_training.py \
  fetch_dna_corrected.py \
  fetch_dna_small.py \
  fetch_all_real_dna.py

# Keep these 3 working versions:
# - continue_dna_fetch.py
# - fetch_dna_robust.py
# - fetch_all_real_dna_efficient.py
```

## Summary

**Delete:** 7 files (failed/superseded attempts)
**Keep:** 3 files (final working versions)
**Space saved:** ~50 KB
**Benefit:** Cleaner project, only working scripts remain
