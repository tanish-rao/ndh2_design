# Model Reference Data

This folder contains reference FASTA files used for NDH-2 model training and filtering.

## Reference FASTA Files:

### Close Reference Set (Firmicutes)
- `ref_close_firmicutes_raw.fasta` - Raw NDH-2 sequences from close Firmicutes relatives
- `ref_close_firmicutes_len350-800_dedup.fasta` - Filtered: length 350-800 aa, deduplicated (447 sequences)
- `ref_close_firmicutes_len350-800_dedup_tm_ge4.fasta` - Subset: ≥4 TM helices (56 sequences)
- `ref_close_firmicutes_len350-800_dedup_tm3-6.fasta` - Empty file (no sequences with 3-6 TM helices)

### Broad Reference Set (Bacteria)
- `ref_broad_bacteria_raw.fasta` - Raw NDH-2 sequences from diverse bacteria
- `ref_broad_bacteria_len350-800_dedup.fasta` - Filtered: length 350-800 aa, deduplicated (1593 sequences)
- `ref_broad_bacteria_len350-800_dedup_subsample500.fasta` - Subsample for BioLib runtime limits
- `ref_broad_bacteria_len350-800_dedup_subsample200.fasta` - Smaller subsample for quick testing

### Seed Sequence
- `seed_Lplantarum_ndh2.fasta` - *L. plantarum* NDH-2 seed sequence for testing and comparison

## Usage:
- **Training data**: Used for fine-tuning GenSLM model on NDH-2 sequences
- **BLAST filtering**: Compare generated sequences against these references
- **Topology analysis**: Define TM helix filtering criteria
- **Similarity assessment**: Ensure generated sequences are NDH-2-like but not identical

## Filtering Criteria Applied:
1. Length: 350-800 amino acids
2. Deduplication: Remove identical sequences
3. TM helices: ≥4 helices for membrane subset (based on seed topology)
