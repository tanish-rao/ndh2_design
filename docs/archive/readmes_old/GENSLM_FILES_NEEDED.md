# GenSLM Files Needed for NDH-2 Generation

## Approach 1: Simple HuggingFace-based Generation (RECOMMENDED)

### Required Files:
1. **Your NDH-2 checkpoint** (already have):
   - `/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_genslm_checkpoints/checkpoint-9000/`
   - Contains: `pytorch_model.bin`, `config.json`, `generation_config.json`

2. **Generation script** (created):
   - `/resnick/groups/shapirolab/trao2/ndh2_design/scripts/generation/generate_ndh2_simple.py`
   - Uses transformers library directly, no GenSLM-TrpB dependencies

3. **Python dependencies**:
   - `transformers==4.21.3` (or compatible)
   - `torch` (already installed)
   - `biopython` (for translation)

### Usage:
```bash
conda run -n genslm_env python scripts/generation/generate_ndh2_simple.py \
  --checkpoint ndh2_genslm_checkpoints/checkpoint-9000 \
  --output_fasta generated_ndh2_raw.fasta \
  --total_seq 1000 \
  --num_seq_per_batch 100 \
  --gpu 0
```

---

## Approach 2: Using GenSLM-TrpB Pipeline (Complex, many dependencies)

### Core GenSLM-TrpB Files Needed:

1. **Model code**:
   - `GenSLM-TrpB/models/genslm/model.py` - DNATransformer class
   - `GenSLM-TrpB/models/genslm/utils.py` - non_redundant_generation, seqs_to_fasta
   - `GenSLM-TrpB/models/genslm/config.py` - ModelSettings (needs Pydantic v2 fixes)

2. **Generation scripts**:
   - `GenSLM-TrpB/models/genslm/cmdline/generate.py` - main generation entry point
   - `GenSLM-TrpB/models/genslm/cmdline/generate_using_env_variables.py` - for multi-GPU

3. **Tokenizer**:
   - `GenSLM-TrpB/models/genslm/tokenizer_files/codon_wordlevel_100vocab.json`

4. **Config file** (created):
   - `/resnick/groups/shapirolab/trao2/ndh2_design/scripts/generation/generate_ndh2_config.yaml`

### Dependencies (many conflicts):
- `pytorch-lightning` (specific version needed)
- `lightning-transformers` (deprecated, compatibility issues)
- `deepspeed`
- `pydantic-settings` (v2)
- `transformers==4.21.3` (specific version for lightning-transformers)

### Issues encountered:
- Pydantic v1 → v2 migration needed
- `transformers.deepspeed` module missing in newer versions
- `pytorch_lightning.profiler` import errors
- Complex dependency chain with version conflicts

---

## Filtering Pipeline (Post-Generation)

### Filter Scripts from GenSLM-TrpB:
1. **Length filter**:
   - `GenSLM-TrpB/filters/length_check.py`
   - Filter: 350-800 aa for NDH-2

2. **BLAST similarity**:
   - `GenSLM-TrpB/filters/run_blast_pairwise.py`
   - `GenSLM-TrpB/filters/parse_blast_output.py`
   - Compare against reference FASTAs

3. **Clustering**:
   - `GenSLM-TrpB/filters/check_blast_clusters.py`
   - Select diverse representatives

### Additional Filters for NDH-2:
4. **TM topology** (new):
   - Use DeepTMHMM via BioLib
   - Filter: ≥4 TM helices, C-terminal bias
   - Already set up in `genslm_env`

5. **ESMFold pLDDT** (stability):
   - Not in GenSLM-TrpB repo
   - Need to add: run ESMFold, filter by pLDDT > threshold (e.g., 70)

---

## Reference Data for NDH-2:

1. **Close reference** (Firmicutes):
   - `/resnick/groups/shapirolab/trao2/ndh2_ref/ref_close_firmicutes_len350-800_dedup.fasta` (447 seq)
   - Membrane subset: `ref_close_firmicutes_len350-800_dedup_tm_ge4.fasta` (56 seq)

2. **Broad reference** (Bacteria):
   - `/resnick/groups/shapirolab/trao2/ndh2_ref/ref_broad_bacteria_len350-800_dedup.fasta` (1593 seq)

3. **Seed sequence**:
   - `/resnick/groups/shapirolab/trao2/ndh2_ref/seed_Lplantarum_ndh2.fasta`

---

## Recommended Workflow:

1. **Generate sequences** using simple script (Approach 1)
2. **Filter by length**: 350-800 aa
3. **Filter by TM topology**: ≥4 helices using DeepTMHMM
4. **Filter by BLAST similarity**: to reference sets
5. **Filter by pLDDT**: ESMFold structure prediction
6. **Cluster for diversity**: select representatives
7. **Final candidates**: ready for experimental validation

---

## Summary:

**You DON'T need the full GenSLM-TrpB repo** for NDH-2 generation. The simple HuggingFace-based approach (Approach 1) is sufficient and avoids dependency hell.

**You DO need**:
- Your NDH-2 checkpoint (already have)
- Simple generation script (created: `scripts/generation/generate_ndh2_simple.py`)
- Filter scripts (can adapt from GenSLM-TrpB or write custom)
- Reference FASTAs (already have)
- DeepTMHMM for topology (already set up)
