# Essential Files from GenSLM-TrpB for NDH-2 Generation

## ✅ What You NEED (Minimal Set)

### 1. Tokenizer File
**Source:** `/resnick/groups/shapirolab/trao2/GenSLM-TrpB/models/genslm/tokenizer_files/codon_wordlevel_100vocab.json`

**Already copied to:** `/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_genslm_checkpoints/checkpoint-9000/tokenizer.json`

This is the ONLY file you need from GenSLM-TrpB for generation.

---

## ✅ What You ALREADY HAVE

### Your NDH-2 Checkpoint
- Location: `/resnick/groups/shapirolab/trao2/ndh2_design/ndh2_genslm_checkpoints/checkpoint-9000/`
- Contains: `pytorch_model.bin`, `config.json`, `generation_config.json`
- This is your fine-tuned model ready to generate NDH-2 sequences

### Generation Script (Created)
- Location: `/resnick/groups/shapirolab/trao2/ndh2_design/scripts/generation/generate_ndh2_simple.py`
- Standalone script using HuggingFace transformers
- No GenSLM-TrpB dependencies needed

### Reference Data
- Close reference: `/resnick/groups/shapirolab/trao2/ndh2_ref/ref_close_firmicutes_len350-800_dedup.fasta`
- Broad reference: `/resnick/groups/shapirolab/trao2/ndh2_ref/ref_broad_bacteria_len350-800_dedup.fasta`
- Seed sequence: `/resnick/groups/shapirolab/trao2/ndh2_ref/seed_Lplantarum_ndh2.fasta`

---

## 🔧 How to Generate NDH-2 Sequences

```bash
cd /resnick/groups/shapirolab/trao2/ndh2_design

conda run -n genslm_env python scripts/generation/generate_ndh2_simple.py \
  --checkpoint ndh2_genslm_checkpoints/checkpoint-9000 \
  --output_fasta generated_ndh2_raw.fasta \
  --total_seq 1000 \
  --num_seq_per_batch 100 \
  --gpu 0
```

---

## 📋 Optional: Filter Scripts from GenSLM-TrpB

If you want to use the existing filter pipeline, you can adapt these:

### Length Filter
- **File:** `GenSLM-TrpB/filters/length_check.py`
- **Purpose:** Filter sequences by amino acid length (350-800 for NDH-2)

### BLAST Similarity
- **Files:** 
  - `GenSLM-TrpB/filters/run_blast_pairwise.py`
  - `GenSLM-TrpB/filters/parse_blast_output.py`
- **Purpose:** Compare generated sequences to reference sets

### Clustering
- **File:** `GenSLM-TrpB/filters/check_blast_clusters.py`
- **Purpose:** Select diverse representatives

**Note:** These are optional. You can write custom filters or use existing bioinformatics tools.

---

## 🚫 What You DON'T NEED

You do NOT need to copy or use:
- `GenSLM-TrpB/models/genslm/model.py`
- `GenSLM-TrpB/models/genslm/utils.py`
- `GenSLM-TrpB/models/genslm/config.py`
- `GenSLM-TrpB/models/genslm/cmdline/generate.py`
- Any other GenSLM-TrpB Python modules

The simple script uses HuggingFace transformers directly and avoids all the complex dependencies.

---

## 📊 Complete Pipeline Summary

1. **Generate** → Use `scripts/generation/generate_ndh2_simple.py` with your checkpoint
2. **Filter by length** → 350-800 aa
3. **Filter by TM topology** → ≥4 helices (DeepTMHMM already set up)
4. **Filter by BLAST** → Similarity to reference sets
5. **Filter by structure** → ESMFold pLDDT for stability
6. **Cluster** → Select diverse candidates
7. **Validate** → Experimental assays

---

## 🎯 Bottom Line

**You only need ONE file from GenSLM-TrpB:**
- The tokenizer JSON file (already copied to your checkpoint directory)

Everything else is either:
- Already in your checkpoint directory
- Created as standalone scripts
- Optional filter utilities you can adapt as needed
