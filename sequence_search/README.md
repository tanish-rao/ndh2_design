# Sequence Search (NDH2)

This folder contains scripts that search web-based resources (e.g., UniProt) for NDH2 sequences and prepare training-ready sets.

## Primary script
- `broad_ndh2_search.py` — queries databases, filters/deduplicates NDH2 candidates, performs simple membrane heuristics, and writes datasets.

## Expected outputs
When you run `broad_ndh2_search.py`, it produces:
- `ndh2_broad_all.fasta` — all analyzed sequences
- `ndh2_training_balanced.fasta` — balanced training subset
- `ndh2_training_balanced.txt` — protein sequences as plain text (one per line)
- `ndh2_training_metadata.json` — counts and summary stats

## Output location
- By default, the script writes to the current working directory.
- To keep things tidy, collect outputs under `./outputs/` after running:

```bash
python broad_ndh2_search.py
mv ndh2_broad_all.fasta ndh2_training_balanced.fasta ndh2_training_balanced.txt ndh2_training_metadata.json outputs/
```

If you prefer, I can update the script to write directly into `./outputs/` automatically. Let me know.
