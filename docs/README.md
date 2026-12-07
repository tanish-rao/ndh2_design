# Documentation index

Start with the [top-level README](../README.md) and [WHICH_FILES_ARE_VALID.md](../WHICH_FILES_ARE_VALID.md).
The second one says which results survived the 2026-08 audit and which did not.

## Current work (wet-lab-first plan)
- [README_gBlock_orders.md](../README_gBlock_orders.md): gBlock strategy, sequences, primers, order status, results
- [EXPERIMENTAL_PANEL.md](../EXPERIMENTAL_PANEL.md): single-site mutation panel
- [gblock_analysis/](../gblock_analysis/): WT vs Block 1 structure comparison; sequences are in `gblock_analysis/sequences/`
- [quinone_calibration_4G73/](../quinone_calibration_4G73/README.md): positive control for quinone placement

## How-to guides (earlier pipeline)
- [Training](guides/HOWTOTRAIN.md)
- [Homolog pipeline](guides/RUN_HOMOLOG_PIPELINE.md)
- [Evaluating generated sequences](guides/AnalyzeGenSLMSequences_README.md)
- [Homolog analysis](guides/HOMOLOG_ANALYSIS_README.md)

## Archive (pre-audit; results not validated)
Every file in [archive/](archive/) carries a banner saying so. They are kept for the record: generation and training
summaries, Tier 3/6/7 results, the original project meta-summary, and old working notes.

## Code layout
| Folder | What is in it |
|---|---|
| `scripts/generation/` | GenSLM sequence generation, DNA conversion, generation config |
| `scripts/training_data/` | Building the training sets and vocabulary |
| `scripts/analysis/` | Analysing generated sequences and homologs, topology |
| `scripts/structure_docking/` | ESMFold, docking, tier-specific helper scripts |
| `tests/` | Small test and smoke-test scripts |
| `acquire_homologs/`, `filter_outputs/`, `filters/`, `genslm/`, `parent_info/`, `train_model/` | Pipeline stages and their outputs |

Scripts assume they are run from the repository root, for example `python scripts/generation/generate_ndh2_sequences.py`.
