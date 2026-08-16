# NDH2 Design — Start Here Index

A compact guide to the essential files in this folder so you can navigate quickly.

## Project Overview and Decisions
- [NDH2_PROJECT_META_SUMMARY.md](./NDH2_PROJECT_META_SUMMARY.md)
- [TIER7_FINAL_RESULTS.md](./TIER7_FINAL_RESULTS.md)
- [TIER7_SETUP_SUMMARY.md](./TIER7_SETUP_SUMMARY.md)
- [TIER7_ORCA_SETUP_DOCUMENTATION.md](./TIER7_ORCA_SETUP_DOCUMENTATION.md)

## Reproduce Core Workflows
- Training: [HOWTOTRAIN.md](./HOWTOTRAIN.md)
- Homolog pipeline: [RUN_HOMOLOG_PIPELINE.md](./RUN_HOMOLOG_PIPELINE.md)
- Generated sequence evaluation: [AnalyzeGenSLMSequences_README.md](./AnalyzeGenSLMSequences_README.md)

## Generate Candidates (Primary)
- Config: [generate_ndh2_config.yaml](./generate_ndh2_config.yaml)
- Generation scripts:
  - [generate_ndh2_sequences.py](./generate_ndh2_sequences.py)
  - [generate_10k_sequences.py](./generate_10k_sequences.py)
- Post-generation analysis:
  - [analyze_generated_sequences.py](./analyze_generated_sequences.py)
  - [analyze_10k_sequences.py](./analyze_10k_sequences.py)

## Structure & Topology Evaluation
- ESMFold:
  - [run_esmfold_standalone.py](./run_esmfold_standalone.py)
  - [analyze_esmfold_results.py](./analyze_esmfold_results.py)
  - Status summary: [TIER3_ESMFOLD_STATUS.md](./TIER3_ESMFOLD_STATUS.md)
- Topology (TM prediction and filtering):
  - [run_homolog_topology.py](./run_homolog_topology.py)
  - Results summary: [HOMOLOG_TOPOLOGY_FILTERED_RESULTS.md](./HOMOLOG_TOPOLOGY_FILTERED_RESULTS.md)

## Compare AI vs. Natural Homologs
- Comparison scripts:
  - [compare_homologs_vs_generated.py](./compare_homologs_vs_generated.py)
  - [compare_parent_to_candidates.py](./compare_parent_to_candidates.py)
- Homolog docs:
  - [HOMOLOG_ANALYSIS_README.md](./HOMOLOG_ANALYSIS_README.md)
  - [HOMOLOG_ANALYSIS_RESULTS.md](./HOMOLOG_ANALYSIS_RESULTS.md)
- Narrative & tables: [NDH2_PROJECT_META_SUMMARY.md](./NDH2_PROJECT_META_SUMMARY.md)

## Key Outputs to Inspect
- Generated proteins: [ndh2_10k_generated_proteins.fasta](./ndh2_10k_generated_proteins.fasta)
- Generated DNA: [ndh2_10k_generated_dna.txt](./ndh2_10k_generated_dna.txt)
- Summaries/analytics:
  - [ndh2_10k_analysis_summary.txt](./ndh2_10k_analysis_summary.txt)
  - [ndh2_10k_analysis_detailed.csv](./ndh2_10k_analysis_detailed.csv)
  - [generated_sequences_analysis.csv](./generated_sequences_analysis.csv)
- Final picks: [top_candidate_ndh2_10k_generated_1023.fasta](./top_candidate_ndh2_10k_generated_1023.fasta)

## Dataset Prep and Reference Sets (Secondary)
- Data prep utilities: `create_*training*`, `create_*tier*`, [create_vocab.py](./create_vocab.py), [format_sequences.py](./format_sequences.py)
- Reference/training sets:
  - [ndh2_training_balanced.fasta](./ndh2_training_balanced.fasta), [ndh2_training_balanced.txt](./ndh2_training_balanced.txt)
  - [ndh2_family_all.fasta](./ndh2_family_all.fasta), [ndh2_family_filtered.fasta](./ndh2_family_filtered.fasta)
  - [ndh2_broad_all.fasta](./ndh2_broad_all.fasta), [membrane_ndh2_large_set.fasta](./membrane_ndh2_large_set.fasta)

## Usually Safe to Ignore (Day-to-Day)
- Tests and harnesses: files starting with `test_` and small sample FASTAs
- Very large intermediates: [ndh2_data.json](./ndh2_data.json) and older large dumps you’re not analyzing right now
- Reference figures: `reference_figure*.png`
- Staging/empty folders unless actively used: `archives/`, `dna_fetching_scripts/`, `genslm*/`, `logs/`, `model/`, `ndh2_*_trained/`, `ndh2_final_model/`, `pipeline_results/`, `slurm_scripts/`

---

Tip: If you’re regenerating candidates, start with the config, run a generation script, then inspect the “Key Outputs to Inspect” files before moving on to ESMFold/topology.
