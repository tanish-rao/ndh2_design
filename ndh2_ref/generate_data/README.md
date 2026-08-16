# Generate Data Folder

This folder contains data generation and analysis outputs for NDH-2 reference sequences.

## Contents:

### `biolib_results/`
- DeepTMHMM topology prediction results for reference FASTA files
- Contains GFF3 format output with transmembrane helix predictions
- Used to define TM topology filtering criteria (≥4 helices, C-terminal bias)

### TM Helix Analysis Plots
- `tm_helix_counts_histogram.png` - Distribution of TM helix counts in all sequences
- `tm_helix_counts_histogram_membrane_subset.png` - TM helix distribution for membrane proteins only
- `tm_helix_counts_close_vs_broad.png` - Comparison between close Firmicutes and broad bacteria sets
- `tm_midpoint_position_density.png` - Positional density of TM helix midpoints
- `tm_midpoint_position_density_membrane_subset.png` - Positional density for membrane subset

## Purpose:
These files were generated to understand the transmembrane topology patterns in NDH-2 reference sequences and establish filtering criteria for generated sequences.

## Key Findings:
- Bimodal distribution: many sequences with 0 TM helices, subset with 8-18 helices
- Seed NDH-2 has 4 TM helices in C-terminal half
- Filtering criteria: ≥4 TM helices with C-terminal bias
