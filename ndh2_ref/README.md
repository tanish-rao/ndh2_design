# NDH-2 Reference Data

This directory contains reference data and analysis results for NDH-2 protein design project.

## Directory Structure:

```
ndh2_ref/
├── model/                    # Reference FASTA files for training and filtering
│   ├── ref_close_firmicutes_len350-800_dedup.fasta
│   ├── ref_broad_bacteria_len350-800_dedup.fasta
│   ├── seed_Lplantarum_ndh2.fasta
│   └── README.md
└── generate_data/            # Analysis outputs and topology predictions
    ├── biolib_results/       # DeepTMHMM predictions
    ├── tm_helix_counts_*.png # TM helix analysis plots
    └── README.md
```

## Purpose:
1. **Model Training**: Provide NDH-2 sequences for fine-tuning GenSLM model
2. **Filtering Criteria**: Establish benchmarks for sequence quality assessment
3. **Topology Analysis**: Define transmembrane helix requirements for membrane proteins
4. **Similarity Assessment**: Reference sets for BLAST-based filtering

## Key Parameters:
- **Length filter**: 350-800 amino acids
- **TM helix requirement**: ≥4 helices (based on seed topology)
- **Reference sets**: Close (Firmicutes) and broad (all bacteria) for diversity

## Usage in Pipeline:
- Training data for GenSLM fine-tuning
- BLAST database for similarity filtering
- TM topology reference for membrane protein validation
- Seed sequence for generation comparison
