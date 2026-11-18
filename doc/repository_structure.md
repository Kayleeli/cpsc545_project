
# Repository Structure (last updated: up to data splitting)

```text
cpsc545_project/
├── R/                              # Reusable R functions
│   ├── data_acquisition.R          # Download and source validation utilities
│   ├── data_processing.R           # Data parsing and sequence preparation
│   ├── genome_validation.R         # GRCh38 validation and sequence extraction
│   └── cross_validation.R          # Paired data validation and grouping utilities
│
├── scripts/                        # Executable data preparation scripts
│   ├── 01_download_data.R          # Download ENCODE, JASPAR and GRCh38
│   ├── 02_prepare_sequences.R      # Generate positive and negative DNA windows
│   └── 03_create_splits.R          # Create chromosome-based train/test split
│
├── config/
│   └── config.yaml                 # Project parameters and file paths
│
├── data/                           # Local data (not committed)
│   ├── raw/
│   │   ├── .gitkeep
│   │   └── ENCFF843VHC.bed.gz      # Downloaded ENCODE K562 CTCF peaks
│   ├── reference/
│   │   ├── .gitkeep
│   │   ├── hg38.fa                 # GRCh38 reference genome
│   │   ├── MA0139.1.jaspar         # JASPAR CTCF motif
│   │   └── provenance.tsv          # Data source and checksum information
│   ├── processed/
│   │   ├── .gitkeep
│   │   └── windows.rds             # Prepared positive and negative sequences
│   └── splits/
│       ├── .gitkeep
│       ├── train.rds               # Training dataset
│       ├── test.rds                # Testing dataset
│       └── membership.tsv          # Split membership information
│
├── tests/
│   ├── testthat.R                  # Test runner
│   └── testthat/
│       ├── helper-project.R        # Shared test utilities
│       └── test_data_processing.R  # Data processing tests
│
├── docs/
│   ├── README.md                   # Setup and reproduction instructions
│   ├── repository_structure.md     # Repository organization
│   └── workflow_dag.md             # Scientific workflow diagram
│
├── renv/
│   ├── activate.R                  # Environment activation
│   ├── settings.json               # renv configuration
│   ├── .gitignore
│   └── README.md
│
├── .Rprofile                       # Activate renv
├── .gitattributes
├── .gitignore                      # Exclude local data and temporary files
├── renv.lock                       # Locked R package dependencies
└── LICENSE
```

Files under `data/` are generated locally by the pipeline. They will not appear in a fresh clone, except for `.gitkeep` files.

## Directory Purposes

| Directory | Purpose |
|---|---|
| `R/` | Reusable functions for downloading, processing and validating data |
| `scripts/` | Executable scripts for each pipeline step |
| `config/` | Configuration parameters and paths |
| `data/raw/` | Downloaded ENCODE experimental data |
| `data/reference/` | Reference genome, motif and provenance |
| `data/processed/` | Prepared positive and negative DNA sequences |
| `data/splits/` | Chromosome-based training and testing datasets |
| `tests/` | Automated tests for data processing |
| `docs/` | Setup instructions and workflow documentation |
| `renv/` | Reproducible R package environment |