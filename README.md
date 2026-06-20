# MPN Deconvolution Analysis (`mpn_decon`)

This repository contains the bioinformatics analysis project for the deconvolution of Myeloproliferative Neoplasms (MPN) datasets.

## Project Directory Structure

The repository is structured to maintain clean separations between raw/processed data, configuration parameters, executable code, and final publication-ready figures:

```text
mpn_decon/
├── data/
│   ├── 00_raw/               # Read-only raw sequence/variant data (fastq, bam, vcf)
│   ├── 01_processed/         # Filtered, trimmed, and aligned intermediate files
│   └── 02_annotations/       # Reference genomes, GTF, or bed files
├── src/                      # Custom modular scripts (Python, R, shell, C)
├── analysis/
│   ├── 01_QC/                # Quality control notebooks (Quarto/Jupyter)
│   ├── 02_alignment/         # Pipeline execution scripts and workflow files
│   └── 03_downstream/        # DEG testing, pathway analysis, and machine learning
├── results/
│   ├── figures/              # Publication-ready plots (.pdf, .png)
│   └── tables/               # Summary statistics and CSV outputs
├── config/                   # Pipeline parameters and workflow configurations
├── docs/                     # Lab notebook, READMEs, and manuscript drafts
├── .gitignore                # Rules for files to exclude from version control
└── README.md                 # Project description and software environment guide (this file)
```

## Getting Started

### 1. Prerequisites
Ensure you have the following package managers installed:
- [Conda / Mamba](https://conda.io/projects/conda/en/latest/user-guide/install/index.html)
- [Git](https://git-scm.com/)

### 2. Setting Up the Environment
To set up a reproducible environment, it is recommended to create a dedicated conda environment. 

Create a configuration file `config/environment.yml` and run:
```bash
conda env create -f config/environment.yml
conda activate mpn_decon
```

### 3. Usage Guidelines
- **Data Integrity:** Keep files in `data/00_raw/` strictly read-only.
- **Reproducibility:** Write pipeline scripts and store configurations in `config/` to allow analysis to be re-run from scratch.
- **Large Files:** Do not commit large datasets to Git. Ensure new large file types are registered in `.gitignore`.
