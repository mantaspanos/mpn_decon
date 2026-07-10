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

## Pipeline Execution Sequence

To run the full deconvolution and scoring pipeline from scratch, run the scripts in the following order:

### Phase 1: Single-Cell Reference Generation
1. **Download scRNA-seq Backbone (GSE244589):**
   ```bash
   Rscript src/download_gse244589.R
   ```
2. **Quality Control for Backbone:**
   ```bash
   Rscript src/qc_gse244589.R
   ```
3. **Filter Backbone Cells:**
   ```bash
   Rscript src/filter_gse244589.R
   ```
4. **Annotate Backbone Cell Types:**
   Runs SingleR automated cell-type annotation on the backbone dataset.
   ```bash
   Rscript src/annotate_gse244589.R
   ```
5. **Download Neutrophil scRNA-seq (GSE188288):**
   ```bash
   Rscript src/download_gse188288.R
   ```
6. **Quality Control for Neutrophils:**
   ```bash
   Rscript src/qc_gse188288.R
   ```
7. **Filter Neutrophil Cells:**
   ```bash
   Rscript src/filter_gse188288.R
   ```
8. **Decontaminate Neutrophils:**
   Removes contaminating lineages (T-cells, RBCs) from the filtered neutrophil dataset.
   ```bash
   Rscript src/decontaminate_gse188288.R
   ```
9. **Build Signature Matrix:**
   Merges the annotated backbone with decontaminated neutrophils using gene union, downsamples each lineage, and exports a CIBERSORTx-ready reference matrix.
   ```bash
   Rscript src/build_signature_matrix.R
   ```

### Phase 2: Bulk Data Processing
10. **Prepare Bulk Data for Deconvolution and Scoring:**
    Processes the raw CEL microarray files. Outputs both log2 RMA values (for bMIND, TOAST, GSVA) and linear back-transformed values (for CIBERSORTx).
    ```bash
    Rscript src/prepare_bulk_for_cibersort.R
    ```

### Phase 3: Gene Signature & Scoring
11. **Fetch Exhaustion Gene Signature:**
    Fetches the John Wherry CD8 T-cell exhaustion signatures from MSigDB.
    ```bash
    Rscript src/derive_exhaustion_signature.R
    ```
12. **Run Enrichment Scoring (GSVA, ssGSEA, singscore):**
    Performs enrichment scoring using three algorithms on the bulk microarray datasets.
    ```bash
    Rscript src/run_enrichment_scoring.R
    ```
13. **Run bMIND Cell-Type-Specific Differential Expression:**
    Estimates cell-type-specific (CTS) gene expression from the bulk microarray data
    using the CIBERSORTx LM22 cell fractions as input proportions. Also runs CTS-DE
    (MPN vs Healthy) per cell type using a Bayesian model with non-informative prior.
    Requires the `MIND` package: `devtools::install_github('randel/MIND')`
    ```bash
    Rscript src/run_bmind.R
    ```

