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
14. **Run GEDIT (cell-type proportion estimation, Python):**
    Estimates cell-type proportions using the Gene Expression Deconvolution Interactive Tool
    (GEDITv3.0). Requires cloning the GEDIT repo first:
    ```bash
    git clone https://github.com/BNadel/GEDIT.git src/tools/GEDIT
    bash src/run_gedit.sh
    ```
    Output: `results/tables/GEDIT_results/GEDIT_MPN_scRNA_proportions.tsv`

15. **Run TCA (cell-type-specific expression, R):**
    Runs Tensor Composition Analysis to impute per-sample CTS expression matrices for
    each parent immune compartment. Then runs ssGSEA on the imputed CD8 T-cell matrix
    to evaluate exhaustion without the bulk dilution problem. Requires the `TCA` package
    (already installed). See methodological note below.
    ```bash
    Rscript src/run_tca.R
    ```
    Outputs:
    - `results/tables/TCA_model.rds`
    - `results/tables/TCA_CTS_expression.rds`
    - `results/tables/TCA_cd8_ssGSEA_scores.csv`
    - `results/figures/tca/cd8_exhaustion_ssgsea_boxplot.pdf`


## Methodological Note on Cell-Type Deconvolution and Exhaustion Scoring

DO NOT try to ask bMIND/TCA to impute a tiny, sub-cluster label like CD8_Exhausted_T_Cells directly from the bulk data. Because that specific phenotype is too rare, the signal-to-noise ratio in the microarray will fail, giving you noisy or flat data.

DO ask bMIND/TCA to impute the parent compartment: CD8_T_Cells. CD8+ T-cells generally make up ~5–12% of white blood cells. This is a massive, highly robust signal that bMIND or TCA can easily and cleanly extract from an Affymetrix microarray without getting lost in the background noise.

The Execution: Once bMIND hands you the cleanly reconstructed, sample-by-sample expression matrix for the entire CD8+ T-cell compartment, you run your Exhaustion GSVA and Cytotoxicity GSVA directly on that imputed CD8 matrix.

By doing this, you solve the rarity/noise problem completely because you unmixed the broad lineage first, while 100% preserving your breakthrough claim: "We evaluated the functional exhaustion state specifically within the CD8+ T-cell compartment, independent of circulating cell numbers."

## Methodological Note on Cell-Type Thresholds in Whole Blood Deconvolution

### Why T-cell fractions can dip near or below 1%
The input data comes from whole blood profiling. In whole blood, granulocytes (specifically Neutrophils, which CIBERSORTx de-mixes) typically make up 50% to 70% of the total leukocyte count, and monocytes take up another large portion. As a result, lymphocyte subsets like CD8 T-cells and CD4 memory resting cells naturally make up a very small percentage of the total blood RNA (often ranging between 0.5% and 3%). Therefore:
- A fraction around 1% is biologically expected for whole blood, not a sign of poor quality or technical failure.
- Because they sit right on the border of 1%, minor sample-to-sample fluctuations in a smaller cohort (66 samples here vs 183 in the baseline) can push the mean fraction just below 1% (e.g., to 0.9%).

### The "Absorbed Signal" Problem
If we drop CD8 T-cells from the fractions matrix $W$, the TCA model will be forced to attribute the bulk CD8 transcripts (like *CD8A*, *CD8B*, and cytotoxins) to other cells (like Neutrophils or Monocytes). This would confound and distort the deconvolution of those other cell types.

### Why the 1% filter exists
The 1% filter is a mathematical safety net designed to drop cell types that are virtually absent (often 0.0% in almost all samples, like Eosinophils or Mast cells activated). Including columns with almost all zeros makes the matrix inversion unstable. Since CD8 and CD4 memory resting cells are present in all samples (just at low fractions), they do not cause this instability.

By explicitly retaining CD8 and CD4 memory resting cells, we align this analysis perfectly with the baseline paper and ensure that the deconvolution of the T-cell compartments remains clean and uncontaminated by other lineages.
