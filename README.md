# MPN Deconvolution Analysis (`mpn_decon`)

This repository contains the full bioinformatics analysis pipeline for the
manuscript: **"CD8 T-cell exhaustion in Myeloproliferative Neoplasms: a
cell-type-resolved whole-blood transcriptomic analysis"**
(Mantas P., Hasselbalch H.C., et al., in preparation 2026).

All analyses are reproducible from publicly available raw data using the
scripts in `src/` executed in the order documented below.

> **Do I need Snakemake or Make?**  
> No. This project uses a single executable shell script (`run_pipeline.sh`)
> as the orchestrator. There is one manual step (Phase 3 — CIBERSORTx web
> upload) that cannot be automated. The pipeline script pauses there and
> tells you exactly what to do.

---

## Quick Start

```bash
# 1. Clone the repository
git clone git@github.com:mantaspanos/mpn_decon.git
cd mpn_decon

# 2. Set up the R environment (R >= 4.3 required)
conda env create -f config/environment.yml
conda activate mpn_decon

# 3. Run Phase 1 + 2 (downloads data and builds reference)
bash run_pipeline.sh sc      # ~2 h — single-cell reference
bash run_pipeline.sh bulk    # ~1.5 h — bulk download + RMA

# 4. Manually upload to CIBERSORTx (see Phase 3 below)

# 5. Continue with the rest
bash run_pipeline.sh deconv  # bMIND, TCA, GSVA scoring
bash run_pipeline.sh stats   # statistical tests
bash run_pipeline.sh figures # publication figures & tables
```

Or run everything at once (pipeline will pause at Phase 3):

```bash
bash run_pipeline.sh all
```

Logs for each script are written to `logs/`.

---

## Repository Structure

```text
mpn_decon/
├── src/                      # All R and shell analysis scripts (execution order below)
├── data/
│   ├── 00_raw/               # Raw CEL files and scRNA-seq downloads (git-ignored)
│   ├── 01_processed/         # Filtered Seurat objects, signature matrices (git-ignored)
│   ├── 02_annotations/       # Reference genomes, cell-type marker lists (git-ignored)
│   └── 03_genesets/          # GMT gene set files — HALLMARK, MSigDB, custom (git-ignored)
├── results/
│   ├── figures/manuscript/   # Publication-ready PDF and PNG figures (git-ignored)
│   └── tables/               # CSV/TSV result tables (git-ignored)
├── config/
│   └── environment.yml       # Conda environment (R + Python dependencies)
├── docs/
│   ├── QC_notes_GSE188288.md
│   ├── QC_notes_GSE244589.md
│   └── deconvolution_validation_notes.md
├── run_pipeline.sh           # ← Master pipeline runner
├── .gitignore
└── README.md
```

---

## Data Sources

| Accession | Study | Batch | n (raw) | Treated excluded |
|-----------|-------|-------|---------|-----------------|
| [GSE26049](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26049) | Skov et al., *Eur J Haematol* 2011 | `_a_` | 90 | 8 |
| [GSE61629](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61629) | Skov et al., *PLoS ONE* 2014 | `_b_` | 66 | 33 |
| [GSE57793](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57793) | Skov et al., *PLoS ONE* 2016 | `_c_` | 124 | 57 |
| [GSE244589](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244589) | He et al. 2024 | scRNA backbone | — | — |
| [GSE188288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188288) | Grieshaber-Bouyer et al. 2021 | Neutrophil reference | — | — |

**Baseline analysis cohort (after exclusions): n = 182** (161 MPN patients + 21 Healthy Controls)  
(ET n=45, PV n=91, PMF n=25, Healthy Controls n=21)

| GEO Accession | Batch ID | Healthy Controls | ET | PV | PMF | Total MPN |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| **GSE26049** | `_a_` | 21 | 16 | 36 | 8 | **60** |
| **GSE61629** | `_b_` | — | 8 | 22 | 4 | **34** |
| **GSE57793** | `_c_` | — | 21 | 33 | 13 | **67** |
| **Total** | **All** | **21** | **45** | **91** | **25** | **161** |

> **Note on the missing 183rd sample:** GSM639680 ("MPD") from GSE26049 is
> excluded. It carries an ambiguous clinical label that cannot be mapped to
> ET, PV, or PMF without additional clinical data not present in the public
> record. See `src/download_geo_cel_files.R` §2 for the full rationale.

---

## Execution Pipeline

### Phase 1 — Single-Cell Reference Generation

Builds the CIBERSORTx signature matrix from two public scRNA-seq datasets.

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/download_gse244589.R` | Download MPN scRNA backbone (He et al. 2024) |
| 2 | `src/qc_gse244589.R` | Per-cell QC (nFeature, MT%, log10GenesPerUMI) |
| 3 | `src/filter_gse244589.R` | Apply QC filters matching He et al. thresholds |
| 4 | `src/annotate_gse244589.R` | Seurat clustering + SingleR cell-type labelling |
| 5 | `src/download_gse188288.R` | Download neutrophil scRNA reference |
| 6 | `src/qc_gse188288.R` | Neutrophil QC |
| 7 | `src/filter_gse188288.R` | Neutrophil filtering |
| 8 | `src/decontaminate_gse188288.R` | Remove T-cell / RBC contaminating lineages |
| 9 | `src/build_signature_matrix.R` | Merge + downsample → CIBERSORTx reference matrix |

```bash
bash run_pipeline.sh sc
```

---

### Phase 2 — Bulk Data Download & RMA Preprocessing

Downloads all three GEO microarray cohorts and produces the joint RMA matrix.

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/download_geo_cel_files.R` | Download CEL files from GEO; rename to `_a_/_b_/_c_` convention |
| 2 | `src/prepare_bulk_for_cibersort.R` | Joint RMA normalisation; exclude treated samples; annotate probes → genes |
| 3 | `src/prepare_ifna_matrix.R` | Process paired IFN-alpha treatment CEL files for paired recovery analysis |

```bash
bash run_pipeline.sh bulk
```

Outputs:
- `results/tables/MPN_bulk_log2_RMA.txt` — for bMIND / GSVA
- `results/tables/MPN_bulk_linear_CIBERSORTx_input.txt` — for CIBERSORTx
- `results/tables/IFNA_paired_bulk_expression_log2.txt` — for IFN-a paired analysis

---

### Phase 3 — CIBERSORTx (⚠️ Manual Web Step)

CIBERSORTx is a licensed web service and cannot be automated locally. Two separate deconvolution runs are required for this pipeline.

1. Go to **https://cibersortx.stanford.edu**
2. Select **"Impute Cell Fractions"**

**Run 1: LM22 Proportions (Required for bMIND/TCA Imputation)**
- **Mixture file:** `results/tables/MPN_bulk_linear_CIBERSORTx_input.txt`
- **Signature matrix file:** `LM22 (22 immune cell types)` (Built-in option)
- **Batch correction:** Enable S-Mode
- **Quantile normalization:** Disable (data is already RMA-normalised)
- Download results and save as: `results/tables/CIBERSORTx_results/LM22_ref.csv`

**Run 2: Custom scRNA-seq reference (Required for Concordance Validation)**
- **Mixture file:** `results/tables/MPN_bulk_linear_CIBERSORTx_input.txt`
- **Signature matrix file:** `data/01_processed/CIBERSORTx_scRNA_reference.txt`
- **Batch correction:** Enable S-Mode
- **Quantile normalization:** Disable
- Download results and save as: `results/tables/CIBERSORTx_results/custom_scRNAseq_ref.csv`

> **Note on dual CIBERSORTx runs:**  
> - **Run 1 (LM22):** Generates 22-lineage cell fraction estimates used as input priors for bMIND and TCA high-resolution imputation (`src/run_bmind.R` and `src/run_tca.R`).  
> - **Run 2 (Custom scRNA):** Generates cell fractions based on your single-cell reference matrix, used to validate lineage proportion concordance between standard LM22 and single-cell signatures (`src/compare_cibersortx_results.R`).

Then continue with Phase 4.

---

### Phase 4 — Cell-Type Imputation & Scoring

Runs bMIND, TCA, and bulk GSVA on the RMA matrix using CIBERSORTx cell fractions as priors.

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/derive_exhaustion_signature.R` | Fetch Wherry CD8 exhaustion + Yao ISG signatures from MSigDB |
| 2 | `src/run_enrichment_scoring.R` | GSVA, ssGSEA, singscore on bulk matrix |
| 3 | `src/run_bmind.R` | bMIND Bayesian CTS expression imputation |
| 4 | `src/run_tca.R` | TCA (Tensor Composition Analysis) CTS imputation |
| 5 | `src/run_gedit.sh` | GEDIT proportion estimation (Python, optional validation) |

```bash
bash run_pipeline.sh deconv
```

> **bMIND install:** `devtools::install_github('randel/MIND')`  
> **GEDIT install:** `git clone https://github.com/BNadel/GEDIT.git src/tools/GEDIT`

---

### Phase 5 — Statistical Analyses

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/analyze_bmind_cd8.R` | CD8 exhaustion + metabolic signatures in bMIND imputed compartment |
| 2 | `src/analyze_bmind_cd4_specificity.R` | CD4 specificity control (confirms CD8-specific signal) |
| 3 | `src/check_batch_stratified_correlation.R` | Correlation stability across GSE batches |
| 4 | `src/benchmark_tca_and_proportions.R` | TCA vs bMIND method agreement |
| 5 | `src/compute_discriminator_gene_correlations.R` | Section 1 discriminator gene correlation metrics |
| 6 | `src/run_ifna_recovery_analysis.R` | IFN-alpha2 paired treatment recovery (ISG positive control) |
| 7 | `src/check_isg_outlier_robustness.R` | ISG result robustness to outlier removal |
| 8 | `src/check_bulk_isg.R` | ISG signal confirmation in raw bulk data |

```bash
bash run_pipeline.sh stats
```

---

### Phase 6 — Figures & Manuscript Tables

| Step | Script | Output |
|------|--------|--------|
| 1 | `src/generate_fig1_validation.R` | Fig 1: Deconvolution validation |
| 2 | `src/generate_fig2_core_finding.R` | Fig 2: CD8 exhaustion in MPN |
| 3 | `src/generate_fig3_subtypes.R` | Fig 3: ET / PV / PMF stratification |
| 4 | `src/generate_fig4_ifna_recovery.R` | Fig 4: IFN-alpha2 treatment recovery |
| 5 | `src/generate_suppfig_s2_cd4.R` | Supp Fig S2: CD4 control |
| 6 | `src/generate_suppfig_s3_heatmap.R` | Supp Fig S3: Master heatmap |
| 7 | `src/generate_suppfig_s4_parainflammation.R` | Supp Fig S4: Parainflammation |
| 8 | `src/generate_master_heatmap.R` | Extended heatmap (all compartments) |
| 9 | `src/generate_publication_tables.R` | Supplementary data tables |

```bash
bash run_pipeline.sh figures
```

All figures → `results/figures/manuscript/`  
All tables → `results/tables/`

---

## Methodological Notes

### Why no ComBat batch correction?
ComBat shifts gene expression means and variances across batches, destroying
the linear ratios between genes that CIBERSORTx relies on to solve its
deconvolution equations. CIBERSORTx's internal S-Mode batch correction handles
the residual technical batch effect between the microarray mixture and the
scRNA-seq reference.

### Why impute the CD8 parent compartment, not CD8_Exhausted directly?
CD8-exhausted T-cells are too rare a subpopulation (~1–2% of whole blood) for
direct deconvolution from bulk microarray data to be statistically stable.
We instead impute the full **CD8 T-cell compartment** (~5–12% of white blood
cells) using bMIND/TCA, then score exhaustion *within* that imputed matrix
using GSVA. This completely solves the rarity/noise problem while preserving
the biological claim: functional exhaustion is assessed specifically within
the CD8+ T-cell compartment, independent of circulating cell counts.

### Why retain CD8 and CD4 memory cells despite low fractions?
In whole blood, granulocytes dominate (50–70% of leukocytes). Lymphocyte
subsets naturally sit at 0.5–3% of total blood RNA. Dropping CD8/CD4 columns
would force the deconvolution model to attribute CD8 transcripts
(CD8A, CD8B, cytotoxins) to other cell types, confounding all other estimates.
See `README` methodological note on the 1% filter.

---

## Environment Setup

```bash
conda env create -f config/environment.yml
conda activate mpn_decon
```

Key R packages: `Seurat`, `SingleR`, `affy`, `hgu133plus2.db`, `MIND` (bMIND),
`TCA`, `GSVA`, `singscore`, `GEOquery`, `limma`, `dplyr`, `ggplot2`, `gt`.

Key Python packages (GEDIT only): `numpy`, `pandas`, `scipy`.
