# MPN Deconvolution Analysis (`mpn_decon`)

This repository contains the full bioinformatics analysis pipeline for the
manuscript: **"Dissecting CD8+ T-cell exhaustion and metabolic dysfunction in myeloproliferative neoplasms via transcriptomic deconvolution"**
(Mantas P., Shorter J., in preparation 2026).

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

# 2. Set up the R environment (R 4.4.1)
conda env create -f config/environment.yml
conda activate mpn_decon

# 3. Run Phase 1 + 2 (downloads data and builds reference)
bash run_pipeline.sh sc      # ~2 h — single-cell reference
bash run_pipeline.sh bulk    # ~5 min — public GEO download + RMA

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
├── src/                      # All R analysis scripts (execution order below)
├── data/
│   ├── 00_raw/               # Raw CEL files and scRNA-seq downloads (git-ignored)
│   ├── 01_processed/         # Filtered Seurat objects (git-ignored)
│   ├── 02_annotations/       # Reference genomes, cell-type marker lists (git-ignored)
│   └── 03_genesets/          # Curated GMT gene set files — HALLMARK, MSigDB, Yao 21-ISG (tracked)
├── results/
│   ├── figures/manuscript/   # Final manuscript PDF & PNG figures (Figs 1–4, Supp Figs S1–S3)
│   └── tables/               # Final manuscript summary CSVs (large matrices/.rds git-ignored)
├── config/
│   └── environment.yml       # Conda environment (R / Bioconductor dependencies)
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

All analyses use exclusively publicly deposited NCBI GEO datasets. Every microarray sample maps 1-to-1 to a public GSM accession on Affymetrix HG-U133 Plus 2.0 (`GPL570`).

| Accession | Study | Batch | n (raw) | Excluded (baseline) | Retained (baseline) |
|-----------|-------|-------|---------|---------------------|---------------------|
| [GSE26049](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26049) | Skov et al., *Eur J Haematol* 2011 | `dt1` (`_a_` / `Ctrl_`) | 90 *(excludes 1 ambiguous MPD, `GSM639680`)* | 8 cytoreductively treated | **82** (`21` Controls + `61` MPN) |
| [GSE61629](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61629) / [GSE57793](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57793) | Skov et al., *PLoS ONE* 2014 / 2016 | `dt2` (`_b_`) | 66 (`GSE57793`; 33 baseline shared with `GSE61629`) | 33 on-treatment IFN-α2 | **33** untreated MPN |
| [GSE244589](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244589) | He et al. 2024 | scRNA backbone | — | — | Used for scRNA-seq validation & reference |
| [GSE188288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188288) | Grieshaber-Bouyer et al. 2021 | Neutrophil reference | — | — | Used for scRNA-seq reference |

**Baseline analysis cohort (after exclusions): n = 115** (**94 MPN patients** + **21 Healthy Controls**)  
(ET n = 24, PV n = 57, PMF n = 13, Healthy Controls n = 21)

**Paired longitudinal IFN-α2 cohort (`GSE57793`): n = 66 arrays (33 matched baseline + on-treatment pairs)**

| GEO Accession | Batch ID | Healthy Controls | ET | PV | PMF | Total MPN |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|
| **GSE26049** | `dt1` | 21 | 16 | 36 | 9 | **61** |
| **GSE61629 / GSE57793** | `dt2` | — | 8 | 21 | 4 | **33** |
| **Total** | **All** | **21** | **24** | **57** | **13** | **94** |

### Data Provenance Note
- **Public GEO-only cohort (`n = 115` baseline; `n = 94` MPN):** An earlier internal version of this pipeline included an unpublished collaborator microarray batch (`_c_` / `dt3`, 124 raw arrays; 67 untreated MPN) that was not deposited in NCBI GEO. To ensure complete public reproducibility and 1-to-1 traceability of every sample to a public GSM accession, the unpublished `_c_` batch was removed entirely and all baseline analyses were re-run strictly on public GEO archives (`GSE26049` and `GSE61629`/`GSE57793`, MD5-verified 90/90 and 66/66 against the original archives).
- **Correction of `treated_dt2` exclusion ID (`PV_b_417_X2_21`):** In `src/prepare_bulk_for_cibersort.R`, a typo in the on-treatment exclusion list (`PV_b_417_X2_18`) was corrected to `PV_b_417_X2_21` (`GSM1388622`), ensuring all 33 on-treatment IFN-α2 arrays in `GSE57793` are properly excluded from the baseline cohort (33 untreated MPN retained in `dt2`, bringing total baseline MPN to `n = 94`).
- **Exclusion of ambiguous MPD sample (`GSM639680`):** `GSM639680` ("MPD") from `GSE26049` carries a non-specific clinical label that does not map to ET, PV, or PMF and is excluded from all analyses (see `src/download_geo_cel_files.R`).

---

## Execution Pipeline

### Phase 1 — Single-Cell Reference Generation

Builds the CIBERSORTx signature matrix from two public scRNA-seq datasets.

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/download_gse244589.R` | Download MPN scRNA backbone (He et al. 2024) |
| 2 | `src/qc_gse244589.R` | Per-cell QC (nFeature, MT%, log10GenesPerUMI) |
| 3 | `src/filter_gse244589.R` & `src/postfilter_check.R` | Apply QC filters matching He et al. thresholds & post-filter audit |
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

Downloads the two public GEO microarray cohorts (`GSE26049` and `GSE57793`, which includes the 33 `GSE61629` baseline arrays plus their 33 paired IFN-α2 arrays) and produces the joint RMA matrix.

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/download_geo_cel_files.R` | Download CEL files from GEO (`GSE26049`, `GSE57793`); verify MD5 manifest |
| 2 | `src/prepare_bulk_for_cibersort.R` | Joint RMA normalisation (156 raw arrays); exclude 41 treated samples (`n = 115` baseline); annotate probes → genes |
| 3 | `src/prepare_ifna_matrix.R` | Process paired IFN-alpha2 treatment CEL files (`GSE57793`, 66 arrays / 33 pairs) |

```bash
bash run_pipeline.sh bulk
```

Outputs:
- `results/tables/MPN_bulk_log2_RMA.txt` — for bMIND / GSVA
- `results/tables/MPN_bulk_linear_CIBERSORTx_input.txt` — for CIBERSORTx
- `results/tables/IFNA_paired_bulk_expression_log2.txt` — for IFN-a paired analysis

---

### Phase 3 — CIBERSORTx (⚠️ Manual Web Step)

CIBERSORTx is a licensed web service and cannot be automated locally. Three deconvolution runs are used across the baseline and paired IFN-α2 cohorts.

1. Go to **https://cibersortx.stanford.edu**
2. Select **"2. Impute Cell Fractions" → "Custom"**

**Run 1: Baseline LM22 Proportions (Required for bMIND/TCA Imputation)**
- **Mixture file:** `results/tables/MPN_bulk_linear_CIBERSORTx_input.txt` (`115` baseline arrays)
- **Signature matrix file:** `LM22 (22 immune cell types)` (Built-in option)
- **Batch correction:** Enable B-Mode
- **Quantile normalization:** Disable (data is already RMA-normalised)
- Download results and save as: `results/tables/CIBERSORTx_results/LM22_ref.csv`

**Run 2: Baseline Custom scRNA-seq Reference (Required for Concordance Validation)**
- **Mixture file:** `results/tables/MPN_bulk_linear_CIBERSORTx_input.txt` (`115` baseline arrays)
- **Signature matrix file:** built via Module 1 from `results/tables/CIBERSORTx_scRNA_reference.txt`
- **Batch correction:** Enable B-Mode *(web S-Mode exceeds the 50M data-point web cap on the 3,000-cell reference matrix)*
- **Quantile normalization:** Disable
- Download results and save as: `results/tables/CIBERSORTx_results/custom_scRNAseq_ref.csv`

**Run 3: Paired IFN-α2 (`GSE57793`) LM22 Proportions (Required for Phase 5 Longitudinal Analysis)**
- **Mixture file:** `results/tables/IFNA_paired_bulk_expression_linear.txt` (`66` paired arrays / `33` pairs)
- **Signature matrix file:** `LM22 (22 immune cell types)` (Built-in option)
- **Batch correction:** Enable B-Mode
- **Quantile normalization:** Disable
- Download results and save as: `results/tables/CIBERSORTx_IFNA_paired_bulk_expression_linear.csv`

> **Note on CIBERSORTx runs:**  
> - **Run 1 & Run 3 (LM22):** Generate 22-lineage cell fraction estimates used as input priors for baseline `bMIND`/`TCA` (`src/run_bmind_subset.R`, `src/run_tca.R`) and longitudinal `TCA`/`bMIND` (`src/run_ifna_recovery_analysis.R`, `src/compare_tca_bmind_ifna.R`).  
> - **Run 2 (Custom scRNA):** Validates lineage proportion concordance between standard LM22 and single-cell signatures (`src/compare_cibersortx_results.R`).

Then continue with Phase 4.

---

### Phase 4 — Cell-Type Imputation & Scoring

Runs bMIND, TCA, and bulk GSVA on the RMA matrix using CIBERSORTx cell fractions as priors.

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/derive_exhaustion_signature.R` | Fetch Wherry murine-to-human CD8 exhaustion signatures (`GSE9650`, `GSE41867`) from MSigDB (`msigdbr`) |
| 2 | `src/run_enrichment_scoring.R` | GSVA, ssGSEA, singscore on bulk matrix |
| 3 | `src/run_bmind_subset.R` | bMIND Bayesian CTS expression imputation on target signature genes (`set.seed(42)`) |
| 4 | `src/run_tca.R` & `src/run_tca_dual_compartment.R` | TCA (Tensor Composition Analysis) CTS imputation (`set.seed(42)`) & multi-compartment scoring |

```bash
bash run_pipeline.sh deconv
```

> **bMIND install:** `devtools::install_github('randel/MIND')`

---

### Phase 5 — Statistical Analyses

| Step | Script | Description |
|------|--------|-------------|
| 1 | `src/analyze_bmind_cd8.R` | CD8 exhaustion + metabolic signatures in bMIND imputed compartment |
| 2 | `src/analyze_bmind_cd4_specificity.R` | CD4 specificity control (confirms pan-T-cell coupling) |
| 3 | `src/check_batch_stratified_correlation.R` | Correlation stability across the 2 public GEO batches (`GSE26049`, `GSE61629/GSE57793`) |
| 4 | `src/run_bmind_microenvironment_correlation.R` | Microenvironment bulk ROS & Parainflammation vs CD8+ OxPhos/CYT |
| 5 | `src/benchmark_tca_and_proportions.R` | TCA vs scRNA-seq lineage specificity & proportion concordance |
| 6 | `src/compute_discriminator_gene_correlations.R` | Section 1 discriminator gene correlation metrics |
| 7 | `src/run_ifna_recovery_analysis.R` | IFN-alpha2 paired treatment recovery in `GSE57793` (TCA + 21-gene Yao ISG control) |
| 8 | `src/calculate_ifna_effect_sizes.R` | Paired mean differences and 95% CIs (`GSE57793`) |
| 9 | `src/check_isg_outlier_robustness.R` | ISG result robustness to outlier removal (`YAO_21_ISG_PANEL`) |
| 10 | `src/check_bulk_isg.R` | ISG signal confirmation in raw bulk data |
| 11 | `src/compare_cibersortx_results.R` | LM22 vs custom scRNA-seq reference concordance |
| 12 | `src/high_vs_low_exhaustion_DE.R` | High vs Low CD8+ exhaustion differential expression |
| 13 | `src/compare_tca_bmind_ifna.R` | Cross-algorithm TCA vs bMIND concordance on paired IFN-α2 cohort |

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
| 5 | `src/generate_suppfig_s3_heatmap.R` | Supp Fig S1: Patient × CD8+ pathway heatmap (`SuppFig_S1_Pathway_Heatmap.*`) |
| 6 | `src/generate_suppfig_s2_cd4.R` | Supp Fig S2: CD4+ T-cell subsets control (`SuppFig_S2_CD4_Specificity.*`) |
| 7 | `src/generate_suppfig_s4_parainflammation.R` | Supp Fig S3: Parainflammation & ROS vs CD8+ OxPhos (`SuppFig_S3_Parainflammation_vs_CD8OxPhos.*`) |
| 8 | `src/generate_master_heatmap.R` | Extended heatmap (all compartments) |
| 9 | `src/generate_publication_tables.R` | Table 1 (Cohort Demographics) & Supp Table S1 (IFN-α2 Effect Sizes) |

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
deconvolution equations. Joint RMA normalisation across all arrays on the
shared `GPL570` platform together with CIBERSORTx's internal B-Mode batch
correction handles cross-platform differences against the LM22 reference,
and key correlations are verified independently within each public cohort.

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
(cytotoxins) to other cell types, confounding all other estimates.

---

## Environment Setup

```bash
conda env create -f config/environment.yml
conda activate mpn_decon

# Install additional Bioconductor, CRAN, and GitHub packages used in the pipeline:
Rscript -e 'BiocManager::install(c("hgu133plus2.db", "hgu133plus2cdf", "AnnotationDbi", "SingleR", "celldex"))'
Rscript -e 'install.packages(c("TCA", "gt", "ggrepel"))'
Rscript -e 'devtools::install_github("randel/MIND")'
```

Key R packages (`R 4.4.1`): `Seurat`, `SingleR`, `affy`, `hgu133plus2.db`, `MIND` (`0.3.3`),
`TCA` (`1.2.1`), `GSVA` (`2.0.0`), `singscore`, `limma`, `msigdbr`, `dplyr`, `ggplot2`, `gt`.
