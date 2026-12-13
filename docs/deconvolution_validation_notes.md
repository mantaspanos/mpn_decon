# Deconvolution and Signature Validation Notes

This document log summarizes the findings, validation checks, technical challenges, and final strategy for the deconvolution and CD8 T-cell exhaustion signature analysis.

---

## 1. CIBERSORTx Reference Validation (Custom vs. LM22)

To validate the custom single-cell reference matrix (derived from MPN GSE244589 + decontaminated Neutrophils GSE188288), we ran CIBERSORTx on the 115 public-GEO baseline microarray samples (94 MPN + 21 healthy controls) and compared the broad lineage fractions against the established LM22 reference (`src/compare_cibersortx_results.R`).

### Lineage Correlation Results
We aggregated the fine-grained CIBERSORTx outputs into broad categories and computed Pearson correlation coefficients ($r$):

*   **Neutrophils:** $r = 0.922$ (Excellent agreement)
*   **NK cells:** $r = 0.688$ (Strong agreement)
*   **B cells:** $r = 0.617$ (Moderate-to-strong agreement)
*   **Monocytes:** $r = 0.579$ (Moderate agreement - LM22 splits macrophage subsets)
*   **CD8 T-cells:** $r = 0.096$ (Low agreement - expected, because LM22 lumps all CD8s together, whereas the custom reference isolates a distinct `CD8_Exhausted` signature)

**Conclusion:** The custom reference is biologically valid and maps robustly to major lineages.

---

## 2. Microarray "Zero-Inflation" Diagnosis

We evaluated the feasibility of using CIBERSORTx fraction estimation for rare CD8 exhausted cells on Affymetrix Microarray bulk expression data.

### Diagnostic Statistics
*   **Zero-Inflation:** $92.2\%$ of all 115 bulk samples returned **$0.00\%$** for `CD8_Exhausted`.
*   **Detection:** Only 9 out of 94 MPN samples (9.6%) had any detectable `CD8_Exhausted` fraction. 0 out of 21 healthy controls had it detected.
*   **Statistical Significance:** Comparing exhaustion fractions between MPN and Healthy resulted in a Wilcoxon $p = 0.1440$ (not statistically significant).

### Tech Mismatch Root Cause
This is a technical limitation of the bulk profiling method, not a biological failure:
1.  **Compressed Dynamic Range:** Microarrays lack the depth and resolution of RNA-Seq, meaning low-abundance transcripts of rare sub-populations ($<5\%$ of total CD8s) fall below the array's physical detection threshold.
2.  **Fraction Floor:** CIBERSORTx mathematical fitting collapses small, noisy signals to zero on array data.

---

## 3. Revised Strategy: Gene Set Variation Analysis (GSVA)

Rather than trying to estimate absolute cell fractions of rare cells, we transitioned to imputing the parent **CD8+ T-cell compartment** via `bMIND` / `TCA` and scoring the **transcriptional program** of exhaustion and metabolism inside that deconvoluted compartment using GSVA.
*   **Scripts:** `src/run_bmind_subset.R`, `src/analyze_bmind_cd8.R`
*   **Input:** Curated exhaustion and metabolic gene signatures (`MPN_Robust_Exhaustion.gmt`, MSigDB Hallmarks).
*   **Advantages:** Continuous non-zero enrichment score for every sample, higher statistical power, and compatibility with log2 microarray distributions (`GSVA v2.0.0`, Gaussian kernel).

---

## 4. Single-Cell Environment Conflict (Seurat v4 vs. v5)

During efforts to extract a custom disease-specific exhaustion signature from `GSE244589_backbone_annotated.rds`, we encountered a major library conflict:
*   **The Issue:** The Seurat object is saved using **Seurat v5 (`Assay5` class)**, but the environment's `Rscript` execution defaults to **Seurat v4**.
*   **Symptom:** Operations fail with `Error: 'RNA' is not an assay` or `no applicable method for 'VariableFeatures' applied to an object of class 'Assay5'`.
*   **Resolution:** Prior to running the custom extraction (`src/derive_exhaustion_signature.R`), ensure Seurat is upgraded to `v5.0.0` or higher in the running conda environment:
    ```bash
    mamba activate mpn_decon
    mamba install -c conda-forge r-seurat>=5.0.0
    ```
