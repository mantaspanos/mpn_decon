# Deconvolution and Signature Validation Notes

This document log summarizes the findings, validation checks, technical challenges, and final strategy for the deconvolution and CD8 T-cell exhaustion signature analysis.

---

## 1. CIBERSORTx Reference Validation (Custom vs. LM22)

To validate the custom single-cell reference matrix (derived from MPN GSE244589 + decontaminated Neutrophils GSE188288), we ran CIBERSORTx in Group Mode on 183 bulk microarray samples and compared the broad lineage fractions against the established LM22 reference.

### Lineage Correlation Results
We aggregated the fine-grained CIBERSORTx outputs into broad categories and computed Pearson correlation coefficients ($r$):

*   **Neutrophils:** $r = 0.910$ (Excellent agreement)
*   **B cells:** $r = 0.722$ (Strong agreement)
*   **NK cells:** $r = 0.599$ (Moderate agreement)
*   **Monocytes:** $r = 0.575$ (Moderate agreement - LM22 split macrophage subsets)
*   **CD8 T-cells:** $r = 0.167$ (Low agreement - expected, because LM22 lumps all CD8s together, whereas the custom reference isolates a distinct `CD8_Exhausted` signature)

**Conclusion:** The custom reference is biologically valid and maps robustly to major lineages.

---

## 2. Microarray "Zero-Inflation" Diagnosis

We evaluated the feasibility of using CIBERSORTx fraction estimation for rare CD8 exhausted cells on Affymetrix Microarray bulk expression data.

### Diagnostic Statistics
*   **Zero-Inflation:** $94\%$ of all bulk samples returned exactly **$0.00\%$** for `CD8_Exhausted`.
*   **Detection:** Only 11 out of 162 ET/MPN samples (6.8%) had any detectable `CD8_Exhausted` fraction. 0 out of 21 healthy controls had it detected.
*   **Statistical Significance:** Comparing exhaustion ratios of CD8 cells between ET and Healthy resulted in a Wilcoxon $p = 0.2392$ (not statistically significant).

### Tech Mismatch Root Cause
This is a technical limitation of the bulk profiling method, not a biological failure:
1.  **Compressed Dynamic Range:** Microarrays lack the depth and resolution of RNA-Seq, meaning low-abundance transcripts of rare sub-populations ($<5\%$ of total CD8s) fall below the array's physical detection threshold.
2.  **Fraction Floor:** CIBERSORTx mathematical fitting collapses small, noisy signals to zero on array data.

---

## 3. Revised Strategy: Gene Set Variation Analysis (GSVA)

Rather than trying to estimate absolute cell fractions of rare cells, we transitioned to scoring the **transcriptional program** of exhaustion across the bulk samples.
*   **Script:** `src/run_gsva_exhaustion.R`
*   **Input:** Curated exhaustion gene signatures (e.g., `CD8_Tcell_exhaustion_sign.gmt` or custom sets).
*   **Advantages:** Continuous non-zero enrichment score for every sample, higher statistical power, and compatibility with microarray distributions (Gaussian kernel).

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
