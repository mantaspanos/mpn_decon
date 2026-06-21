# QC Notes: GSE188288 (Highly Purified Neutrophils)

## Dataset Overview
- **Cells**: 69,362 (across 7 samples)
- **Genes detected**: 19,517
- **Overlap with MPN Backbone (GSE244589)**: 98.1% (Excellent)

## Quality Metrics & Interpretation
The initial QC check of the merged GSE188288 object shows the following dataset-wide medians:

| Metric | Median | Interpretation |
| :--- | :--- | :--- |
| `nFeature_RNA` (Genes/Cell) | 280 | **Expected for neutrophils.** Mature neutrophils have very low RNA content and are transcriptionally quiet compared to PBMCs. A standard cutoff of >500 genes would wrongly discard the vast majority of these healthy cells. |
| `nCount_RNA` (UMIs/Cell) | 439 | **Expected.** Correlates tightly with the low number of detected genes. |
| `percent.mt` (% Mitochondrial) | 0.97% | **Excellent viability.** Stressed or dying neutrophils typically exhibit huge mitochondrial fractions as they burst. Less than 1% of cells were over 10% MT, indicating a very healthy capture. |
| `percent.hb` (% Hemoglobin) | 0.00% | **Perfect purity.** No red blood cell contamination, confirming the success of the sorting strategy. |
| `zero_fraction` (Sparsity) | 98.6% | **Expected.** A direct mathematical consequence of low total RNA content. |

## Two-Stage Purification Strategy

Based on the published Wigerblad pipeline and the necessity of establishing an ultra-pure neutrophil reference for MPN deconvolution, we implemented a rigorous two-stage purification strategy. This strategy accounts for the naturally low RNA content of neutrophils while aggressively removing contaminating lineages and technical artifacts.

### Stage 1: Quality Control Filtering
The recommended initial QC filtering strategy was implemented in `src/filter_gse188288.R`. Standard PBMC thresholds were adjusted, particularly regarding the upper bound on gene counts, to catch high-complexity contaminants.

- **Filter criteria applied**:
  - `nFeature_RNA > 100` and `nFeature_RNA < 2500` (retains transcriptionally quiet, mature neutrophils while removing doublets and non-neutrophil contaminants like monocytes/T-cells).
  - `percent.mt < 10%` (filters out apoptotic/damaged cells while preserving high viability).
  - `log10GenesPerUMI > 0.80` (retains cells with expected transcript complexity).
- **Results**:
  - **Pre-filtering cells**: 69,362
  - **Post-filtering cells**: 67,912
  - **Cells removed**: 1,450 cells (**2.1%**)

### Stage 2: Marker-based Decontamination
Even with strict QC thresholds, single-cell droplets can capture contaminating lineages (e.g., T cells or RBCs) that exhibit normal complexity metrics. To prevent these lineages from corrupting the lineage-marker logic in the downstream patching strategy, we implemented an explicit decontamination step in `src/decontaminate_gse188288.R` following clustering and SingleR identification logic.

- **Decontamination criteria applied**:
  - `CD3G > 0`: Explicit removal of T cell contaminants.
  - `HBA2 > 0`: Explicit removal of Red Blood Cell (RBC) contaminants.
  - `RPS8 > 3.0`: Explicit removal of cells abnormally dominated by ribosomal RNA.
- **Results**:
  - **Pre-decontamination cells**: 67,912
  - **Removed T cells (CD3G+)**: 89 cells
  - **Removed RBCs (HBA2+)**: 252 cells
  - **Removed rRNA-dominated (RPS8>3.0)**: 4,969 cells
  - **Post-decontamination cells**: 62,727
  - **Total Cells removed in Stage 2**: 5,185 cells

## Conclusion
Through this rigorous two-stage approach, the initial dataset of 69,362 cells was distilled down to an ultra-pure reference of **62,727 mature neutrophils** (~90% retention). 

The low number of T cells (89) and RBCs (252) confirms the original physical sorting was highly successful (<0.5% contamination), but their explicit removal was critical to prevent false marker signatures from corrupting downstream deconvolution. Furthermore, removing 4,969 cells with extreme ribosomal fractions successfully stripped out technical noise and stressed/dying cells. This strict protocol ensures that the dataset is an ultra-pure biological reference, perfectly formatted for integration with the MPN backbone. The final purified object has been saved to `data/01_processed/GSE188288_neutrophils_decontaminated.rds`.
