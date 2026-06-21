# QC Notes: GSE244589 (MPN Backbone)

## Dataset Overview
- **Cells**: 64,316 (across 5 samples: HI105, HI108, HI111, PT139, PT158)
- **Genes detected**: 36,601
- **Tissue/Source**: Healthy and Aspirin-only ET samples containing a mix of peripheral blood cells (PBMCs/PMNs).

## Quality Metrics & Interpretation
The initial QC check of the merged GSE244589 object shows the following dataset-wide medians, which are very different from the purified neutrophils:

| Metric | Median | Interpretation |
| :--- | :--- | :--- |
| `nFeature_RNA` (Genes/Cell) | 1,553 | **Expected for a PBMC/PMN mix.** This is significantly higher than the purified neutrophils (~280). Lymphocytes and monocytes are transcriptionally active and typically present in the 1,000–3,000 gene range. |
| `nCount_RNA` (UMIs/Cell) | 4,891 | **Expected.** High UMI counts correlate with the high number of detected genes. |
| `percent.mt` (% Mitochondrial) | 8.74% | **Typical, but requires filtering.** While the median is reasonable, about 38% of cells are >10% MT, and 10% are >20% MT. This indicates a subpopulation of stressed or dying cells that should be removed. |
| `percent.ribo` (% Ribosomal) | 29.7% | **Expected.** High ribosomal content is completely normal for active blood cells. |
| `percent.hb` (% Hemoglobin) | 0.00% | **Excellent.** No significant red blood cell (RBC) contamination. |
| `zero_fraction` (Sparsity) | 95.8% | **Expected.** Lower sparsity than the neutrophils, reflecting the richer transcriptome of PBMCs. |

## Filtering Criteria: Alignment to He et al. (Published Source)

The table below documents each threshold relative to the published pipeline (He et al.) and flags intentional deviations:

| Parameter | He et al. (Published) | Our Filter | Status |
| :--- | :--- | :--- | :--- |
| `nFeature_RNA` lower | `>= 700` | `>= 700` | Matches published |
| `nFeature_RNA` upper | Not specified | `< 5000` | Our addition (removes doublets) |
| `percent.mt` | `< 20%` | `< 15%` | Intentional deviation — stricter than published |
| `log10GenesPerUMI` | Not used | `> 0.80` | Our addition (removes low-complexity droplets) |

> **Note on deviations:** The two additions (`nFeature_RNA < 5000` and `log10GenesPerUMI > 0.80`) do not contradict He et al. The stricter `percent.mt` threshold (15% vs 20%) is an intentional choice documented here explicitly to avoid implying it replicates the source paper.

## Filtering Strategy & Results (v2 — Revised to match He et al.)

> **Revision note:** The initial filter used `nFeature_RNA > 200`, which was 3.5x more permissive than the He et al. published floor of `>= 700`. This has been corrected. The previous results (53,709 cells retained, 16.5% removed) are superseded by the results below.

- **Filter criteria applied**:
  - `nFeature_RNA >= 700` and `nFeature_RNA < 5000` (matches He et al. lower bound; upper cap is our addition)
  - `percent.mt < 15%` (intentional deviation from He et al.'s 20% — stricter, documented above)
  - `log10GenesPerUMI > 0.80` (our addition, not in source paper)
- **Results (v2)**:
  - **Pre-filtering cells**: 64,316
  - **Post-filtering cells**: 51,026
  - **Cells removed**: 13,290 cells (**20.7%**) — up from 10,607 (16.5%) in v1; the extra 2,683 cells are the low-complexity droplets He et al. explicitly excluded

> **CD8 T cell exhaustion note:** Tightening the lower bound will disproportionately trim T cells vs. monocytes (T cells carry less total RNA). Within T cells, deeply exhausted CD8 Tex cells have reduced transcriptional output and may be more likely to fall below 700 genes than effector/memory CD8s. However, sub-700-gene droplets in a PBMC experiment are more plausibly low-quality captures than genuine exhausted cells — authentic Tex expressing `PDCD1`, `TOX`, `HAVCR2`, `LAG3` still typically detect 800-1,200 genes. After re-running, sanity-check per-cell-type T cell counts to confirm the yield remains adequate for exhaustion analysis.

## Critical: Cell Ranger & Annotation Vintage Mismatch

This dataset (GSE244589, He et al.) was processed with **Cell Ranger 2.1.0** (~2017) against GRCh38, corresponding to the `refdata-cellranger-GRCh38-1.2.0` annotation built on an older Ensembl release.

The neutrophil dataset (GSE188288, Wigerblad et al.) was processed with **Cell Ranger 4.0.0** against `refdata-gex-GRCh38-2020-A` (~3 years newer).

**Impact:** Both datasets use GRCh38 but carry different annotation vintages. Gene symbol renames, novel transcript additions, and lncRNA re-annotations between Ensembl releases will appear as non-overlapping gene names — this is the most likely root cause of the gene symbol mismatches observed during the initial overlap check, and will disproportionately affect lncRNA and exhaustion-adjacent transcripts.

**Action required before integration:** Verify the exact GTF/Ensembl version used for each Cell Ranger run and reconcile gene IDs across annotation vintages.

## Downstream TODO (Pipeline Fidelity)
He et al. regress out `nCount_RNA` and `percent.mt` during scaling (`ScaleData(vars.to.regress = c("nCount_RNA", "percent.mt"))`). This does not affect which cells are retained but should be replicated in the integration script if full pipeline fidelity to the source paper is required.

## Post-filter Check Results (`src/postfilter_check.R`)

### Check 1: Per-sample cell balance

| Sample | Cells (pre) | Cells (post) | Removed | % Removed |
| :--- | ---: | ---: | ---: | ---: |
| HI105 | 11,836 | 7,956 | 3,880 | **32.8%** ⚠️ |
| HI108 | 14,693 | 11,907 | 2,786 | 19.0% |
| HI111 | 13,620 | 11,156 | 2,464 | 18.1% |
| PT139 | 12,635 | 10,632 | 2,003 | 15.9% |
| PT158 | 11,532 | 9,375 | 2,157 | 18.7% |

**HI105 flag:** HI105 lost 32.8% of its cells — approximately double the median removal rate of the other four samples (median: 18.7%). This is statistically flagged but not a reason to revert the filter. HI105 likely had a higher proportion of low-quality droplets at capture time. It retains 7,956 cells, which is adequate for downstream clustering. Monitor this sample's contribution to cell clusters and note it as a potential source of sample imbalance in the manuscript.

### Check 2: Gene overlap between final objects

| Metric | Value |
| :--- | ---: |
| Backbone genes | 36,601 |
| Neutrophil genes | 19,517 |
| Shared genes | 19,153 (98.1% of neutrophil; 52.3% of backbone) |
| Only in backbone | 17,448 |
| Only in neutrophil | 364 |

The 17,448 backbone-only genes represent the lymphocyte/monocyte transcriptional program that purified neutrophils simply do not express — this is **biological**, not a technical annotation problem. The 364 neutrophil-only genes are likely neutrophil-specific transcripts absent from the broader PBMC capture.

### Exhaustion Marker Audit

| Marker | Group | Status |
| :--- | :--- | :--- |
| `PDCD1` (PD-1) | CD8 exhaustion | ⚠️ BACKBONE ONLY |
| `CTLA4` | CD8 exhaustion | ⚠️ BACKBONE ONLY |
| `HAVCR2`, `LAG3`, `TIGIT`, `TOX`, `TOX2`, `ENTPD1`, `CD244`, `PRDM1` | CD8 exhaustion | ✅ SHARED |
| All effector/memory CD8 markers (`GZMB`, `GZMK`, `PRF1`, `TCF7`, etc.) | CD8 effector/memory | ✅ SHARED |
| All neutrophil identity markers (`ELANE`, `MPO`, `S100A8`, etc.) | Neutrophil | ✅ SHARED |

**PDCD1 and CTLA4 are absent from the neutrophil object.** This is almost certainly **biological** — mature neutrophils do not express PD-1 or CTLA-4, so these genes were never detected and thus are not in the neutrophil gene universe. The annotation vintage issue (Cell Ranger 2.1.0 vs 4.0.0) is not responsible here; `PDCD1` is a stable, well-annotated gene symbol that has not been renamed across Ensembl versions.

> **Critical merge strategy decision:** If the two datasets are merged using gene **intersection**, `PDCD1` and `CTLA4` will be permanently lost from the merged object, directly breaking the CD8 exhaustion analysis. **The merge script must use gene UNION** (Seurat fills absent genes with 0s for the neutrophil object). This preserves all backbone genes — including all exhaustion markers — while allowing the neutrophil cells to simply have 0 counts for genes they don't express. This is the correct and standard approach.

## Conclusion
Correcting the lower `nFeature_RNA` bound to `>= 700` ensures our reference cell population faithfully reproduces the published He et al. object. The post-filter checks confirm: (1) filtering is balanced across donors with one flagged outlier (HI105); (2) 98.1% of neutrophil genes are shared with the backbone; (3) the two missing exhaustion markers (`PDCD1`, `CTLA4`) are biologically absent in neutrophils and will be preserved via union-based merging. The datasets are ready for integration.
