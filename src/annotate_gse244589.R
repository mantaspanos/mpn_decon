#!/usr/bin/env Rscript

# annotate_gse244589.R
# Performs standard Seurat clustering and automated cell-type annotation
# on the filtered MPN backbone (GSE244589).
#
# ANNOTATION STRATEGY:
#   He et al. (source paper) used manual canonical marker assignment:
#     NK: GNLY, NKG7  |  Platelets: PPBP, PF4  |  B cells: CD79A
#     Monocytes: CD14, LYZ  |  CD4 T: IL7R, S100A4, CCR7
#     CD8 T: CD8A  |  HSCs: CD34
#   We use SingleR with the Monaco Immune Cell dataset as the primary
#   automated annotator (more systematic and reproducible than manual gating),
#   then output FeaturePlots of the He et al. canonical markers to visually
#   validate that our SingleR labels agree with what the authors would have seen.
#
# PIPELINE FIDELITY (He et al.):
#   - ScaleData regresses out nCount_RNA and percent.mt
#   - Resolution 0.5 for graph-based clustering
#
# Outputs (all under results/):
#   results/figures/GSE244589_umap_clusters.pdf         - Cluster UMAP
#   results/figures/GSE244589_umap_celltypes.pdf        - SingleR cell type UMAP
#   results/figures/GSE244589_umap_canonical_markers.pdf- He et al. canonical markers
#   results/figures/GSE244589_umap_exhaustion.pdf       - Exhaustion marker FeaturePlots
#   results/figures/GSE244589_singler_scores.pdf        - SingleR score heatmap
#   results/tables/GSE244589_annotation_summary.csv     - Per-cluster annotation summary
#
# Run from project root:
#   Rscript src/annotate_gse244589.R

# ---------------------------------------------------------------------------
# 0. Library checks
# ---------------------------------------------------------------------------
for (pkg in c("Seurat", "Matrix", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf(
      "Package '%s' is required. Please install it or activate the conda environment.", pkg
    ))
}
for (pkg in c("SingleR", "celldex", "BiocParallel")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf(
      "Bioconductor package '%s' is required.\nInstall with: BiocManager::install('%s')", pkg, pkg
    ))
}

library(Seurat)
library(Matrix)
library(ggplot2)
library(SingleR)
library(celldex)
library(BiocParallel)

# Helper function to get assay data in a Seurat v4/v5 compatible way
get_assay_data_robust <- function(obj, assay_name = "RNA", layer_name = "data") {
  available_assays <- names(obj@assays)
  if (!assay_name %in% available_assays) {
    # Try case-insensitive matching
    matching_idx <- which(tolower(available_assays) == tolower(assay_name))
    if (length(matching_idx) > 0) {
      assay_name <- available_assays[matching_idx[1]]
    } else {
      assay_name <- DefaultAssay(obj)
    }
  }
  
  assay_obj <- obj[[assay_name]]
  
  # Check if Assay5 (Seurat v5)
  if (inherits(assay_obj, "Assay5")) {
    val <- tryCatch({
      # Try standard LayerData
      if (exists("LayerData", where = asNamespace("SeuratObject"))) {
        SeuratObject::LayerData(assay_obj, layer = layer_name)
      } else {
        GetAssayData(assay_obj, layer = layer_name)
      }
    }, error = function(e) {
      tryCatch({
        # Fallback to direct layers list
        assay_obj@layers[[layer_name]]
      }, error = function(e2) {
        # Fallback to general GetAssayData
        GetAssayData(obj, assay = assay_name, layer = layer_name)
      })
    })
    return(val)
  }
  
  # Standard Seurat v3/v4 Assay
  val <- tryCatch({
    slot_name <- if (layer_name == "counts") "counts" else "data"
    GetAssayData(assay_obj, slot = slot_name)
  }, error = function(e) {
    tryCatch({
      slot_name <- if (layer_name == "counts") "counts" else "data"
      slot(assay_obj, slot_name)
    }, error = function(e2) {
      slot_name <- if (layer_name == "counts") "counts" else "data"
      GetAssayData(obj, assay = assay_name, slot = slot_name)
    })
  })
  return(val)
}

# ---------------------------------------------------------------------------
# 1. Paths
# ---------------------------------------------------------------------------
processed_data_dir <- file.path("data", "01_processed")
figures_dir        <- file.path("results", "figures")
tables_dir         <- file.path("results", "tables")

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir,  recursive = TRUE, showWarnings = FALSE)

input_rds  <- file.path(processed_data_dir, "GSE244589_backbone_filtered.rds")
output_rds <- file.path(processed_data_dir, "GSE244589_backbone_annotated.rds")

if (!file.exists(input_rds))
  stop("Input RDS not found at ", input_rds,
       "\nRun src/filter_gse244589.R first.")

# ---------------------------------------------------------------------------
# 2. Load object
# ---------------------------------------------------------------------------
cat("=== Step 1: Loading filtered backbone ===\n")
obj <- readRDS(input_rds)
cat("Loaded:", ncol(obj), "cells x", nrow(obj), "genes\n")

# Extract sample IDs from barcode prefix (mirrors qc_gse244589.R logic)
meta            <- obj@meta.data
meta$sample_id  <- sapply(strsplit(rownames(meta), "_"), `[`, 1)
if (length(unique(meta$sample_id)) == 1 &&
    unique(meta$sample_id)[1] == rownames(meta)[1]) {
  meta$sample_id <- meta$orig.ident
}
obj$sample_id <- meta$sample_id

cat("Samples:", paste(unique(obj$sample_id), collapse = ", "), "\n\n")

# ---------------------------------------------------------------------------
# 3. Standard Seurat pipeline (He et al. fidelity)
# ---------------------------------------------------------------------------
cat("=== Step 2: Normalisation & Variable Feature Selection ===\n")
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000)
cat("Top variable features identified.\n\n")

cat("=== Step 3: Scaling (regressing out nCount_RNA & percent.mt per He et al.) ===\n")
obj <- ScaleData(obj, vars.to.regress = c("nCount_RNA", "percent.mt"))
cat("Scaling complete.\n\n")

cat("=== Step 4: PCA ===\n")
obj <- RunPCA(obj, npcs = 50, verbose = FALSE)

# Determine optimal number of PCs using the elbow heuristic
stdev     <- obj@reductions$pca@stdev
pct_var   <- stdev^2 / sum(stdev^2) * 100
cum_var   <- cumsum(pct_var)
n_pcs     <- min(which(cum_var > 85))   # first PC where cumulative variance > 85%
n_pcs     <- max(n_pcs, 15)             # floor at 15
n_pcs     <- min(n_pcs, 40)             # ceiling at 40
cat("Selected", n_pcs, "PCs (", round(cum_var[n_pcs], 1), "% cumulative variance)\n\n")

cat("=== Step 5: Neighbourhood graph & Clustering ===\n")
obj <- FindNeighbors(obj, dims = 1:n_pcs, k.param = 20)
obj <- FindClusters(obj,  resolution = 0.5)   # standard PBMC resolution
cat("Clusters identified:", nlevels(obj$seurat_clusters), "\n\n")

cat("=== Step 6: UMAP ===\n")
obj <- RunUMAP(obj, dims = 1:n_pcs)

# ---------------------------------------------------------------------------
# 4. SingleR automated annotation (Monaco Immune Cell dataset)
# ---------------------------------------------------------------------------
cat("=== Step 7: SingleR annotation (Monaco Immune Cell dataset) ===\n")
cat("Downloading Monaco Immune reference (cached after first run)...\n")
monaco_ref <- celldex::MonacoImmuneData()
cat("Reference loaded:", ncol(monaco_ref), "reference samples,",
    nrow(monaco_ref), "genes\n")

# Extract normalised count matrix for SingleR (log-normalised) in a v4/v5 robust way
counts_mat <- get_assay_data_robust(obj, assay = "RNA", layer_name = "data")

# Run SingleR — use all available cores
bp_param <- BiocParallel::MulticoreParam(workers = max(1L, parallel::detectCores() - 1L))
singler_results <- SingleR(
  test      = counts_mat,
  ref       = monaco_ref,
  labels    = monaco_ref$label.main,   # broad labels (e.g. "CD8+ T cells")
  BPPARAM   = bp_param
)

# Also run with fine-grained labels for CD8 subtype resolution
singler_fine <- SingleR(
  test      = counts_mat,
  ref       = monaco_ref,
  labels    = monaco_ref$label.fine,   # fine labels (e.g. "Exhausted CD8 T cells")
  BPPARAM   = bp_param
)

obj$singler_label_main <- singler_results$labels
obj$singler_label_fine <- singler_fine$labels

cat("\n--- SingleR main label distribution ---\n")
print(sort(table(obj$singler_label_main), decreasing = TRUE))

cat("\n--- SingleR fine label distribution ---\n")
print(sort(table(obj$singler_label_fine), decreasing = TRUE))

# ---------------------------------------------------------------------------
# 5. Cluster-level consensus annotation
#    (majority vote of SingleR labels per cluster for cleaner visualisation)
# ---------------------------------------------------------------------------
cat("\n=== Step 8: Cluster-level consensus annotation ===\n")

cluster_labels <- tapply(
  obj$singler_label_main,
  obj$seurat_clusters,
  function(x) names(sort(table(x), decreasing = TRUE))[1]
)
obj$cell_type <- cluster_labels[as.character(obj$seurat_clusters)]

cat("\n--- Cluster → Cell Type mapping ---\n")
annot_summary <- data.frame(
  Cluster    = names(cluster_labels),
  Cell_type  = as.vector(cluster_labels),
  N_cells    = as.vector(table(obj$seurat_clusters)[names(cluster_labels)])
)
print(annot_summary, row.names = FALSE)

write.csv(annot_summary,
          file.path(tables_dir, "GSE244589_annotation_summary.csv"),
          row.names = FALSE)
cat("\nSaved annotation summary to results/tables/GSE244589_annotation_summary.csv\n")

# ---------------------------------------------------------------------------
# 6. Plots
# ---------------------------------------------------------------------------
cat("\n=== Step 9: Saving plots ===\n")

# — UMAP: Clusters
pdf(file.path(figures_dir, "GSE244589_umap_clusters.pdf"), width = 9, height = 7)
  print(DimPlot(obj, group.by = "seurat_clusters", label = TRUE, repel = TRUE) +
    ggtitle("GSE244589 — Seurat Clusters") + NoLegend())
dev.off()

# — UMAP: Main cell types (SingleR)
pdf(file.path(figures_dir, "GSE244589_umap_celltypes.pdf"), width = 11, height = 7)
  print(DimPlot(obj, group.by = "cell_type", label = TRUE, repel = TRUE) +
    ggtitle("GSE244589 — Cell Types (SingleR, Monaco Immune)"))
  print(DimPlot(obj, group.by = "singler_label_fine", label = TRUE, repel = TRUE,
                label.size = 2.5) +
    ggtitle("GSE244589 — Fine Cell Types (SingleR, Monaco Immune)"))
dev.off()

# — UMAP: He et al. canonical markers (for validation against published annotation)
# Exactly the markers the original authors used for manual cluster assignment.
he_canonical_markers <- c(
  "CD8A",          # CD8+ T cells
  "IL7R", "S100A4", "CCR7",  # CD4+ T cells
  "GNLY", "NKG7",  # NK cells
  "CD14", "LYZ",   # Monocytes
  "CD79A",         # B cells
  "PPBP", "PF4",   # Platelets
  "CD34"           # HSCs
)
he_canonical_markers <- intersect(he_canonical_markers, rownames(obj))

pdf(file.path(figures_dir, "GSE244589_umap_canonical_markers.pdf"), width = 16, height = 12)
  print(FeaturePlot(obj, features = he_canonical_markers, ncol = 4, order = TRUE) +
    patchwork::plot_annotation(
      title = "He et al. canonical markers (for SingleR label validation)"
    ))
dev.off()
cat("Canonical marker plots saved.\n")

# — UMAP: Exhaustion and effector markers (relevant to CD8 analysis)
exhaustion_markers <- c(
  "PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX",  # core exhaustion
  "GZMB", "GZMK", "PRF1",                       # effector
  "TCF7", "CCR7"                                  # memory / stem-like
)
exhaustion_markers <- intersect(exhaustion_markers, rownames(obj))

pdf(file.path(figures_dir, "GSE244589_umap_exhaustion.pdf"), width = 14, height = 10)
  print(FeaturePlot(obj, features = exhaustion_markers, ncol = 4, order = TRUE) +
    patchwork::plot_annotation(
      title = "CD8 exhaustion & effector markers"
    ))
dev.off()
cat("Exhaustion marker plots saved.\n")

# — SingleR score heatmap (requires viridis; skipped gracefully if absent)
tryCatch({
  pdf(file.path(figures_dir, "GSE244589_singler_scores.pdf"), width = 14, height = 8)
    plotScoreHeatmap(singler_results, show.pruned = TRUE)
  dev.off()
  cat("SingleR score heatmap saved.\n")
}, error = function(e) {
  cat("[WARN] plotScoreHeatmap skipped:", conditionMessage(e), "\n")
  cat("  Install viridis to enable: install.packages('viridis')\n")
})

cat("Plots saved to results/figures/\n")

# ---------------------------------------------------------------------------
# 7. Save annotated object
# ---------------------------------------------------------------------------
cat("\n=== Step 10: Saving annotated object ===\n")
cat("Saving to", output_rds, "...\n")
saveRDS(obj, output_rds)
cat("Done!\n")
