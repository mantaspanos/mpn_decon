#!/usr/bin/env Rscript

# filter_gse244589.R
# Applies QC filters to the MPN backbone dataset (GSE244589).
#
# Filters are aligned to He et al. (published source), with documented deviations.
# Filters applied:
#   - nFeature_RNA >= 700 & nFeature_RNA < 5000  [>= 700 matches He et al.; < 5000 is our addition]
#   - percent.mt < 15%                           [He et al. used < 20%; 15% is an intentional stricter choice]
#   - log10GenesPerUMI > 0.80                    [Our addition; not in source paper]
#
# Run from project root:
#   Rscript src/filter_gse244589.R

if (!requireNamespace("Seurat", quietly = TRUE)) {
  stop("Package 'Seurat' is required.")
}
library(Seurat)

# ---------------------------------------------------------------------------
# 1. Paths
# ---------------------------------------------------------------------------
processed_data_dir <- file.path("data", "01_processed")
input_rds  <- file.path(processed_data_dir, "GSE244589_backbone.rds")
output_rds <- file.path(processed_data_dir, "GSE244589_backbone_filtered.rds")

if (!file.exists(input_rds)) {
  stop("Input RDS not found at ", input_rds, "\nRun src/download_gse244589.R first.")
}

# ---------------------------------------------------------------------------
# 2. Load & Compute Metrics
# ---------------------------------------------------------------------------
cat("=== Step 1: Loading object & calculating metrics ===\n")
obj <- readRDS(input_rds)
n_cells_pre <- ncol(obj)

cat("Loaded cells: ", n_cells_pre, "\n")

# Re-compute metrics (QC script didn't modify the saved object)
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")
obj$log10GenesPerUMI  <- log10(obj$nFeature_RNA) / log10(obj$nCount_RNA)

# ---------------------------------------------------------------------------
# 3. Apply Filters
# ---------------------------------------------------------------------------
cat("\n=== Step 2: Applying PBMC/PMN filters (aligned to He et al.) ===\n")
cat("  - nFeature_RNA >= 700 & nFeature_RNA < 5000 (>= 700 matches He et al.; < 5000 is our addition)\n")
cat("  - percent.mt < 15% (intentional deviation: He et al. used < 20%)\n")
cat("  - log10GenesPerUMI > 0.80 (our addition; not in source paper)\n")

obj <- subset(
  obj,
  subset = nFeature_RNA >= 700 & 
           nFeature_RNA < 5000 & 
           percent.mt < 15 & 
           log10GenesPerUMI > 0.80
)

n_cells_post <- ncol(obj)
removed      <- n_cells_pre - n_cells_post
pct_removed  <- round((removed / n_cells_pre) * 100, 1)

cat("\nCells retained: ", n_cells_post, "\n")
cat("Cells removed:  ", removed, "(", pct_removed, "% )\n")

# ---------------------------------------------------------------------------
# 4. Save Filtered Object
# ---------------------------------------------------------------------------
cat("\n=== Step 3: Saving filtered object ===\n")
cat("Saving to", output_rds, "...\n")
saveRDS(obj, file = output_rds)

cat("Done!\n")
