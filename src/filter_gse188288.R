#!/usr/bin/env Rscript

# filter_gse188288.R
# Applies QC filters to the highly purified neutrophil dataset (GSE188288).
#
# Relaxed thresholds are used because mature neutrophils are transcriptionally quiet.
# Filters applied:
#   - nFeature_RNA > 100
#   - percent.mt < 10%
#   - log10GenesPerUMI > 0.80
#
# Run from project root:
#   Rscript src/filter_gse188288.R

if (!requireNamespace("Seurat", quietly = TRUE)) {
  stop("Package 'Seurat' is required.")
}
library(Seurat)

# ---------------------------------------------------------------------------
# 1. Paths
# ---------------------------------------------------------------------------
processed_data_dir <- file.path("data", "01_processed")
input_rds  <- file.path(processed_data_dir, "GSE188288_neutrophils.rds")
output_rds <- file.path(processed_data_dir, "GSE188288_neutrophils_filtered.rds")

if (!file.exists(input_rds)) {
  stop("Input RDS not found at ", input_rds, "\nRun src/download_gse188288.R first.")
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
cat("\n=== Step 2: Applying highly-purified neutrophil filters ===\n")
cat("  - nFeature_RNA > 100 & nFeature_RNA < 2500 (removes doublets & contaminants)\n")
cat("  - percent.mt < 10%\n")
cat("  - log10GenesPerUMI > 0.80\n")

obj <- subset(
  obj,
  subset = nFeature_RNA > 100 & 
           nFeature_RNA < 2500 &
           percent.mt < 10 & 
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
