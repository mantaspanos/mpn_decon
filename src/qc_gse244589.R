#!/usr/bin/env Rscript

# qc_gse244589.R
# Computes and logs standard QC metrics for the merged GSE244589 backbone
# Seurat object produced by src/download_gse244589.R.
#
# Outputs (all under results/):
#   results/figures/GSE244589_qc_violins.pdf   – per-metric violin plots
#   results/figures/GSE244589_qc_scatter.pdf   – nCount vs nFeature / %MT scatter
#   results/tables/GSE244589_qc_per_cell.csv   – full per-cell QC table
#   results/tables/GSE244589_qc_summary.csv    – per-sample median summary
#
# Run from project root:
#   Rscript src/qc_gse244589.R

# ---------------------------------------------------------------------------
# 0. Library checks
# ---------------------------------------------------------------------------
for (pkg in c("Seurat", "Matrix", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf(
      "Package '%s' is required. Please install it or activate the conda environment.", pkg
    ))
}

library(Seurat)
library(Matrix)
library(ggplot2)

# ---------------------------------------------------------------------------
# 1. Paths
# ---------------------------------------------------------------------------
processed_data_dir <- file.path("data", "01_processed")
figures_dir        <- file.path("results", "figures")
tables_dir         <- file.path("results", "tables")

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir,  recursive = TRUE, showWarnings = FALSE)

input_rds <- file.path(processed_data_dir, "GSE244589_backbone.rds")

if (!file.exists(input_rds))
  stop("Input RDS not found at ", input_rds,
       "\nRun src/download_gse244589.R first.")

# ---------------------------------------------------------------------------
# 2. Load object
# ---------------------------------------------------------------------------
cat("=== Step 1: Loading MPN backbone object ===\n")
obj <- readRDS(input_rds)
cat("Loaded:", ncol(obj), "cells x", nrow(obj), "genes\n")

# Use orig.ident if it exists and varies, otherwise checking the cell prefixes
# Since download_gse244589.R used add.cell.ids = names(samples), cell names have sample prefixes.
cat("Samples (orig.ident):", paste(unique(obj$orig.ident), collapse = ", "), "\n\n")

# ---------------------------------------------------------------------------
# 3. Compute QC metrics
# ---------------------------------------------------------------------------
cat("=== Step 2: Computing QC metrics ===\n")

# Standard markers
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[ABDEGQMZ]")

# Sparsity (zero fraction per cell)
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
obj$zero_fraction      <- Matrix::colSums(counts == 0) / nrow(counts)
obj$detected_fraction  <- 1 - obj$zero_fraction

# Library complexity: how many genes per UMI (log-scale ratio)
# Values near 1.0 indicate high complexity; < 0.80 can flag low-quality cells
obj$log10GenesPerUMI <- log10(obj$nFeature_RNA) / log10(obj$nCount_RNA)

cat("Metrics computed: percent.mt, percent.ribo, percent.hb,",
    "zero_fraction, detected_fraction, log10GenesPerUMI\n\n")

# ---------------------------------------------------------------------------
# 4. Per-sample median summary (printed + saved as CSV)
# ---------------------------------------------------------------------------
cat("=== Step 3: Per-sample QC summary ===\n")

meta <- obj@meta.data

# We can group by orig.ident (which should be "Healthy" or "ET_Aspirin")
# Or we can extract the sample name from the cell barcode prefix.
# download_gse244589.R used: add.cell.ids = names(seurat_list) (e.g. HI105, PT139)
# Let's create a "sample_id" column from the barcode prefix
meta$sample_id <- sapply(strsplit(rownames(meta), "_"), `[`, 1)
# fallback to orig.ident if splitting didn't work as expected
if(length(unique(meta$sample_id)) == 1 && unique(meta$sample_id)[1] == rownames(meta)[1]) {
    meta$sample_id <- meta$orig.ident
}

obj$sample_id <- meta$sample_id
sample_col <- "sample_id"

qc_cols <- c("nFeature_RNA", "nCount_RNA",
             "percent.mt", "percent.ribo", "percent.hb",
             "zero_fraction", "log10GenesPerUMI")

per_sample <- aggregate(
  meta[, qc_cols],
  by   = list(sample = meta[[sample_col]]),
  FUN  = median
)

# Also add cell count per sample
cell_counts <- as.data.frame(table(sample = meta[[sample_col]]))
per_sample  <- merge(cell_counts, per_sample, by = "sample")
colnames(per_sample)[2] <- "n_cells"

# Round for readability
per_sample[, qc_cols] <- round(per_sample[, qc_cols], 3)

cat("\n--- Per-sample medians ---\n")
print(per_sample, row.names = FALSE)

sample_csv <- file.path(tables_dir, "GSE244589_qc_summary.csv")
write.csv(per_sample, sample_csv, row.names = FALSE)
cat("\nSaved per-sample summary to", sample_csv, "\n")

# ---------------------------------------------------------------------------
# 5. Overall dataset summary (printed to stdout for quick logging)
# ---------------------------------------------------------------------------
cat("\n=== Step 4: Dataset-level QC summary ===\n")

overall <- data.frame(
  metric = c(
    "n_cells", "n_genes",
    "median_nFeature_RNA", "median_nCount_RNA",
    "median_percent_mt",   "median_percent_ribo", "median_percent_hb",
    "median_zero_fraction","median_log10GenesPerUMI",
    "cells_pct_mt_gt_10",  "cells_pct_mt_gt_20",
    "cells_nFeature_lt_200","cells_nFeature_gt_5000"
  ),
  value = c(
    ncol(obj), nrow(obj),
    round(median(obj$nFeature_RNA),      1),
    round(median(obj$nCount_RNA),        1),
    round(median(obj$percent.mt),        2),
    round(median(obj$percent.ribo),      2),
    round(median(obj$percent.hb),        2),
    round(median(obj$zero_fraction),     3),
    round(median(obj$log10GenesPerUMI),  3),
    round(mean(obj$percent.mt   > 10) * 100, 1),
    round(mean(obj$percent.mt   > 20) * 100, 1),
    sum(obj$nFeature_RNA < 200),
    sum(obj$nFeature_RNA > 5000)
  )
)

print(overall, row.names = FALSE)

overall_csv <- file.path(tables_dir, "GSE244589_qc_overall.csv")
write.csv(overall, overall_csv, row.names = FALSE)
cat("\nSaved overall summary to", overall_csv, "\n")

# ---------------------------------------------------------------------------
# 6. QC violin plots  (one PDF page per metric)
# ---------------------------------------------------------------------------
cat("\n=== Step 5: Saving QC violin plots ===\n")

violin_pdf <- file.path(figures_dir, "GSE244589_qc_violins.pdf")

pdf(violin_pdf, width = 14, height = 6)

  vln_features <- c(
    "nFeature_RNA", "nCount_RNA",
    "percent.mt",   "percent.ribo", "percent.hb",
    "zero_fraction","log10GenesPerUMI"
  )

  # Page 1: all metrics, split by sample
  print(VlnPlot(
    obj,
    features  = vln_features,
    group.by  = sample_col,
    ncol      = 4,
    pt.size   = 0
  ))

  # Page 2: per-metric, larger view
  for (feat in vln_features) {
    p <- VlnPlot(obj, features = feat, group.by = sample_col, pt.size = 0) +
      theme(legend.position = "none") +
      ggtitle(paste("GSE244589 –", feat))
    print(p)
  }

dev.off()
cat("Violin plots saved to", violin_pdf, "\n")

# ---------------------------------------------------------------------------
# 7. Scatter plots  (nCount vs nFeature / %MT)
# ---------------------------------------------------------------------------
scatter_pdf <- file.path(figures_dir, "GSE244589_qc_scatter.pdf")

pdf(scatter_pdf, width = 12, height = 5)

  p1 <- FeatureScatter(obj, feature1 = "nCount_RNA",   feature2 = "nFeature_RNA", group.by=sample_col) +
    ggtitle("UMIs vs Genes per cell")
  p2 <- FeatureScatter(obj, feature1 = "nCount_RNA",   feature2 = "percent.mt", group.by=sample_col) +
    ggtitle("UMIs vs % Mitochondrial")
  p3 <- FeatureScatter(obj, feature1 = "nFeature_RNA", feature2 = "zero_fraction", group.by=sample_col) +
    ggtitle("Genes detected vs Zero fraction")

  print(p1 + p2 + p3)   # patchwork layout (loaded by Seurat)

dev.off()
cat("Scatter plots saved to", scatter_pdf, "\n")

# ---------------------------------------------------------------------------
# 8. Per-cell metadata export  (for external tools / custom filtering)
# ---------------------------------------------------------------------------
cell_csv <- file.path(tables_dir, "GSE244589_qc_per_cell.csv")
write.csv(
  obj@meta.data[, c(sample_col, qc_cols)],
  cell_csv,
  row.names = TRUE
)
cat("Per-cell QC table saved to", cell_csv, "\n")

# ---------------------------------------------------------------------------
# 9. Quick filtering guidance printed to stdout
# ---------------------------------------------------------------------------
cat("\n=== Step 6: Suggested filtering thresholds ===\n")
cat("
NOTE: GSE244589 consists of samples containing PBMCs/PMNs. 
These cells typically have higher RNA content than purified neutrophils.
Review the PDF violins to see if standard thresholds apply:

  nFeature_RNA  : keep cells with > 200 (or > 500) and < 5000 genes
  nCount_RNA    : keep cells with > 1000 UMIs
  percent.mt    : typically < 10% or < 15% for viable PBMCs/PMNs
  percent.hb    : < 5% is standard to remove RBC contamination
  log10GenesPerUMI : > 0.80

Recommended next step: visually inspect the PDFs, then write a
  src/filter_gse244589.R  script with your chosen thresholds.
")

cat("\nDone!\n")
