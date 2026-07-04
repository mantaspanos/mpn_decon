#!/usr/bin/env Rscript

# build_signature_matrix.R
# Builds the CIBERSORTx-ready single cell reference matrix by:
#   1. Loading the annotated MPN backbone (GSE244589)
#   2. Scoring CD8+ T cells for exhaustion using AddModuleScore and splitting
#      them into CD8_Exhausted vs CD8_Effector
#   3. Loading the decontaminated neutrophils (GSE188288)
#   4. Merging the two objects using gene UNION (preserves PDCD1, CTLA4 etc.)
#   5. Downsampling each cell type for computational feasibility
#   6. Exporting raw counts as tab-delimited .txt for CIBERSORTx upload
#
# CIBERSORTx scRNA-Seq input format:
#   - Tab-delimited text file
#   - Row 1: cell type labels (one per column)
#   - Column 1: gene symbols (no duplicates)
#   - Values: RAW counts (linear scale, not log-transformed)
#   - No zero-sum cells
#   - "Disable quantile normalization" should be CHECKED for RNA-Seq data
#
# Outputs:
#   results/tables/CIBERSORTx_scRNA_reference.txt   - the upload file
#   results/tables/CIBERSORTx_cell_summary.csv      - cell type counts summary
#   results/figures/GSE244589_exhaustion_scoring.pdf - exhaustion score distribution
#
# Run from project root:
#   Rscript src/build_signature_matrix.R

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

backbone_rds <- file.path(processed_data_dir, "GSE244589_backbone_annotated.rds")
neut_rds     <- file.path(processed_data_dir, "GSE188288_neutrophils_decontaminated.rds")

for (f in c(backbone_rds, neut_rds)) {
  if (!file.exists(f)) stop("Required RDS not found: ", f)
}

# ---------------------------------------------------------------------------
# 2. Load annotated backbone
# ---------------------------------------------------------------------------
cat("=== Step 1: Loading annotated MPN backbone ===\n")
backbone <- readRDS(backbone_rds)
cat("Loaded:", ncol(backbone), "cells x", nrow(backbone), "genes\n")
cat("Cell types:", paste(sort(unique(backbone$cell_type)), collapse = ", "), "\n\n")

# ---------------------------------------------------------------------------
# 3. Score CD8+ T cells for exhaustion
# ---------------------------------------------------------------------------
cat("=== Step 2: Scoring CD8+ T cells for exhaustion ===\n")

# Core exhaustion gene module
# Based on well-established markers of CD8 T cell exhaustion in the literature:
#   PDCD1 (PD-1), HAVCR2 (TIM-3), LAG3, TIGIT - inhibitory receptors
#   TOX, TOX2 - exhaustion-driving transcription factors
#   ENTPD1 (CD39), CTLA4, CD244 - co-inhibitory molecules
#   PRDM1 (BLIMP1) - terminal exhaustion TF
exhaustion_genes <- c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "TOX2",
                      "ENTPD1", "CTLA4", "CD244", "PRDM1")

# Verify which genes exist in the backbone
available_ex <- intersect(exhaustion_genes, rownames(backbone))
missing_ex   <- setdiff(exhaustion_genes, rownames(backbone))
cat("Exhaustion genes available:", length(available_ex), "/", length(exhaustion_genes), "\n")
if (length(missing_ex) > 0) {
  cat("  Missing:", paste(missing_ex, collapse = ", "), "\n")
}
cat("  Using:", paste(available_ex, collapse = ", "), "\n\n")

# Run AddModuleScore on ALL cells (Seurat requires this)
backbone <- AddModuleScore(
  backbone,
  features = list(Exhaustion = available_ex),
  name = "Exhaustion_Score"
)

# Isolate CD8+ T cells for thresholding
cd8_cells <- WhichCells(backbone, expression = cell_type == "CD8+ T cells")
cat("CD8+ T cells identified:", length(cd8_cells), "\n")

# Use the median exhaustion score among CD8+ T cells as the split threshold
cd8_scores  <- backbone$Exhaustion_Score1[cd8_cells]
score_median <- median(cd8_scores)
score_q75    <- quantile(cd8_scores, 0.75)
cat("CD8 exhaustion score — median:", round(score_median, 4),
    "| Q75:", round(score_q75, 4), "\n")

# Split: cells above median = Exhausted; below = Effector
# Using median ensures a balanced split; a stricter Q75 threshold could also be used
threshold <- score_median

backbone$cell_type_refined <- backbone$cell_type
backbone$cell_type_refined[cd8_cells[cd8_scores >= threshold]] <- "CD8_Exhausted"
backbone$cell_type_refined[cd8_cells[cd8_scores <  threshold]] <- "CD8_Effector"

cat("\n--- Refined cell type distribution ---\n")
refined_table <- sort(table(backbone$cell_type_refined), decreasing = TRUE)
print(refined_table)

# ---------------------------------------------------------------------------
# 4. Exhaustion scoring plots
# ---------------------------------------------------------------------------
cat("\n=== Step 3: Generating exhaustion scoring plots ===\n")

pdf(file.path(figures_dir, "GSE244589_exhaustion_scoring.pdf"), width = 14, height = 10)

  # Violin: exhaustion score by refined cell type (focus on CD8 subtypes)
  cd8_obj <- subset(backbone, cells = cd8_cells)
  cd8_obj$CD8_subtype <- backbone$cell_type_refined[cd8_cells]
  p1 <- VlnPlot(cd8_obj, features = "Exhaustion_Score1",
                 group.by = "CD8_subtype", pt.size = 0.1) +
    geom_hline(yintercept = threshold, linetype = "dashed", color = "red") +
    ggtitle(paste0("CD8 Exhaustion Module Score (threshold = ", round(threshold, 3), ")")) +
    theme(legend.position = "none")
  print(p1)

  # UMAP coloured by exhaustion score (full dataset)
  p2 <- FeaturePlot(backbone, features = "Exhaustion_Score1", order = TRUE) +
    ggtitle("Exhaustion Module Score (all cells)")
  print(p2)

  # UMAP coloured by refined cell type
  p3 <- DimPlot(backbone, group.by = "cell_type_refined", label = TRUE,
                repel = TRUE, label.size = 3) +
    ggtitle("Refined cell types (with CD8 Exhausted/Effector split)")
  print(p3)

dev.off()
cat("Exhaustion plots saved to results/figures/GSE244589_exhaustion_scoring.pdf\n\n")

# ---------------------------------------------------------------------------
# 5. Load decontaminated neutrophils
# ---------------------------------------------------------------------------
cat("=== Step 4: Loading decontaminated neutrophils ===\n")
neutrophils <- readRDS(neut_rds)
cat("Loaded:", ncol(neutrophils), "cells x", nrow(neutrophils), "genes\n\n")

# Assign cell type label
neutrophils$cell_type_refined <- "Neutrophil"

# ---------------------------------------------------------------------------
# 6. Merge using gene UNION
#    (preserves PDCD1, CTLA4 and all backbone-specific genes)
# ---------------------------------------------------------------------------
cat("=== Step 5: Merging objects (gene UNION) ===\n")

merged <- merge(
  x = backbone,
  y = neutrophils,
  add.cell.ids = c("BB", "NT"),
  merge.data = FALSE    # keep raw counts; do not merge normalised layers
)

# JoinLayers to unify the count matrix
merged <- JoinLayers(merged)

cat("Merged object:", ncol(merged), "cells x", nrow(merged), "genes\n")
cat("Cell types in merged:\n")
print(sort(table(merged$cell_type_refined), decreasing = TRUE))

# Verify critical genes survived
critical_genes <- c("PDCD1", "CTLA4", "HAVCR2", "LAG3", "TOX", "CD8A",
                     "ELANE", "S100A8", "CD14", "CD3E")
present <- critical_genes %in% rownames(merged)
cat("\n--- Critical gene verification ---\n")
for (i in seq_along(critical_genes)) {
  cat(sprintf("  %-8s : %s\n", critical_genes[i], ifelse(present[i], "PRESENT", "MISSING")))
}
cat("\n")

# ---------------------------------------------------------------------------
# 7. Downsample each cell type
# ---------------------------------------------------------------------------
cat("=== Step 6: Downsampling (max 500 cells per type) ===\n")

max_cells_per_type <- 500
set.seed(42)

cell_types <- unique(merged$cell_type_refined)
sampled_cells <- c()

for (ct in cell_types) {
  ct_cells <- WhichCells(merged, expression = cell_type_refined == ct)
  n_sample <- min(length(ct_cells), max_cells_per_type)
  sampled  <- sample(ct_cells, n_sample)
  sampled_cells <- c(sampled_cells, sampled)
  cat(sprintf("  %-20s : %5d -> %d\n", ct, length(ct_cells), n_sample))
}

merged_ds <- subset(merged, cells = sampled_cells)
cat("\nDownsampled object:", ncol(merged_ds), "cells x", nrow(merged_ds), "genes\n\n")

# ---------------------------------------------------------------------------
# 8. Export for CIBERSORTx
# ---------------------------------------------------------------------------
cat("=== Step 7: Exporting CIBERSORTx reference matrix ===\n")

# Extract RAW counts (linear scale, not log-transformed)
counts <- GetAssayData(merged_ds, assay = "RNA", layer = "counts")

# Remove any genes with zero total counts (CIBERSORTx requirement)
gene_sums <- Matrix::rowSums(counts)
counts <- counts[gene_sums > 0, ]
cat("Genes after removing zero-sum rows:", nrow(counts), "\n")

# Remove any cells with zero total counts (CIBERSORTx requirement)
cell_sums <- Matrix::colSums(counts)
if (any(cell_sums == 0)) {
  cat("[WARN] Removing", sum(cell_sums == 0), "zero-sum cells\n")
  counts <- counts[, cell_sums > 0]
}

# Check for duplicate gene symbols
dup_genes <- rownames(counts)[duplicated(rownames(counts))]
if (length(dup_genes) > 0) {
  cat("[WARN] Resolving", length(dup_genes), "duplicate gene symbols\n")
  # Append _1, _2 etc. to duplicates
  rn <- rownames(counts)
  for (g in unique(dup_genes)) {
    idx <- which(rn == g)
    rn[idx] <- paste0(g, "_", seq_along(idx))
  }
  rownames(counts) <- rn
}

# Build the cell type label row (first row of the output file)
# Order must match the column order of the counts matrix
cell_labels <- merged_ds$cell_type_refined[colnames(counts)]

# Convert sparse matrix to dense for writing
cat("Converting to dense matrix for export...\n")
counts_dense <- as.matrix(counts)

# Build output: row 1 = "GeneSymbol" + cell type labels
#               rows 2+ = gene name + raw counts
output_file <- file.path(tables_dir, "CIBERSORTx_scRNA_reference.txt")

cat("Writing to", output_file, "...\n")

# Write header row
header <- c("GeneSymbol", as.character(cell_labels))
writeLines(paste(header, collapse = "\t"), con = output_file)

# Write data rows
con <- file(output_file, open = "a")
for (i in seq_len(nrow(counts_dense))) {
  line <- paste(c(rownames(counts_dense)[i], counts_dense[i, ]), collapse = "\t")
  writeLines(line, con = con)
}
close(con)

file_size_mb <- round(file.info(output_file)$size / 1e6, 1)
cat("Done! File size:", file_size_mb, "MB\n")

# ---------------------------------------------------------------------------
# 9. Summary table
# ---------------------------------------------------------------------------
cat("\n=== Step 8: Saving cell type summary ===\n")

summary_df <- as.data.frame(table(Cell_Type = cell_labels))
colnames(summary_df)[2] <- "N_cells"
summary_df <- summary_df[order(-summary_df$N_cells), ]

print(summary_df, row.names = FALSE)

write.csv(summary_df,
          file.path(tables_dir, "CIBERSORTx_cell_summary.csv"),
          row.names = FALSE)
cat("\nSaved summary to results/tables/CIBERSORTx_cell_summary.csv\n")

cat("\n=== ALL DONE ===\n")
cat("Upload", output_file, "to CIBERSORTx as 'Single cell reference matrix file'\n")
cat("Select: scRNA-Seq mode | Disable quantile normalization: CHECKED\n")
cat("Custom sig file name: MPN_neutrophil_reference\n")
