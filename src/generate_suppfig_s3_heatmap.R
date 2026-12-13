#!/usr/bin/env Rscript
# src/generate_suppfig_heatmap.R
# Generates Supplementary Figure S3: Comprehensive Pathway Score Heatmap
# All MPN patients x 4 CD8+ pathways, with hierarchical clustering and
# subtype annotation bars.

suppressPackageStartupMessages({
  library(dplyr)
  library(pheatmap)
  library(RColorBrewer)
})

cat("=== Generating Supp Fig S3: Pathway Score Heatmap ===\n\n")

scores_file <- "results/tables/bmind_cd8_analysis/cd8_pathway_scores.csv"
if (!file.exists(scores_file)) {
  stop("Missing cd8_pathway_scores.csv. Run analyze_bmind_cd8.R first.")
}

scores_df <- read.csv(scores_file, stringsAsFactors = FALSE)

# Filter to MPN only
mpn_df <- scores_df %>% filter(Condition %in% c("ET", "PV", "PMF"))

# Build the matrix: samples as columns, pathways as rows
feature_cols <- c("MPN_Robust_Exhaustion", "OXIDATIVE_PHOSPHORYLATION", 
                  "GLYCOLYSIS", "CYT_Score")

mat <- t(as.matrix(mpn_df[, feature_cols]))
colnames(mat) <- mpn_df$Sample

# Friendly row names
rownames(mat) <- c("CD8+ Exhaustion", "OxPhos", "Glycolysis", "CYT Score")

# Column annotation (subtype)
col_ann <- data.frame(Subtype = mpn_df$Condition, row.names = mpn_df$Sample)

# Annotation colors — consistent with all other figures
ann_colors <- list(
  Subtype = c("ET" = "#E84855", "PV" = "#F6AE2D", "PMF" = "#5C4D7D")
)

# Color scale for the heatmap — diverging, centered at zero
heat_colors <- colorRampPalette(c("#2E86AB", "white", "#E84855"))(100)

cat("Generating heatmap with hierarchical clustering...\n")

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "SuppFig_S1_Pathway_Heatmap.pdf")
out_png <- file.path(out_dir, "SuppFig_S1_Pathway_Heatmap.png")

pheatmap(
  mat,
  annotation_col     = col_ann,
  annotation_colors  = ann_colors,
  color              = heat_colors,
  scale              = "row",          # Z-score per pathway
  clustering_method  = "ward.D2",
  cluster_rows       = TRUE,
  cluster_cols       = TRUE,
  show_colnames      = FALSE,          # sample IDs too dense for column labels
  fontsize_row       = 14,
  fontsize           = 12,
  border_color       = NA,
  main               = "CD8+ T-cell Pathway Scores Across MPN Patients (bMIND)",
  filename           = out_pdf,
  width              = 14,
  height             = 6
)

png(out_png, width = 14, height = 6, units = "in", res = 300, bg = "white")
pheatmap(
  mat,
  annotation_col     = col_ann,
  annotation_colors  = ann_colors,
  color              = heat_colors,
  scale              = "row",
  clustering_method  = "ward.D2",
  cluster_rows       = TRUE,
  cluster_cols       = TRUE,
  show_colnames      = FALSE,
  fontsize_row       = 14,
  fontsize           = 12,
  border_color       = NA,
  main               = "CD8+ T-cell Pathway Scores Across MPN Patients (bMIND)"
)
dev.off()

cat(sprintf("Heatmap saved to:\n  - %s\n  - %s\n", out_pdf, out_png))
cat("=== DONE ===\n")
