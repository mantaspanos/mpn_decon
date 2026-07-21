#!/usr/bin/env Rscript

# src/analyze_bmind_cd8.R
# Analyzes the bMIND imputed expression specifically within CD8+ T cells.
# Calculates Exhaustion, CYT, and Metabolic (OxPhos/Glycolysis/ROS) scores
# and evaluates the core hypotheses without bulk contamination.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
  library(GSVA)
})

cat("=== Loading Data ===\n")
res_file <- "results/tables/bmind_subset/bMIND_subset_expression.rds"
if (!file.exists(res_file)) stop("bMIND subset results not found.")

bmind_res <- readRDS(res_file)
if (is.null(bmind_res$A)) stop("Tensor A not found in bMIND results.")

# Tensor dimensions: Genes x CellTypes x Samples
cd8_ct <- "T.cells.CD8"
if (!cd8_ct %in% dimnames(bmind_res$A)[[2]]) stop("CD8 T cells not found in bMIND tensor.")

# Extract the CD8 expression matrix: Genes x Samples
cd8_mat <- bmind_res$A[, cd8_ct, ]
cat(sprintf("Extracted CD8 matrix: %d genes x %d samples\n", nrow(cd8_mat), ncol(cd8_mat)))

sample_names <- colnames(cd8_mat)
condition <- factor(ifelse(grepl("^Ctrl", sample_names), "Healthy", "ET/MPN"), levels = c("Healthy", "ET/MPN"))

cat("\n=== Loading Signatures ===\n")
parse_gmt <- function(path) {
  lines <- readLines(path, warn=FALSE)
  gs <- lapply(lines, function(l) {
    parts <- strsplit(l, "\t")[[1]]
    genes <- parts[3:length(parts)]
    genes[genes != ""]
  })
  names(gs) <- sapply(lines, function(l) strsplit(l, "\t")[[1]][1])
  gs[sapply(gs, length) > 0]
}

exh_gmt <- "data/03_genesets/MPN_Robust_Exhaustion.gmt"
hallmark_gmt <- "data/03_genesets/h.all.v6.2.symbols.gmt"

genesets <- list()
if (file.exists(exh_gmt)) genesets <- c(genesets, parse_gmt(exh_gmt))
if (file.exists(hallmark_gmt)) {
  hm <- parse_gmt(hallmark_gmt)
  keep_hm <- c("HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "HALLMARK_GLYCOLYSIS")
  genesets <- c(genesets, hm[intersect(names(hm), keep_hm)])
}

# Add CYT score as a custom geneset
genesets[["CYT_Score"]] <- c("GZMA", "PRF1")

# Filter genesets to only those genes present in our bMIND subset
present_genes <- rownames(cd8_mat)
genesets <- lapply(genesets, function(gs) intersect(gs, present_genes))
genesets <- genesets[sapply(genesets, length) > 0]

cat("Signatures ready for scoring:\n")
for (nm in names(genesets)) {
  cat(sprintf("  %s : %d genes\n", nm, length(genesets[[nm]])))
}

cat("\n=== Calculating Scores (GSVA on CD8 Imputed Expression) ===\n")
# We use ssgsea or gsva to get per-sample scores for these pathways
gsva_param <- gsvaParam(
  exprData = cd8_mat,
  geneSets = genesets,
  kcdf = "Gaussian"
)
scores_mat <- gsva(gsva_param, verbose = FALSE)

scores_df <- as.data.frame(t(scores_mat))
scores_df$Sample <- rownames(scores_df)
scores_df$Condition <- condition

# Clean up column names for easier plotting
colnames(scores_df) <- gsub("HALLMARK_", "", colnames(scores_df))

out_dir <- "results/figures/bmind_cd8_analysis"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("\n=== Analyzing ET vs Healthy Differences ===\n")
features_to_plot <- setdiff(colnames(scores_df), c("Sample", "Condition"))

plots_diff <- list()
for (feat in features_to_plot) {
  wt <- wilcox.test(scores_df[[feat]] ~ scores_df$Condition)
  p_val <- wt$p.value
  
  p <- ggplot(scores_df, aes_string(x = "Condition", y = feat, fill = "Condition")) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.6, color = "darkgray") +
    scale_fill_manual(values = c("Healthy" = "#2E86AB", "ET/MPN" = "#E84855")) +
    labs(title = feat, subtitle = sprintf("Wilcox p = %.4f", p_val), x = NULL, y = "CD8-Specific Score") +
    theme_minimal() +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size=10))
  plots_diff[[feat]] <- p
}

combined_diff <- wrap_plots(plots_diff, ncol = 2) + 
  plot_annotation(title = "CD8-Specific Biological Pathways (bMIND Imputed)", 
                  subtitle = "Comparing ET/MPN vs Healthy Control CD8 T-cells")
ggsave(file.path(out_dir, "CD8_ET_vs_Healthy.pdf"), combined_diff, width = 10, height = 8)

cat("\n=== Correlating Exhaustion vs Metabolism in ET/MPN ===\n")
# Filter to just ET/MPN patients to see if metabolic changes drive exhaustion
et_df <- scores_df %>% filter(Condition == "ET/MPN")

meta_feats <- intersect(features_to_plot, c("OXIDATIVE_PHOSPHORYLATION", "REACTIVE_OXYGEN_SPECIES_PATHWAY", "GLYCOLYSIS", "CYT_Score"))
exh_feat <- intersect(features_to_plot, "MPN_Robust_Exhaustion")

if (length(exh_feat) == 1 && length(meta_feats) > 0) {
  plots_cor <- list()
  for (mf in meta_feats) {
    r_val <- cor(et_df[[exh_feat]], et_df[[mf]], method = "spearman")
    
    p <- ggplot(et_df, aes_string(x = mf, y = exh_feat)) +
      geom_point(alpha = 0.6, color = "#E84855") +
      geom_smooth(method = "lm", color = "black", linetype = "dashed") +
      labs(title = sprintf("Exhaustion vs %s", mf),
           subtitle = sprintf("Spearman r = %.3f (ET/MPN only)", r_val),
           x = mf, y = "CD8 Exhaustion Score") +
      theme_minimal()
    plots_cor[[mf]] <- p
  }
  
  combined_cor <- wrap_plots(plots_cor, ncol = 2) +
    plot_annotation(title = "Metabolic Drivers of CD8 Exhaustion in ET",
                    subtitle = "bMIND CD8-Specific Imputed Expression")
  ggsave(file.path(out_dir, "CD8_Exhaustion_Correlations.pdf"), combined_cor, width = 10, height = 8)
}

cat("\n=== ALL DONE ===\n")
cat("Plots saved to:", out_dir, "\n")
