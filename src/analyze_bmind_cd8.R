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
# Extract specific subtypes from sample names
get_subtype <- function(s) {
  if (grepl("^Ctrl", s)) return("Healthy")
  if (grepl("^ET", s)) return("ET")
  if (grepl("^PV", s)) return("PV")
  if (grepl("^PMF", s)) return("PMF")
  return("Other")
}
condition <- factor(sapply(sample_names, get_subtype), levels = c("Healthy", "ET", "PV", "PMF"))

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
tables_dir <- "results/tables/bmind_cd8_analysis"
dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)

write.csv(scores_df, file.path(tables_dir, "cd8_pathway_scores.csv"), row.names = FALSE)
cat("Saved CD8 pathway scores to cd8_pathway_scores.csv\n")

cat("\n=== Analyzing Subtype Differences (Kruskal-Wallis & Post-hoc) ===\n")
features_to_plot <- setdiff(colnames(scores_df), c("Sample", "Condition"))

# Save statistics to tables directory
tables_dir <- "results/tables/bmind_cd8_analysis"
dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)

# Per Methods §2.5.3: subtype comparisons exclude Healthy (batch-confounded).
# Statistical tests (KW + post-hoc) run on MPN-only samples.
# Boxplots retain Healthy for visual reference only.
mpn_only_df <- scores_df %>% filter(Condition %in% c("ET", "PV", "PMF"))
mpn_only_df$Condition <- droplevels(mpn_only_df$Condition)
cat(sprintf("KW/post-hoc will use MPN-only subset: N = %d\n", nrow(mpn_only_df)))

kw_results <- list()
plots_diff <- list()

for (feat in features_to_plot) {
  # 1. Kruskal-Wallis Test (MPN-only)
  kt <- kruskal.test(mpn_only_df[[feat]] ~ mpn_only_df$Condition)
  p_val <- kt$p.value
  
  cat(sprintf("\n--- Feature: %s (KW p = %.5e, MPN-only n=%d) ---\n", feat, p_val, nrow(mpn_only_df)))
  
  # 2. Medians by Subtype (MPN-only)
  medians <- mpn_only_df %>%
    group_by(Condition) %>%
    summarise(Median = median(get(feat)), N = n(), .groups = "drop")
  print(medians)
  
  # Collect for combined KW table
  kw_results[[feat]] <- data.frame(Feature = feat, KW_chi2 = round(kt$statistic, 2),
                                    KW_p = p_val, N_MPN = nrow(mpn_only_df))
  
  # 3. Post-hoc Pairwise Wilcoxon Test (Holm adjusted, MPN-only)
  # exact=FALSE used throughout because tied values prevent exact p-value computation
  # (see supplementary methods note on continuity correction)
  pairwise <- pairwise.wilcox.test(mpn_only_df[[feat]], mpn_only_df$Condition,
                                    p.adjust.method = "holm", exact = FALSE)
  cat("Pairwise Wilcoxon (Holm adjusted p-values, MPN-only):\n")
  print(pairwise$p.value)
  
  # Save pairwise matrix to CSV
  pw_df <- as.data.frame(pairwise$p.value)
  pw_df$Group1 <- rownames(pw_df)
  write.csv(pw_df, file.path(tables_dir, sprintf("pairwise_posthoc_%s.csv", feat)), row.names = FALSE)
  
  # Plot boxplot — shows all groups (incl. Healthy) for visual reference;
  # statistical annotation comes from MPN-only test above.
  p <- ggplot(scores_df, aes(x = Condition, y = .data[[feat]], fill = Condition)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.6, color = "darkgray") +
    scale_fill_manual(values = c("Healthy" = "#2E86AB", "ET" = "#E84855", "PV" = "#F6AE2D", "PMF" = "#5C4D7D")) +
    labs(title = feat,
         subtitle = sprintf("KW p (MPN-only) = %.4f", p_val),
         x = NULL, y = "CD8-Specific Score") +
    theme_minimal() +
    theme(legend.position = "none", plot.title = element_text(face = "bold", size = 10))
  plots_diff[[feat]] <- p
}

# Save combined MPN-only KW table
kw_df <- do.call(rbind, kw_results)
kw_df$FDR <- p.adjust(kw_df$KW_p, method = "BH")
write.csv(kw_df, file.path(tables_dir, "kw_mpn_only.csv"), row.names = FALSE)
cat("\nMPN-only KW results saved to kw_mpn_only.csv\n")
print(kw_df)

combined_diff <- wrap_plots(plots_diff, ncol = 2) + 
  plot_annotation(title = "CD8-Specific Biological Pathways (bMIND Imputed)", 
                  subtitle = "Comparing MPN Subtypes vs Healthy Control CD8 T-cells")
ggsave(file.path(out_dir, "CD8_Subtypes_Comparison.pdf"), combined_diff, width = 10, height = 8)


cat("\n=== Correlating Exhaustion vs Metabolism (Simpson's Paradox Check) ===\n")
# Filter to just MPN patients to see if metabolic changes drive exhaustion
et_df <- scores_df %>% filter(Condition %in% c("ET", "PV", "PMF"))

meta_feats <- intersect(features_to_plot, c("OXIDATIVE_PHOSPHORYLATION", "REACTIVE_OXYGEN_SPECIES_PATHWAY", "GLYCOLYSIS", "CYT_Score"))
exh_feat <- intersect(features_to_plot, "MPN_Robust_Exhaustion")

if (length(exh_feat) == 1 && length(meta_feats) > 0) {
  plots_cor <- list()
  
  for (mf in meta_feats) {
    # Calculate pooled correlation (All MPN)
    pooled_r <- cor(et_df[[exh_feat]], et_df[[mf]], method = "spearman")
    pooled_p <- cor.test(et_df[[exh_feat]], et_df[[mf]], method = "spearman", exact=FALSE)$p.value
    
    cat(sprintf("\nExhaustion vs %s:\n", mf))
    cat(sprintf("  Pooled (All MPN): Spearman r = %.3f, p = %.5e\n", pooled_r, pooled_p))
    
    # Calculate within-subtype correlations
    sub_cors <- et_df %>%
      group_by(Condition) %>%
      summarise(
        Spearman_r = cor(get(exh_feat), get(mf), method = "spearman"),
        p_value = cor.test(get(exh_feat), get(mf), method = "spearman", exact=FALSE)$p.value,
        N = n(),
        .groups = "drop"
      )
    print(sub_cors)
    
    # Save correlation stats to CSV
    write.csv(sub_cors, file.path(tables_dir, sprintf("correlation_within_subtypes_%s.csv", mf)), row.names = FALSE)
    
    # Robust indexing of coefficients for title
    et_r <- if("ET" %in% sub_cors$Condition) sub_cors$Spearman_r[sub_cors$Condition == "ET"] else NA
    pv_r <- if("PV" %in% sub_cors$Condition) sub_cors$Spearman_r[sub_cors$Condition == "PV"] else NA
    pmf_r <- if("PMF" %in% sub_cors$Condition) sub_cors$Spearman_r[sub_cors$Condition == "PMF"] else NA
    
    sub_title_str <- sprintf("Pooled Spearman r = %.3f\nET r = %.2f | PV r = %.2f | PMF r = %.2f", 
                             pooled_r, et_r, pv_r, pmf_r)
    
    # Faceted scatter plot to visually check Simpson's Paradox
    p <- ggplot(et_df, aes_string(x = mf, y = exh_feat, color = "Condition")) +
      geom_point(alpha = 0.6) +
      geom_smooth(method = "lm", color = "black", linetype = "dashed", se = FALSE) +
      facet_wrap(~Condition, scales = "free") +
      scale_color_manual(values = c("ET" = "#E84855", "PV" = "#F6AE2D", "PMF" = "#5C4D7D")) +
      labs(title = sprintf("Exhaustion vs %s", mf),
           subtitle = sub_title_str,
           x = mf, y = "CD8 Exhaustion Score") +
      theme_minimal() +
      theme(legend.position = "none")
    plots_cor[[mf]] <- p
  }
  
  combined_cor <- wrap_plots(plots_cor, ncol = 1) # Vertical stack to let facets render nicely
  ggsave(file.path(out_dir, "CD8_Exhaustion_Correlations_Faceted.pdf"), combined_cor, width = 8, height = 14)
  
  # Save the pooled MPN correlations to a dedicated CSV to lock canonical numbers
  pooled_results <- lapply(meta_feats, function(mf) {
    r   <- cor(et_df[[exh_feat]], et_df[[mf]], method = "spearman")
    ct  <- cor.test(et_df[[exh_feat]], et_df[[mf]], method = "spearman", exact = FALSE)
    data.frame(
      Signature     = mf,
      N_MPN         = nrow(et_df),
      Spearman_r    = round(r, 4),
      p_value       = ct$p.value,
      Dataset       = "bMIND_subset_MPN_only"
    )
  })
  pooled_df <- do.call(rbind, pooled_results)
  write.csv(pooled_df,
            file.path(tables_dir, "pooled_exhaustion_correlations.csv"),
            row.names = FALSE)
  cat("\n=== CANONICAL POOLED CORRELATIONS (MPN-only, bMIND) ===\n")
  pooled_df$FDR <- p.adjust(pooled_df$p_value, method = "BH")
  write.csv(pooled_df,
            file.path(tables_dir, "pooled_exhaustion_correlations.csv"),
            row.names = FALSE)
  print(pooled_df)

  # Multivariable regression check adjusting simultaneously for Subtype and Batch
  et_df$Batch <- ifelse(grepl("_a_", et_df$Sample), "GSE26049_dt1", "GSE61629_GSE57793_dt2")
  mv_ols  <- lm(OXIDATIVE_PHOSPHORYLATION ~ MPN_Robust_Exhaustion + Condition + Batch, data = et_df)
  mv_rank <- lm(rank(OXIDATIVE_PHOSPHORYLATION) ~ rank(MPN_Robust_Exhaustion) + Condition + Batch, data = et_df)
  mv_df <- as.data.frame(summary(mv_ols)$coefficients)
  mv_df$Term <- rownames(mv_df)
  mv_df$Rank_Model_p <- summary(mv_rank)$coefficients[, 4]
  write.csv(mv_df, file.path(tables_dir, "multivariable_exhaustion_oxphos.csv"), row.names = FALSE)
  cat("\n=== MULTIVARIABLE MODEL (OxPhos ~ Exhaustion + Subtype + Batch) ===\n")
  print(mv_df[, c("Term", "Estimate", "Pr(>|t|)", "Rank_Model_p")], row.names = FALSE)
}

cat("\n=== ALL DONE ===\n")
cat("Plots saved to:", out_dir, "\n")
cat("Tables saved to:", tables_dir, "\n")

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/analyze_bmind_cd8_sessionInfo.txt")
print(sessionInfo())
sink()
