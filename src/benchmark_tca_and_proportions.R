#!/usr/bin/env Rscript
# src/benchmark_tca_and_proportions.R
# Performs two orthogonal gold-standard validation checks:
# 1. Direct Cell Proportion Validation: Compares bulk deconvolution fractions (CIBERSORTx)
#    against observed cell-type frequencies in the scRNA-seq ET cohort (GSE244589).
# 2. Direct TCA Imputation Benchmarking: Correlates TCA-imputed CD8 gene expression
#    against real scRNA-seq CD8 expression from GSE244589.

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(ggpubr)
})

OUT_DIR <- "results/figures/gold_standard_validation"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/gold_standard_validation", recursive = TRUE, showWarnings = FALSE)

cat("=================================================================\n")
cat("=== CHECK 1: DIRECT CELL PROPORTION VALIDATION ===\n")
cat("=================================================================\n")

# Load scRNA-seq object
sc_path <- "data/01_processed/GSE244589_backbone_annotated.rds"
if (!file.exists(sc_path)) stop("Missing GSE244589 annotated scRNA-seq dataset.")
sc_obj <- readRDS(sc_path)

# Calculate observed scRNA-seq proportions per donor
sc_freq <- prop.table(table(sc_obj$sample_id, sc_obj$cell_type), margin = 1) * 100
sc_prop_df <- as.data.frame(sc_freq)
colnames(sc_prop_df) <- c("Sample", "CellType", "Percentage")

sc_prop_summary <- sc_prop_df %>%
  group_by(CellType) %>%
  summarise(
    scRNA_Mean_Pct = mean(Percentage),
    scRNA_SD_Pct   = sd(Percentage),
    .groups = "drop"
  )

cat("Observed scRNA-seq Proportions (GSE244589):\n")
print(sc_prop_summary)

# Load Bulk CIBERSORTx fractions
frac_file <- "results/tables/CIBERSORTx_results/LM22_ref.csv"
if (file.exists(frac_file)) {
  frac_raw <- read.csv(frac_file, check.names = FALSE)
  cols_drop <- c("P-value", "Correlation", "RMSE")
  frac_raw <- frac_raw[, !colnames(frac_raw) %in% cols_drop]
  
  # Aggregate LM22 fractions to match scRNA-seq broad lineages
  bulk_prop <- data.frame(
    Sample     = frac_raw$Mixture,
    CD8_Tcells = frac_raw$`T cells CD8` * 100,
    Monocytes  = (frac_raw$Monocytes + frac_raw$`Macrophages M0` + frac_raw$`Macrophages M1` + frac_raw$`Macrophages M2`) * 100,
    B_cells    = (frac_raw$`B cells naive` + frac_raw$`B cells memory`) * 100,
    NK_cells   = (frac_raw$`NK cells resting` + frac_raw$`NK cells activated`) * 100
  )
  
  # EXCLUDE Healthy controls to match the MPN-only analysis
  bulk_prop <- bulk_prop[!grepl("^Ctrl", bulk_prop$Sample), ]
  n_mpn_bulk <- nrow(bulk_prop)
  
  bulk_summary <- bulk_prop %>%
    pivot_longer(-Sample, names_to = "Lineage", values_to = "Percentage") %>%
    group_by(Lineage) %>%
    summarise(
      Bulk_Mean_Pct = mean(Percentage),
      Bulk_SD_Pct   = sd(Percentage),
      N_MPN         = n_mpn_bulk,
      .groups = "drop"
    )
  
  cat("\nBulk Microarray Deconvolution Proportions (CIBERSORTx):\n")
  print(bulk_summary)
  
  write.csv(sc_prop_summary, "results/tables/gold_standard_validation/scRNA_proportions_summary.csv", row.names = FALSE)
  write.csv(bulk_summary, "results/tables/gold_standard_validation/bulk_proportions_summary.csv", row.names = FALSE)
}

cat("\n=================================================================\n")
cat("=== CHECK 2: DIRECT TCA-IMPUTATION BENCHMARKING ===\n")
cat("=================================================================\n")

# Load TCA imputed CD8 matrix
cts_file <- "results/tables/TCA_CTS_expression.rds"
if (!file.exists(cts_file)) stop("Missing TCA_CTS_expression.rds.")
cts <- readRDS(cts_file)

if (!"T.cells.CD8" %in% names(cts)) stop("CD8 T cells not found in TCA object.")
tca_cd8 <- cts[["T.cells.CD8"]]
tca_cd8_mean <- rowMeans(tca_cd8)

# Compute pseudo-bulk expression from real scRNA-seq for CD8 T cells and Monocytes
cat("Aggregating scRNA-seq expression for CD8 T cells and Monocytes...\n")
cd8_sc_sub <- subset(sc_obj, subset = cell_type == "CD8+ T cells")
mono_sc_sub <- subset(sc_obj, subset = cell_type == "Monocytes")

cd8_sc_counts <- AggregateExpression(cd8_sc_sub, assays = "RNA", slot = "counts")$RNA
mono_sc_counts <- AggregateExpression(mono_sc_sub, assays = "RNA", slot = "counts")$RNA

cd8_sc_cpm  <- log1p(rowMeans(cd8_sc_counts) / sum(rowMeans(cd8_sc_counts)) * 1e6)
mono_sc_cpm <- log1p(rowMeans(mono_sc_counts) / sum(rowMeans(mono_sc_counts)) * 1e6)

# Find common genes
common_genes <- intersect(names(tca_cd8_mean), names(cd8_sc_cpm))
cat(sprintf("Overlap between TCA imputed matrix and scRNA-seq: %d genes\n", length(common_genes)))

bench_df <- data.frame(
  Gene = common_genes,
  TCA_Imputed_CD8 = tca_cd8_mean[common_genes],
  scRNA_Real_CD8  = cd8_sc_cpm[common_genes],
  scRNA_Real_Mono = mono_sc_cpm[common_genes]
)

# 1. Whole-transcriptome Benchmark (housekeeping-dominated)
r_cd8_all <- cor(bench_df$TCA_Imputed_CD8, bench_df$scRNA_Real_CD8, method = "spearman")
r_mono_all <- cor(bench_df$TCA_Imputed_CD8, bench_df$scRNA_Real_Mono, method = "spearman")

# 2. Lineage-Discriminator Benchmark (The true specificity check)
# Select genes that strongly differentiate CD8 vs Monocytes in the real scRNA-seq data
# We use a logFC threshold (e.g., difference in logCPM > 2) AND a minimum expression filter
# to avoid unstable logFC values from noisy, lowly-expressed genes.
bench_df$LogFC_CD8_vs_Mono <- bench_df$scRNA_Real_CD8 - bench_df$scRNA_Real_Mono
bench_df$Max_scRNA_Expr <- pmax(bench_df$scRNA_Real_CD8, bench_df$scRNA_Real_Mono)

discriminator_genes <- bench_df %>% 
  filter(Max_scRNA_Expr > 1.0) %>%  # Minimum expression threshold
  filter(abs(LogFC_CD8_vs_Mono) > 2.0) %>% 
  pull(Gene)

cat(sprintf("\nIdentified %d lineage-discriminator genes (abs(logFC) > 2 and max logCPM > 1.0 between real CD8 and Monocyte).\n", length(discriminator_genes)))

disc_df <- bench_df %>% filter(Gene %in% discriminator_genes)

r_cd8_disc <- cor(disc_df$TCA_Imputed_CD8, disc_df$scRNA_Real_CD8, method = "spearman")
r_mono_disc <- cor(disc_df$TCA_Imputed_CD8, disc_df$scRNA_Real_Mono, method = "spearman")

cat(sprintf("\n--- BENCHMARK RESULTS ---\n"))
cat(sprintf("1. Whole Transcriptome (n=%d genes):\n", nrow(bench_df)))
cat(sprintf("   TCA CD8 vs. Real CD8 (Spearman R): %.3f\n", r_cd8_all))
cat(sprintf("   TCA CD8 vs. Real Monocyte (Spearman R): %.3f\n", r_mono_all))
cat(sprintf("\n2. Lineage Discriminators Only (n=%d genes):\n", length(discriminator_genes)))
cat(sprintf("   TCA CD8 vs. Real CD8 (Spearman R): %.3f\n", r_cd8_disc))
cat(sprintf("   TCA CD8 vs. Real Monocyte (Spearman R): %.3f\n", r_mono_disc))

# Highlight key functional and checkpoint genes
key_genes <- c("CD8A", "CD8B", "CD3D", "CD3E", "GZMA", "GZMB", "PRF1", "IFNG", "PDCD1", "LAG3", "HAVCR2", "TCF7", "TOX")
key_df <- bench_df %>% filter(Gene %in% key_genes)

cat("\nKey Gene Benchmark Comparison:\n")
print(key_df)

# --- NEW: NK Contamination Check ---
# The reviewer noted that GZMB and HAVCR2 are higher in Monocytes than CD8s in this dataset.
# We hypothesized this might be due to NK cell contamination in the Monocyte cluster.
# Let's explicitly check canonical NK markers to verify or refute this.
nk_markers <- c("NKG7", "GNLY", "KLRD1", "NCAM1", "FCGR3A")
nk_df <- bench_df %>% filter(Gene %in% nk_markers)
cat("\n--- NK Contamination Check in scRNA-seq ---\n")
cat("If Monocytes have high expression of these, the cluster is likely contaminated with NK cells:\n")
print(nk_df)
# -----------------------------------

write.csv(bench_df, "results/tables/gold_standard_validation/TCA_vs_scRNA_transcriptome_correlation.csv", row.names = FALSE)
write.csv(key_df, "results/tables/gold_standard_validation/TCA_vs_scRNA_key_genes.csv", row.names = FALSE)

# Plotting - Focus on the lineage discriminator genes for the plot to show true specificity
p_bench <- ggplot(disc_df, aes(x = scRNA_Real_CD8, y = TCA_Imputed_CD8)) +
  geom_point(alpha = 0.3, color = "#4575b4", size = 1) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  geom_point(data = key_df %>% filter(Gene %in% discriminator_genes | Gene %in% key_genes), aes(x = scRNA_Real_CD8, y = TCA_Imputed_CD8), color = "#d73027", size = 3) +
  labs(
    title = "TCA Lineage Specificity Benchmark (Discriminator Genes Only)",
    subtitle = sprintf("Restricted to %d genes differentiating CD8/Mono.\nTCA vs CD8 R=%.3f, TCA vs Mono R=%.3f", length(discriminator_genes), r_cd8_disc, r_mono_disc),
    x = "Real scRNA-seq CD8 Expression (log CPM)",
    y = "TCA Imputed Bulk CD8 Expression (Log2)"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(OUT_DIR, "TCA_vs_scRNA_CD8_discriminator_benchmark.pdf"), p_bench, width = 7, height = 6)

cat("\nDone! Gold-standard validation artifacts written to:", OUT_DIR, "\n")

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/benchmark_tca_and_proportions_sessionInfo.txt")
print(sessionInfo())
sink()
