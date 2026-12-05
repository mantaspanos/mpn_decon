#!/usr/bin/env Rscript
# src/generate_fig1_validation.R
# Generates Figure 1 for the manuscript: Validation of the Deconvolution Framework
# Panel A: Proportion Concordance (CIBERSORTx vs scRNA-seq)
# Panel B: TCA Lineage Specificity Benchmark (Discriminator Genes)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(tidyr)
})

cat("=== Generating Figure 1: Deconvolution Validation ===\n\n")

# -----------------------------------------------------------------------------
# Panel A: Proportion Concordance (Dot and Whisker)
# -----------------------------------------------------------------------------
cat("Step 1: Preparing Panel A (Proportions)...\n")

bulk_file <- "results/tables/gold_standard_validation/bulk_proportions_summary.csv"
sc_file <- "results/tables/gold_standard_validation/scRNA_proportions_summary.csv"

if (!file.exists(bulk_file) || !file.exists(sc_file)) {
  stop("Missing proportion summary CSV files.")
}

bulk_df <- read.csv(bulk_file, stringsAsFactors = FALSE)
sc_df <- read.csv(sc_file, stringsAsFactors = FALSE)

# Standardize lineage names
lineage_map_bulk <- c(
  "B_cells" = "B cells",
  "CD8_Tcells" = "CD8+ T cells",
  "Monocytes" = "Monocytes",
  "NK_cells" = "NK cells"
)

bulk_df$Lineage <- lineage_map_bulk[bulk_df$Lineage]

# Subset sc_df to only the mapped lineages
sc_df <- sc_df %>% filter(CellType %in% lineage_map_bulk)

# Determine bulk MPN sample count dynamically
if ("N_MPN" %in% colnames(bulk_df) && !is.na(bulk_df$N_MPN[1])) {
  n_bulk_mpn <- as.integer(bulk_df$N_MPN[1])
} else {
  meta_tmp <- read.table("results/tables/MPN_bulk_sample_metadata.txt",
                         header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  n_bulk_mpn <- sum(meta_tmp$Disease != "Control")
}
bulk_label <- sprintf("CIBERSORTx (Bulk, n=%d)", n_bulk_mpn)
sc_label   <- "scRNA-seq (GSE244589, n=5)"

# Combine into a long format
plot_df_a <- data.frame(
  Lineage = c(bulk_df$Lineage, sc_df$CellType),
  Mean = c(bulk_df$Bulk_Mean_Pct, sc_df$scRNA_Mean_Pct),
  SD = c(bulk_df$Bulk_SD_Pct, sc_df$scRNA_SD_Pct),
  Source = c(rep(bulk_label, nrow(bulk_df)), 
             rep(sc_label, nrow(sc_df)))
)

# Order lineages for plotting
plot_df_a$Lineage <- factor(plot_df_a$Lineage, levels = c("Monocytes", "B cells", "NK cells", "CD8+ T cells"))

# Modern color palette
source_colors <- setNames(c("#2E86AB", "#E84855"), c(bulk_label, sc_label))

panel_a <- ggplot(plot_df_a, aes(x = Lineage, y = Mean, color = Source)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = pmax(0, Mean - SD), ymax = Mean + SD), 
                position = position_dodge(width = 0.5), width = 0.2, linewidth = 0.8) +
  scale_color_manual(values = source_colors) +
  labs(title = "Lineage Proportion Concordance",
       subtitle = "Bulk Estimates vs. Observed Single-Cell Frequencies",
       x = NULL, y = "Mean Proportion (%) ± SD") +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold", size = 16),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold")
  )

# -----------------------------------------------------------------------------
# Panel B & C: TCA Lineage Specificity Benchmark
# -----------------------------------------------------------------------------
cat("Step 2: Preparing Panel B & C (TCA Specificity)...\n")

bench_file <- "results/tables/gold_standard_validation/TCA_vs_scRNA_transcriptome_correlation.csv"
if (!file.exists(bench_file)) {
  stop("Missing TCA benchmark CSV file.")
}

bench_df <- read.csv(bench_file, stringsAsFactors = FALSE)

# Filter for lineage-discriminator genes as defined in Methods
# absolute log-fold-change > 2 between CD8 and Monocyte, and max expression > 1
disc_df <- bench_df %>% 
  mutate(LogFC_CD8_vs_Mono = scRNA_Real_CD8 - scRNA_Real_Mono,
         Max_scRNA_Expr = pmax(scRNA_Real_CD8, scRNA_Real_Mono)) %>%
  filter(Max_scRNA_Expr > 1.0, abs(LogFC_CD8_vs_Mono) > 2.0)

cat(sprintf("Retained %d lineage discriminator genes for plotting.\n", nrow(disc_df)))

# Compute correlations for subtitle
r_cd8 <- cor.test(disc_df$TCA_Imputed_CD8, disc_df$scRNA_Real_CD8, method = "spearman", exact=FALSE)
r_mono <- cor.test(disc_df$TCA_Imputed_CD8, disc_df$scRNA_Real_Mono, method = "spearman", exact=FALSE)

# Plot TCA CD8 vs Real CD8
panel_b <- ggscatter(disc_df, x = "scRNA_Real_CD8", y = "TCA_Imputed_CD8",
                     color = "#2E86AB", alpha = 0.6, size = 1.5,
                     add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray")) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 5) +
  labs(title = "TCA CD8 vs. scRNA CD8",
       subtitle = "Lineage-discriminator genes only",
       x = "Real CD8 Expression (scRNA pseudo-bulk)",
       y = "TCA-Imputed CD8 Expression") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16))

# Plot TCA CD8 vs Real Monocyte (Negative Control)
panel_c <- ggscatter(disc_df, x = "scRNA_Real_Mono", y = "TCA_Imputed_CD8",
                     color = "#E84855", alpha = 0.6, size = 1.5,
                     add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray")) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 5) +
  labs(title = "TCA CD8 vs. scRNA Monocyte",
       subtitle = "Negative Control",
       x = "Real Monocyte Expression (scRNA pseudo-bulk)",
       y = "TCA-Imputed CD8 Expression") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16))


# -----------------------------------------------------------------------------
# Assembly & Saving
# -----------------------------------------------------------------------------
cat("Step 3: Assembling Figure 1...\n")

# Combine panels using patchwork
# Layout: A on top (full width), B and C side-by-side below
final_plot <- (panel_a) / (panel_b | panel_c) +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 18, face = "bold"))

dir.create("results/figures/manuscript", recursive = TRUE, showWarnings = FALSE)
out_pdf <- "results/figures/manuscript/Fig1_Deconvolution_Validation.pdf"
out_png <- "results/figures/manuscript/Fig1_Deconvolution_Validation.png"

ggsave(out_pdf, final_plot, width = 12, height = 10, dpi = 300)
ggsave(out_png, final_plot, width = 12, height = 10, dpi = 300, bg = "white")

cat(sprintf("Figure 1 saved to:\n  - %s\n  - %s\n", out_pdf, out_png))
cat("=== DONE ===\n")
