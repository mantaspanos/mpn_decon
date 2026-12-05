#!/usr/bin/env Rscript
# src/plot_cibersortx_proportions.R
#
# Generates publication-ready figures showing CIBERSORTx-derived immune cell
# fraction distributions across MPN disease subtypes (Healthy, ET, PV, PMF).
#
# This is the "full-cohort deconvolution overview" figure — the foundational
# result that shows WHAT the immune landscape looks like before we ask WHY.
#
# Also outputs a comparison table vs. previously published composition data
# (Holmström et al. / Hasselbalch et al.) for external corroboration.
#
# Inputs:
#   results/tables/CIBERSORTx_results/LM22_ref.csv  - CIBERSORTx LM22 fractions
#   results/tables/MPN_bulk_sample_metadata.txt      - Sample metadata
#
# Outputs:
#   results/figures/deconvolution/
#     Fig1a_all_lineages_boxplot.pdf        - All 22 LM22 cell types, colored by subtype
#     Fig1b_focused_lineages_boxplot.pdf    - Focus on 6 key lineages (main text figure)
#     Fig1c_stacked_bar_per_sample.pdf      - Stacked bar per sample ordered by subtype
#   results/tables/deconvolution/
#     CIBERSORTx_subtype_summary.csv        - Mean ± SD per cell type per subtype
#     CIBERSORTx_wilcoxon_vs_healthy.csv    - Wilcoxon p-values (BH-adjusted) vs Healthy
#     prior_literature_comparison.csv       - Comparison to published composition numbers
#
# Run from project root:
#   Rscript src/plot_cibersortx_proportions.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
})

# ── Paths ──────────────────────────────────────────────────────────────────
FRAC_FILE <- "results/tables/CIBERSORTx_results/LM22_ref.csv"
META_FILE <- "results/tables/MPN_bulk_sample_metadata.txt"
FIG_DIR   <- "results/figures/deconvolution"
TAB_DIR   <- "results/tables/deconvolution"

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

SUBTYPE_COLORS <- c("Healthy" = "#2E86AB", "ET" = "#F6AE2D",
                    "PV" = "#F26419", "PMF" = "#E84855")
COMPARISONS    <- list(c("Healthy", "ET"), c("Healthy", "PV"), c("Healthy", "PMF"))

# ── 1. Load Data ──────────────────────────────────────────────────────────
cat("=== Step 1: Loading CIBERSORTx Fractions ===\n")
frac_raw <- read.csv(FRAC_FILE, check.names = FALSE)
drop_cols <- c("P-value", "Correlation", "RMSE")
frac_raw  <- frac_raw[, !colnames(frac_raw) %in% drop_cols]

meta <- read.table(META_FILE, header = TRUE, sep = "\t", check.names = FALSE)
meta$Subtype <- dplyr::case_when(
  meta$Disease == "Control" ~ "Healthy",
  meta$Disease == "ET"      ~ "ET",
  meta$Disease == "PV"      ~ "PV",
  meta$Disease == "PMF"     ~ "PMF",
  TRUE ~ meta$Disease
)
meta$Subtype <- factor(meta$Subtype, levels = c("Healthy", "ET", "PV", "PMF"))

# Merge fractions with subtype metadata
frac_df <- frac_raw %>%
  rename(SampleID = Mixture) %>%
  left_join(meta[, c("SampleID", "Subtype")], by = "SampleID") %>%
  filter(!is.na(Subtype))

cat(sprintf("Loaded %d samples: %s\n", nrow(frac_df),
            paste(names(table(frac_df$Subtype)), table(frac_df$Subtype), sep = "=", collapse = ", ")))

# Convert fractions to percentage
cell_types <- setdiff(colnames(frac_df), c("SampleID", "Subtype"))
frac_long <- frac_df %>%
  pivot_longer(cols = all_of(cell_types), names_to = "CellType", values_to = "Fraction") %>%
  mutate(Percentage = Fraction * 100)

# ── 2. Summary Statistics ─────────────────────────────────────────────────
cat("\n=== Step 2: Summary Statistics ===\n")
summary_stats <- frac_long %>%
  group_by(Subtype, CellType) %>%
  summarise(
    Mean_Pct = mean(Percentage, na.rm = TRUE),
    SD_Pct   = sd(Percentage, na.rm = TRUE),
    Median_Pct = median(Percentage, na.rm = TRUE),
    N        = n(),
    .groups  = "drop"
  )
write.csv(summary_stats, file.path(TAB_DIR, "CIBERSORTx_subtype_summary.csv"), row.names = FALSE)

# ── 3. Wilcoxon Tests vs Healthy (BH-corrected) ───────────────────────────
cat("\n=== Step 3: Statistical Tests vs Healthy ===\n")
wilcox_results <- list()
healthy_df <- frac_long %>% filter(Subtype == "Healthy")

for (ct in cell_types) {
  hlt_vals <- healthy_df$Percentage[healthy_df$CellType == ct]
  for (sub in c("ET", "PV", "PMF")) {
    sub_vals <- frac_long$Percentage[frac_long$CellType == ct & frac_long$Subtype == sub]
    if (length(sub_vals) < 3) next
    wt <- wilcox.test(sub_vals, hlt_vals, exact = FALSE)
    wilcox_results[[paste(ct, sub, sep = "|")]] <- data.frame(
      CellType   = ct,
      Comparison = paste(sub, "vs Healthy"),
      Subtype    = sub,
      Median_Healthy = median(hlt_vals),
      Median_Sub     = median(sub_vals),
      Delta_Pct      = median(sub_vals) - median(hlt_vals),
      P_value    = wt$p.value,
      stringsAsFactors = FALSE
    )
  }
}
wilcox_df <- do.call(rbind, wilcox_results)
wilcox_df$FDR <- p.adjust(wilcox_df$P_value, method = "BH")
# Filter artifactual significance (zero or near-zero delta due to rank ties at 0)
wilcox_df$Sig <- ifelse(wilcox_df$FDR < 0.05 & abs(wilcox_df$Delta_Pct) >= 0.5,
                 ifelse(wilcox_df$FDR < 0.001, "***",
                 ifelse(wilcox_df$FDR < 0.01,  "**", "*")), "ns")
wilcox_df <- wilcox_df[order(wilcox_df$FDR), ]
write.csv(wilcox_df, file.path(TAB_DIR, "CIBERSORTx_wilcoxon_vs_healthy.csv"), row.names = FALSE)
cat("Significant cell types (FDR < 0.05 AND |Delta| >= 0.5%):\n")
print(wilcox_df[wilcox_df$Sig != "ns", c("CellType", "Comparison", "Delta_Pct", "FDR", "Sig")])

# ── 4. Prior Literature Comparison Table ─────────────────────────────────
# Compare our CIBERSORTx estimates to published whole blood composition in MPN.
# NOTE: Fill in the 'Published_*' columns with values from Holmström/Hasselbalch
# or Li et al. after literature review. Leave NA if not reported.
cat("\n=== Step 4: Prior Literature Comparison Table ===\n")
our_summary <- summary_stats %>%
  filter(Subtype == "Healthy") %>%
  select(CellType, Our_Mean_Pct = Mean_Pct, Our_SD_Pct = SD_Pct)

# Broad lineage aggregates for comparison (LM22 -> broad labels)
broad_map <- list(
  "CD8_T_cells"   = c("T cells CD8"),
  "CD4_T_cells"   = c("T cells CD4 naive", "T cells CD4 memory resting", "T cells CD4 memory activated",
                       "T cells follicular helper", "T cells regulatory (Tregs)"),
  "NK_cells"      = c("NK cells resting", "NK cells activated"),
  "B_cells"       = c("B cells naive", "B cells memory", "Plasma cells"),
  "Monocytes"     = c("Monocytes", "Macrophages M0", "Macrophages M1", "Macrophages M2"),
  "Neutrophils"   = c("Neutrophils")
)

broad_comparison <- lapply(names(broad_map), function(lbl) {
  cts <- broad_map[[lbl]]
  sub_df <- frac_df %>%
    select(SampleID, Subtype, all_of(intersect(cts, colnames(frac_df)))) %>%
    mutate(Broad_Fraction = rowSums(across(all_of(intersect(cts, colnames(frac_df))))) * 100)
  
  sub_df %>%
    group_by(Subtype) %>%
    summarise(Our_Mean_Pct = mean(Broad_Fraction), Our_SD_Pct = sd(Broad_Fraction), .groups = "drop") %>%
    mutate(Lineage = lbl)
}) %>% bind_rows()

# Placeholder columns for literature values — fill in manually after lit review
broad_comparison$Published_Mean_Pct <- NA_real_
broad_comparison$Published_Source    <- NA_character_
broad_comparison$Notes               <- NA_character_

write.csv(broad_comparison, file.path(TAB_DIR, "prior_literature_comparison.csv"), row.names = FALSE)
cat("Literature comparison table written. Fill 'Published_Mean_Pct' and 'Published_Source' columns manually.\n")
cat("File: results/tables/deconvolution/prior_literature_comparison.csv\n")

# ── 5. Fig 1a: All LM22 cell types ───────────────────────────────────────
cat("\n=== Step 5: Generating Figures ===\n")

# Drop cell types that are essentially zero across all samples (mean < 0.5%)
nonzero_cts <- summary_stats %>%
  group_by(CellType) %>%
  summarise(Global_Mean = mean(Mean_Pct)) %>%
  filter(Global_Mean >= 0.5) %>%
  pull(CellType)

plot_df_all <- frac_long %>% filter(CellType %in% nonzero_cts)
plot_df_all$CellType <- factor(plot_df_all$CellType)

p_all <- ggplot(plot_df_all, aes(x = Subtype, y = Percentage, fill = Subtype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.12, alpha = 0.25, size = 0.6, color = "black") +
  scale_fill_manual(values = SUBTYPE_COLORS) +
  facet_wrap(~CellType, scales = "free_y", ncol = 4) +
  labs(
    title    = "CIBERSORTx LM22 Cell Fraction Estimates by MPN Subtype",
    subtitle = sprintf("n=%d samples (Healthy=%d, ET=%d, PV=%d, PMF=%d)",
                       nrow(frac_df),
                       sum(frac_df$Subtype == "Healthy"),
                       sum(frac_df$Subtype == "ET"),
                       sum(frac_df$Subtype == "PV"),
                       sum(frac_df$Subtype == "PMF")),
    x = NULL, y = "Cell Fraction (%)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position  = "none",
    strip.text       = element_text(size = 7, face = "bold"),
    axis.text.x      = element_text(angle = 35, hjust = 1, size = 7),
    plot.title       = element_text(face = "bold", hjust = 0.5),
    plot.subtitle    = element_text(hjust = 0.5, color = "grey40")
  )
ggsave(file.path(FIG_DIR, "Fig1a_all_lineages_boxplot.pdf"), p_all, width = 14, height = 12)
cat("Saved: Fig1a_all_lineages_boxplot.pdf\n")

# ── 6. Fig 1b: Focused 6 lineages (main text) ────────────────────────────
# Focus on the lineages most relevant to the T-cell story
focus_cts <- c("T cells CD8", "T cells CD4 memory resting", "NK cells resting",
                "Monocytes", "Neutrophils", "B cells naive")

plot_df_focus <- frac_long %>%
  filter(CellType %in% focus_cts) %>%
  mutate(CellType = factor(CellType, levels = focus_cts))

# Clean display labels
ct_labels <- c(
  "T cells CD8"                 = "CD8+ T cells",
  "T cells CD4 memory resting"  = "CD4+ Memory T cells",
  "NK cells resting"            = "NK cells",
  "Monocytes"                   = "Monocytes",
  "Neutrophils"                 = "Neutrophils",
  "B cells naive"               = "Naive B cells"
)
plot_df_focus$CellType_Label <- ct_labels[as.character(plot_df_focus$CellType)]
plot_df_focus$CellType_Label <- factor(plot_df_focus$CellType_Label, levels = ct_labels)

p_focus <- ggplot(plot_df_focus, aes(x = Subtype, y = Percentage, fill = Subtype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, alpha = 0.35, size = 1.0, color = "black") +
  stat_compare_means(
    comparisons = COMPARISONS,
    method = "wilcox.test",
    label = "p.signif",
    hide.ns = TRUE,
    size = 3.5
  ) +
  scale_fill_manual(values = SUBTYPE_COLORS) +
  facet_wrap(~CellType_Label, scales = "free_y", ncol = 3) +
  labs(
    title    = "Immune Cell Composition by MPN Subtype",
    subtitle = sprintf("CIBERSORTx LM22 deconvolution of bulk microarray (n=%d samples)", nrow(frac_df)),
    x = NULL, y = "Estimated Cell Fraction (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    strip.text      = element_text(size = 11, face = "bold"),
    axis.text.x     = element_text(size = 10),
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 13),
    plot.subtitle   = element_text(hjust = 0.5, color = "grey40", size = 10)
  )
ggsave(file.path(FIG_DIR, "Fig1b_focused_lineages_boxplot.pdf"), p_focus, width = 10, height = 7)
cat("Saved: Fig1b_focused_lineages_boxplot.pdf\n")

# ── 7. Fig 1c: Stacked bar per sample ────────────────────────────────────
# Order samples by subtype then by CD8 fraction within subtype
frac_for_bar <- frac_df %>%
  arrange(Subtype, desc(`T cells CD8`)) %>%
  mutate(SampleID = factor(SampleID, levels = SampleID))

bar_long <- frac_for_bar %>%
  select(SampleID, Subtype, all_of(nonzero_cts)) %>%
  pivot_longer(cols = all_of(nonzero_cts), names_to = "CellType", values_to = "Fraction")

p_bar <- ggplot(bar_long, aes(x = SampleID, y = Fraction * 100, fill = CellType)) +
  geom_bar(stat = "identity", width = 1) +
  facet_grid(~Subtype, scales = "free_x", space = "free_x") +
  labs(
    title = "Per-Sample Immune Composition (CIBERSORTx LM22)",
    x = "Samples", y = "Cell Fraction (%)", fill = "Cell Type"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    legend.text  = element_text(size = 7),
    legend.key.size = unit(0.4, "cm"),
    plot.title   = element_text(face = "bold", hjust = 0.5),
    strip.text   = element_text(face = "bold")
  )
ggsave(file.path(FIG_DIR, "Fig1c_stacked_bar_per_sample.pdf"), p_bar, width = 14, height = 6)
cat("Saved: Fig1c_stacked_bar_per_sample.pdf\n")

cat("\n=== ALL DONE ===\n")
cat("Figures: results/figures/deconvolution/\n")
cat("Tables:  results/tables/deconvolution/\n")
cat("\nACTION REQUIRED:\n")
cat("  -> Open results/tables/deconvolution/prior_literature_comparison.csv\n")
cat("  -> Fill in 'Published_Mean_Pct' and 'Published_Source' from:\n")
cat("     - Holmstrom/Hasselbalch et al. (original cohort paper)\n")
cat("     - Li et al. (if they reported composition)\n")
cat("  -> This becomes Supplementary Table S1 (external corroboration).\n")
