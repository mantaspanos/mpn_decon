#!/usr/bin/env Rscript

# compare_cibersortx_results.R
# Three validation metrics:
#   1. Cross-reference concordance  – do broad lineages agree between LM22 and custom?
#   2. Within-dataset biological signal – are exhausted CD8 cells elevated in ET vs Ctrl?
#   3. Reference quality (RMSE / Correlation) – does CIBERSORTx fit the mixture well?

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# ── Paths ──────────────────────────────────────────────────────────────────
LM22_FILE  <- "results/tables/CIBERSORTx_results/LM22_ref.csv"
CUST_FILE  <- "results/tables/CIBERSORTx_results/custom_scRNAseq_ref.csv"
OUT_DIR    <- "results/figures/validation"
OUT_TABLE  <- "results/tables/CIBERSORTx_comparison_summary.csv"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Load ───────────────────────────────────────────────────────────────────
cat("Loading results...\n")
lm22 <- read.csv(LM22_FILE, check.names = FALSE)
cust <- read.csv(CUST_FILE, check.names = FALSE)

# Align row order
cust <- cust[match(lm22$Mixture, cust$Mixture), ]
samples <- lm22$Mixture

# Derive condition from sample name (Ctrl_ vs ET_ or similar prefix)
condition <- ifelse(grepl("^Ctrl", samples), "Healthy", "ET/MPN")

# ═══════════════════════════════════════════════════════════════════════════
#  METRIC 1 — Cross-reference concordance (broad lineage correlation)
# ═══════════════════════════════════════════════════════════════════════════
cat("\n=== Metric 1: Cross-reference concordance ===\n")

# Aggregate custom sub-types → broad lineages
custom_total_CD8     <- cust$CD8_Effector + cust$CD8_Exhausted
custom_total_Bcells  <- cust$`B cells`
custom_monocytes     <- cust$Monocytes
custom_neutrophils   <- cust$Neutrophil
custom_NK            <- cust$`NK cells`

lm22_total_CD8   <- lm22$`T cells CD8`
lm22_Bcells      <- lm22$`B cells naive` + lm22$`B cells memory` + lm22$`Plasma cells`
lm22_monocytes   <- lm22$Monocytes + lm22$`Macrophages M0` + lm22$`Macrophages M1` + lm22$`Macrophages M2`
lm22_neutrophils <- lm22$Neutrophils
lm22_NK          <- lm22$`NK cells resting` + lm22$`NK cells activated`

lineage_pairs <- list(
  CD8         = list(lm22 = lm22_total_CD8,   custom = custom_total_CD8),
  `B cells`   = list(lm22 = lm22_Bcells,      custom = custom_total_Bcells),
  Monocytes   = list(lm22 = lm22_monocytes,   custom = custom_monocytes),
  Neutrophils = list(lm22 = lm22_neutrophils, custom = custom_neutrophils),
  NK          = list(lm22 = lm22_NK,          custom = custom_NK)
)

concordance_plots <- list()
concordance_results <- data.frame(Lineage = character(), PearsonR = numeric(), stringsAsFactors = FALSE)

for (lin in names(lineage_pairs)) {
  x <- lineage_pairs[[lin]]$lm22
  y <- lineage_pairs[[lin]]$custom
  r <- cor(x, y, method = "pearson")
  concordance_results <- rbind(concordance_results, data.frame(Lineage = lin, PearsonR = round(r, 3)))
  
  p <- ggplot(data.frame(lm22 = x, custom = y, cond = condition),
              aes(x = lm22, y = custom, color = cond)) +
    geom_point(alpha = 0.7, size = 2) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed", linewidth = 0.6) +
    geom_abline(slope = 1, intercept = 0, color = "grey60", linetype = "dotted") +
    scale_color_manual(values = c("Healthy" = "#2E86AB", "ET/MPN" = "#E84855")) +
    annotate("text", x = -Inf, y = Inf, label = sprintf("r = %.3f", r),
             hjust = -0.15, vjust = 1.6, size = 3.8, fontface = "bold") +
    labs(title = lin, x = "LM22 fraction", y = "Custom fraction", color = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          legend.position = "bottom")
  concordance_plots[[lin]] <- p
}

cat("Pearson correlations (LM22 vs Custom):\n")
print(concordance_results)

m1_plot <- wrap_plots(concordance_plots, ncol = 3) +
  plot_annotation(title = "Metric 1 — Cross-Reference Concordance",
                  subtitle = "Aggregated broad lineages: LM22 vs Custom scRNA-seq")
ggsave(file.path(OUT_DIR, "M1_concordance.pdf"), m1_plot, width = 14, height = 9)

# ═══════════════════════════════════════════════════════════════════════════
#  METRIC 2 — Within-dataset biological signal (ET vs Healthy)
#             Key question: is CD8_Exhausted elevated in ET?
# ═══════════════════════════════════════════════════════════════════════════
cat("\n=== Metric 2: Biological signal — ET vs Healthy ===\n")

bio_df <- data.frame(
  Sample        = samples,
  Condition     = condition,
  CD8_Exhausted = cust$CD8_Exhausted,
  CD8_Effector  = cust$CD8_Effector,
  Exhaustion_ratio = cust$CD8_Exhausted / (cust$CD8_Exhausted + cust$CD8_Effector + 1e-9),
  Progenitors   = cust$Progenitors,
  Neutrophils   = cust$Neutrophil,
  Monocytes     = cust$Monocytes
)

# Summary stats
bio_summary <- bio_df %>%
  group_by(Condition) %>%
  summarise(
    n                   = n(),
    CD8_Exhausted_mean  = round(mean(CD8_Exhausted), 4),
    CD8_Effector_mean   = round(mean(CD8_Effector), 4),
    Exhaustion_ratio    = round(mean(Exhaustion_ratio), 4),
    Progenitors_mean    = round(mean(Progenitors), 4),
    .groups = "drop"
  )
cat("Biological summary:\n"); print(bio_summary)

# Wilcoxon test for CD8_Exhausted
if (length(unique(condition)) == 2) {
  wt <- wilcox.test(CD8_Exhausted ~ Condition, data = bio_df)
  cat(sprintf("\nWilcoxon p-value (CD8_Exhausted ET vs Healthy): %.4f\n", wt$p.value))
}

# Box + jitter plots for key markers
bio_long <- bio_df %>%
  select(Sample, Condition, CD8_Exhausted, CD8_Effector, Exhaustion_ratio, Progenitors) %>%
  pivot_longer(cols = c(CD8_Exhausted, CD8_Effector, Exhaustion_ratio, Progenitors),
               names_to = "CellType", values_to = "Fraction")

m2_plot <- ggplot(bio_long, aes(x = Condition, y = Fraction, fill = Condition)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.2) +
  scale_fill_manual(values = c("Healthy" = "#2E86AB", "ET/MPN" = "#E84855")) +
  facet_wrap(~ CellType, scales = "free_y", ncol = 2) +
  labs(title = "Metric 2 — Biological Signal: ET/MPN vs Healthy",
       subtitle = "Key custom reference cell types",
       x = NULL, y = "CIBERSORTx Fraction") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(OUT_DIR, "M2_biological_signal.pdf"), m2_plot, width = 10, height = 8)

# ═══════════════════════════════════════════════════════════════════════════
#  METRIC 3 — Reference quality (RMSE and Correlation from CIBERSORTx output)
# ═══════════════════════════════════════════════════════════════════════════
cat("\n=== Metric 3: Reference quality (RMSE / Correlation) ===\n")

quality_df <- data.frame(
  Sample      = samples,
  Condition   = condition,
  LM22_Corr   = lm22$Correlation,
  LM22_RMSE   = lm22$RMSE,
  Custom_Corr = cust$Correlation,
  Custom_RMSE = cust$RMSE
)

quality_summary <- quality_df %>%
  summarise(
    LM22_mean_corr   = round(mean(LM22_Corr, na.rm=TRUE), 4),
    LM22_mean_RMSE   = round(mean(LM22_RMSE, na.rm=TRUE), 4),
    Custom_mean_corr = round(mean(Custom_Corr, na.rm=TRUE), 4),
    Custom_mean_RMSE = round(mean(Custom_RMSE, na.rm=TRUE), 4)
  )
cat("Quality summary:\n"); print(quality_summary)

q_long <- quality_df %>%
  select(Sample, Condition, LM22_Corr, Custom_Corr, LM22_RMSE, Custom_RMSE) %>%
  pivot_longer(cols = c(LM22_Corr, Custom_Corr, LM22_RMSE, Custom_RMSE),
               names_to = "Metric", values_to = "Value") %>%
  mutate(Reference = ifelse(grepl("LM22", Metric), "LM22", "Custom"),
         MetricType = ifelse(grepl("Corr", Metric), "Pearson R (fit)", "RMSE (fit error)"))

m3_plot <- ggplot(q_long, aes(x = Reference, y = Value, fill = Reference)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.12, alpha = 0.4, size = 1.2) +
  scale_fill_manual(values = c("LM22" = "#5C6BC0", "Custom" = "#26A69A")) +
  facet_wrap(~ MetricType, scales = "free_y") +
  labs(title = "Metric 3 — CIBERSORTx Fit Quality",
       subtitle = "Higher Pearson R and lower RMSE = better reference",
       x = NULL, y = "Value") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(OUT_DIR, "M3_fit_quality.pdf"), m3_plot, width = 9, height = 6)

# ── Save summary table ─────────────────────────────────────────────────────
write.csv(bio_df, OUT_TABLE, row.names = FALSE)
cat("\nSummary table saved to:", OUT_TABLE, "\n")
cat("\n=== ALL DONE ===\n")
cat("PDFs written to:", OUT_DIR, "\n")
cat("  M1_concordance.pdf       — LM22 vs Custom lineage correlation\n")
cat("  M2_biological_signal.pdf — ET vs Healthy cell-type differences\n")
cat("  M3_fit_quality.pdf       — CIBERSORTx RMSE + Pearson fit\n")
