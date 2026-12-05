#!/usr/bin/env Rscript
# src/generate_fig4_ifna_recovery.R
# Generates Figure 4: IFN-alpha Treatment Fails to Rescue CD8+ Metabolic Paralysis
# Panel A: Exhaustion Score (Pre vs Post IFN-a)
# Panel B: OxPhos Score
# Panel C: Glycolysis Score
# Panel D: Cytotoxicity Score
# Panel E: ISG Score (Positive Control)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
})

cat("=== Generating Figure 4: IFN-alpha Treatment Recovery ===\n\n")

plot_data_file <- "results/tables/IFNA_plot_data.csv"

if (!file.exists(plot_data_file)) {
  stop("Missing IFNA_plot_data.csv. Run run_ifna_recovery_analysis.R first.")
}

plot_data <- read.csv(plot_data_file, stringsAsFactors = FALSE)

# We are focusing ONLY on CD8 T cells for the main text Figure 4
plot_data <- plot_data %>% filter(Compartment == "CD8")

# Ensure ordering
plot_data$TimepointLabel <- factor(plot_data$TimepointLabel, levels = c("Baseline", "IFN-alpha2"))

# Friendly titles for the panels
title_map <- c(
  "MPN_Robust_Exhaustion" = "CD8+ Exhaustion",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION" = "Oxidative Phosphorylation",
  "HALLMARK_GLYCOLYSIS" = "Glycolysis",
  "CYT_SCORE" = "Cytotoxicity (GZMA/PRF1)",
  "YAO_21_ISG_PANEL" = "ISG Response (Yao et al. 2009)"
)

create_paired_plot <- function(gs_name) {
  sub_data <- plot_data %>% filter(GeneSet == gs_name)
  n_pairs <- length(unique(sub_data$PatientCode))
  
  if (nrow(sub_data) == 0) stop(sprintf("No data found for %s", gs_name))
  
  p <- ggpaired(sub_data, x = "TimepointLabel", y = "Score", 
                id = "PatientCode", color = "TimepointLabel", line.color = "gray", 
                line.size = 0.4, palette = c("#F6AE2D", "#2E86AB")) +
    stat_compare_means(paired = TRUE, exact = FALSE, label = "p.format", label.y.npc = 0.95, size=4.5) +
    labs(title = title_map[gs_name],
         subtitle = sprintf("Paired cohort (n = %d)", n_pairs),
         x = NULL, y = "Score") +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 16),
      axis.text.x = element_text(face = "bold", size = 12)
    )
  return(p)
}

cat("Generating panels...\n")

panel_a <- create_paired_plot("MPN_Robust_Exhaustion")
panel_b <- create_paired_plot("HALLMARK_OXIDATIVE_PHOSPHORYLATION")
panel_c <- create_paired_plot("HALLMARK_GLYCOLYSIS")
panel_d <- create_paired_plot("CYT_SCORE")
panel_e <- create_paired_plot("YAO_21_ISG_PANEL")

# -----------------------------------------------------------------------------
# Assembly & Saving
# -----------------------------------------------------------------------------
cat("Assembling Figure 4...\n")

# Combine panels using patchwork (top row: 3 panels, bottom row: 2 panels + spacer)
layout <- "
ABC
DE#
"
final_plot <- panel_a + panel_b + panel_c + panel_d + panel_e +
  plot_layout(design = layout) +
  plot_annotation(
    title = "IFN-alpha Treatment Fails to Rescue CD8+ Metabolic Paralysis",
    subtitle = "Paired baseline vs. on-treatment TCA-imputed CD8+ T-cells (GSE57793)",
    tag_levels = 'A'
  ) & 
  theme(plot.tag = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold"))

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "Fig4_IFNA_Recovery_with_Control.pdf")
out_png <- file.path(out_dir, "Fig4_IFNA_Recovery_with_Control.png")

ggsave(out_pdf, final_plot, width = 15, height = 10, dpi = 300)
ggsave(out_png, final_plot, width = 15, height = 10, dpi = 300, bg = "white")

cat(sprintf("Figure 4 saved to:\n  - %s\n  - %s\n", out_pdf, out_png))
cat("=== DONE ===\n")
