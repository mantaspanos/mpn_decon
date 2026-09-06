#!/usr/bin/env Rscript
# src/generate_fig3_subtypes.R
# Generates Figure 3: CD8+ metabolic dysfunction is a pan-MPN phenomenon
# Panel A: Exhaustion Score (Healthy vs MPN subtypes)
# Panel B: OxPhos Score
# Panel C: Glycolysis Score
# Panel D: Cytotoxicity Score

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

cat("=== Generating Figure 3: Subtype-Invariance (Pan-MPN Phenomenon) ===\n\n")

scores_file <- "results/tables/bmind_cd8_analysis/cd8_pathway_scores.csv"
kw_file <- "results/tables/bmind_cd8_analysis/kw_mpn_only.csv"

if (!file.exists(scores_file) || !file.exists(kw_file)) {
  stop("Missing required CSV files in results/tables/bmind_cd8_analysis/. Run analyze_bmind_cd8.R first.")
}

scores_df <- read.csv(scores_file, stringsAsFactors = FALSE)
kw_df <- read.csv(kw_file, stringsAsFactors = FALSE)

# Ensure Condition is ordered logically
scores_df$Condition <- factor(scores_df$Condition, levels = c("Healthy", "ET", "PV", "PMF"))

# Consistent colors
subtype_colors <- c("Healthy" = "#2E86AB", "ET" = "#E84855", "PV" = "#F6AE2D", "PMF" = "#5C4D7D")

# Function to create standard boxplot
create_boxplot <- function(feat_name, plot_title, y_label = "CD8-Specific Score") {
  
  # Fetch MPN-only KW p-value
  kw_row <- kw_df %>% filter(Feature == feat_name)
  if (nrow(kw_row) == 1) {
    p_val <- kw_row$KW_p
    sub_text <- sprintf("KW p (MPN-only) = %.3g", p_val)
  } else {
    sub_text <- "KW p (MPN-only): Not Found"
  }
  
  p <- ggplot(scores_df, aes(x = Condition, y = .data[[feat_name]], fill = Condition)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.6, color = "darkgray") +
    scale_fill_manual(values = subtype_colors) +
    labs(title = plot_title,
         subtitle = sub_text,
         x = NULL, y = y_label) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "none", 
      plot.title = element_text(face = "bold", size = 16),
      axis.text.x = element_text(face = "bold")
    )
  return(p)
}

cat("Generating panels...\n")

panel_a <- create_boxplot("MPN_Robust_Exhaustion", "CD8+ Exhaustion")
panel_b <- create_boxplot("OXIDATIVE_PHOSPHORYLATION", "Oxidative Phosphorylation")
panel_c <- create_boxplot("GLYCOLYSIS", "Glycolysis")
panel_d <- create_boxplot("CYT_Score", "Cytotoxicity (GZMA/PRF1)")

# -----------------------------------------------------------------------------
# Assembly & Saving
# -----------------------------------------------------------------------------
cat("Assembling Figure 3...\n")

# Combine panels using patchwork (2x2 grid)
final_plot <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_annotation(
    title = "CD8+ T-cell Dysfunction is a Pan-MPN Phenomenon",
    subtitle = "Healthy controls shown for reference (excluded from statistical testing)",
    tag_levels = 'A'
  ) & 
  theme(plot.tag = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 20, face = "bold"))

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "Fig3_Pan_MPN_Subtypes.pdf")
out_png <- file.path(out_dir, "Fig3_Pan_MPN_Subtypes.png")

ggsave(out_pdf, final_plot, width = 12, height = 10, dpi = 300)
ggsave(out_png, final_plot, width = 12, height = 10, dpi = 300, bg = "white")

cat(sprintf("Figure 3 saved to:\n  - %s\n  - %s\n", out_pdf, out_png))
cat("=== DONE ===\n")
