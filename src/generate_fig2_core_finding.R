#!/usr/bin/env Rscript
# src/generate_fig2_core_finding.R
# Generates Figure 2: CD8+ T-cell Exhaustion is coupled with Metabolic Paralysis across MPN subtypes
# Panel A: Pooled Exhaustion vs OxPhos (MPN only)
# Panel B: Subtype-stratified Exhaustion vs OxPhos
# Panel C: Pooled Exhaustion vs CYT score (negative control)
# Panel D: Subtype-stratified Exhaustion vs CYT score

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
})

cat("=== Generating Figure 2: Exhaustion vs Metabolic Paralysis ===\n\n")

scores_file <- "results/tables/bmind_cd8_analysis/cd8_pathway_scores.csv"
if (!file.exists(scores_file)) {
  stop("Missing cd8_pathway_scores.csv. Run analyze_bmind_cd8.R first to generate it.")
}

scores_df <- read.csv(scores_file, stringsAsFactors = FALSE)

# Filter for MPN only (exclude Healthy) for correlation analysis
mpn_df <- scores_df %>% 
  filter(Condition %in% c("ET", "PV", "PMF")) %>%
  mutate(Condition = factor(Condition, levels = c("ET", "PV", "PMF")))

n_mpn <- nrow(mpn_df)
cat(sprintf("Loaded %d MPN samples.\n", n_mpn))

# Color palette for subtypes
subtype_colors <- c("ET" = "#E84855", "PV" = "#F6AE2D", "PMF" = "#5C4D7D", "Pooled" = "#2b2d42")

# Helper function to create standard scatter plot
create_scatter <- function(df, x_var, y_var, title, subtitle, color_val, add_facet = FALSE) {
  p <- ggscatter(df, x = x_var, y = y_var,
                 color = color_val, alpha = 0.6, size = 1.5,
                 add = "reg.line", conf.int = TRUE, 
                 add.params = list(color = "black", fill = "lightgray")) +
    labs(title = title, subtitle = subtitle,
         x = paste(x_var, "Score"), y = paste(y_var, "Score")) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold", size = 16))
    
  if (add_facet) {
    p <- p + facet_wrap(~Condition) +
      stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 4)
  } else {
    p <- p + stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 5)
  }
  return(p)
}


# --- Panel A & B: Exhaustion vs OxPhos ---
cat("Generating OxPhos panels...\n")

panel_a <- create_scatter(mpn_df, 
                          x_var = "MPN_Robust_Exhaustion", 
                          y_var = "OXIDATIVE_PHOSPHORYLATION", 
                          title = "Metabolic Paralysis", 
                          subtitle = sprintf("Pooled MPN (n=%d)", n_mpn),
                          color_val = subtype_colors["Pooled"])

# For faceted, we use the aes(color=Condition) so each gets its own color
panel_b <- ggscatter(mpn_df, x = "MPN_Robust_Exhaustion", y = "OXIDATIVE_PHOSPHORYLATION",
                     color = "Condition", alpha = 0.6, size = 1.5,
                     add = "reg.line", conf.int = TRUE, 
                     add.params = list(color = "black", fill = "lightgray")) +
  scale_color_manual(values = subtype_colors) +
  facet_wrap(~Condition) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = 0.85, size = 4) +
  labs(title = "Consistent Across Subtypes", 
       subtitle = "Subtype-stratified (Simpson's Paradox check)",
       x = "MPN_Robust_Exhaustion Score", y = "OXIDATIVE_PHOSPHORYLATION Score") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16), legend.position = "none")


# --- Panel C & D: Exhaustion vs CYT (Control) ---
cat("Generating CYT panels...\n")

panel_c <- create_scatter(mpn_df, 
                          x_var = "MPN_Robust_Exhaustion", 
                          y_var = "CYT_Score", 
                          title = "Cytotoxicity (Control)", 
                          subtitle = sprintf("Pooled MPN (n=%d)", n_mpn),
                          color_val = subtype_colors["Pooled"])

panel_d <- ggscatter(mpn_df, x = "MPN_Robust_Exhaustion", y = "CYT_Score",
                     color = "Condition", alpha = 0.6, size = 1.5,
                     add = "reg.line", conf.int = TRUE, 
                     add.params = list(color = "black", fill = "lightgray")) +
  scale_color_manual(values = subtype_colors) +
  facet_wrap(~Condition) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = 0.85, size = 4) +
  labs(title = "No Consistent Coupling", 
       subtitle = "Subtype-stratified",
       x = "MPN_Robust_Exhaustion Score", y = "CYT_Score") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 16), legend.position = "none")


# -----------------------------------------------------------------------------
# Assembly & Saving
# -----------------------------------------------------------------------------
cat("Assembling Figure 2...\n")

final_plot <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 18, face = "bold"))

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "Fig2_Exhaustion_vs_Metabolism.pdf")
out_png <- file.path(out_dir, "Fig2_Exhaustion_vs_Metabolism.png")

ggsave(out_pdf, final_plot, width = 14, height = 10, dpi = 300)
ggsave(out_png, final_plot, width = 14, height = 10, dpi = 300, bg = "white")

cat(sprintf("Figure 2 saved to:\n  - %s\n  - %s\n", out_pdf, out_png))
cat("=== DONE ===\n")
