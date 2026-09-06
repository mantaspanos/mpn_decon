#!/usr/bin/env Rscript
# src/generate_master_heatmap.R
# Generates a clean, publication-ready heatmap showing the progression of T-cell
# functional states (Exhaustion, OxPhos, Glycolysis, IL2/STAT5) across disease subtypes.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

cat("=== Loading ssGSEA Scores ===\n")
score_file <- "results/tables/TCA_all_compartment_scores.csv"

if (!file.exists(score_file)) {
  stop("Missing baseline ssGSEA score tables. Run Phase 3/4 baseline scripts first.")
}

scores <- read.csv(score_file, stringsAsFactors = FALSE)

# Select target pathways
pathways <- c(
  "MPN_Robust_Exhaustion",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_IL2_STAT5_SIGNALING"
)

# Select target compartments
compartments_to_keep <- c("CD8", "CD4_mem_resting")

# Filter data — MPN patients only (Healthy excluded: 100% confounded with GSE26049 batch)
df_sub <- scores %>%
  filter(
    GeneSet %in% pathways,
    Compartment %in% compartments_to_keep,
    !grepl("^Ctrl|^Control|^Healthy", Subtype, ignore.case = TRUE)
  )

# Calculate mean score per subtype, compartment, pathway
df_mean <- df_sub %>%
  group_by(Subtype, Compartment, GeneSet) %>%
  summarise(MeanScore = mean(Score, na.rm = TRUE), .groups = "drop")

# Z-score each pathway across subtypes within each compartment to show relative progression
combined <- df_mean %>%
  group_by(Compartment, GeneSet) %>%
  mutate(ZScore = (MeanScore - mean(MeanScore)) / sd(MeanScore)) %>%
  ungroup()

# Clean up pathway names for plotting
combined$Pathway_Clean <- gsub("^HALLMARK_", "", combined$GeneSet)
combined$Pathway_Clean <- gsub("_", " ", combined$Pathway_Clean)
combined$Pathway_Clean <- ifelse(combined$Pathway_Clean == "MPN Robust Exhaustion", "Exhaustion (Wherry)", combined$Pathway_Clean)

# Rename compartments for plotting
combined$Compartment_Label <- ifelse(combined$Compartment == "CD8", "CD8+ T-cells", "CD4+ Memory Resting T-cells")
combined$Compartment_Label <- factor(combined$Compartment_Label, levels = c("CD8+ T-cells", "CD4+ Memory Resting T-cells"))

# Standardise and order disease subtypes (MPN only)
combined$Subtype <- factor(combined$Subtype, levels = c("ET", "PV", "PMF"))

# Order pathways logically
combined$Pathway_Clean <- factor(combined$Pathway_Clean, levels = c(
  "Exhaustion (Wherry)",
  "IL2 STAT5 SIGNALING",
  "GLYCOLYSIS",
  "OXIDATIVE PHOSPHORYLATION"
))

cat("=== Generating Master Heatmap ===\n")
# Plot Heatmap
p <- ggplot(combined, aes(x = Subtype, y = Pathway_Clean, fill = ZScore)) +
  geom_tile(color = "white", linewidth = 0.8) +
  scale_fill_gradient2(low = "#4575b4", mid = "#ffffbf", high = "#d73027", midpoint = 0,
                       name = "Relative\nZ-Score") +
  facet_wrap(~ Compartment_Label, ncol = 2) +
  theme_bw() +
  theme(
    axis.text = element_text(size = 11, face = "bold", color = "black"),
    axis.title = element_blank(),
    strip.text = element_text(size = 12, face = "bold"),
    strip.background = element_rect(fill = "lightgrey"),
    legend.title = element_text(face = "bold", size = 10),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5)
  ) +
  labs(title = "T-Cell Functional State Evolution Across MPN Disease Spectrum",
       subtitle = "Relative Z-scores within MPN patients only (ET / PV / PMF; Healthy excluded — batch-confounded)")

dir.create("results/figures/heatmap", recursive = TRUE, showWarnings = FALSE)
out_fig <- "results/figures/heatmap/Tcell_state_subtype_heatmap.pdf"
ggsave(out_fig, p, width = 10, height = 4.5)

cat("Successfully saved master heatmap to:", out_fig, "\n")
