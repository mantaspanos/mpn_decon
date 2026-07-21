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
cd8_file <- "results/tables/TCA_CD8_ssGSEA_scores.csv"
cd4_file <- "results/tables/TCA_CD4_memory_resting_ssGSEA_scores.csv"

if (!file.exists(cd8_file) || !file.exists(cd4_file)) {
  stop("Missing baseline ssGSEA score tables. Run Phase 3/4 baseline scripts first.")
}

cd8 <- read.csv(cd8_file, check.names = FALSE)
cd4 <- read.csv(cd4_file, check.names = FALSE)

# Standardise column names (case-insensitive checks)
standardize_cols <- function(df) {
  # Map lowercase 'subtype' to 'Subtype'
  if ("subtype" %in% colnames(df)) {
    df <- df %>% rename(Subtype = subtype)
  }
  return(df)
}

cd8 <- standardize_cols(cd8)
cd4 <- standardize_cols(cd4)

# Select target pathways
pathways <- c(
  "MPN_Robust_Exhaustion",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_IL2_STAT5_SIGNALING"
)

# Verify pathways are in the dataframes
for (path in pathways) {
  if (!path %in% colnames(cd8)) stop(sprintf("Pathway '%s' not found in CD8 scores.", path))
  if (!path %in% colnames(cd4)) stop(sprintf("Pathway '%s' not found in CD4 memory resting scores.", path))
}

process_scores <- function(df, compartment_name) {
  # Keep only pathways and Subtype
  df_sub <- df[, c(pathways, "Subtype")]
  
  # Calculate mean score per subtype
  df_mean <- df_sub %>%
    group_by(Subtype) %>%
    summarise(across(everything(), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
    pivot_longer(cols = -Subtype, names_to = "Pathway", values_to = "MeanScore") %>%
    mutate(Compartment = compartment_name)
  
  return(df_mean)
}

df_cd8_mean <- process_scores(cd8, "CD8+ T-cells")
df_cd4_mean <- process_scores(cd4, "CD4+ Memory Resting T-cells")

combined <- rbind(df_cd8_mean, df_cd4_mean)

# Z-score each pathway across subtypes within each compartment to show relative progression
combined <- combined %>%
  group_by(Compartment, Pathway) %>%
  mutate(ZScore = (MeanScore - mean(MeanScore)) / sd(MeanScore)) %>%
  ungroup()

# Clean up pathway names for plotting
combined$Pathway_Clean <- gsub("^HALLMARK_", "", combined$Pathway)
combined$Pathway_Clean <- gsub("_", " ", combined$Pathway_Clean)
combined$Pathway_Clean <- ifelse(combined$Pathway_Clean == "MPN Robust Exhaustion", "Exhaustion (Wherry)", combined$Pathway_Clean)

# Standardise and order disease subtypes
# Map Control -> Healthy if needed
combined$Subtype <- ifelse(combined$Subtype == "Control", "Healthy", combined$Subtype)
combined$Subtype <- factor(combined$Subtype, levels = c("Healthy", "ET", "PV", "PMF"))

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
  facet_wrap(~ Compartment, ncol = 2) +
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
  labs(title = "T-Cell Functional State Evolution Across MPN Subtypes",
       subtitle = "Relative Z-scores of baseline compartment-specific ssGSEA scores")

dir.create("results/figures/heatmap", recursive = TRUE, showWarnings = FALSE)
out_fig <- "results/figures/heatmap/Tcell_state_subtype_heatmap.pdf"
ggsave(out_fig, p, width = 10, height = 4.5)

cat("Successfully saved master heatmap to:", out_fig, "\n")
