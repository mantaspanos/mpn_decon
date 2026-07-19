#!/usr/bin/env Rscript
# src/qc_tca_imputation.R
# This script performs a QC check on the TCA-imputed CD8 matrix by plotting
# the expression of lineage-defining markers across different cell compartments.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

cat("Loading TCA imputed matrices...\n")
cts_file <- "results/tables/TCA_CTS_expression.rds"
if(!file.exists(cts_file)) {
  stop("TCA_CTS_expression.rds not found! Please ensure Phase 3 TCA step has been completed.")
}

cts <- readRDS(cts_file)

# Target genes for QC
pos_markers <- c("CD8A", "CD8B", "CD3D", "CD3E")
neg_markers <- c("MPO", "ELANE", "CD14")
all_markers <- c(pos_markers, neg_markers)

# Extract expression
df_list <- list()

for (ct in names(cts)) {
  mat <- cts[[ct]]
  found_genes <- intersect(all_markers, rownames(mat))
  
  if (length(found_genes) > 0) {
    # Calculate mean expression across all samples for each marker
    means <- rowMeans(mat[found_genes, , drop=FALSE])
    
    df <- data.frame(
      CellType = ct,
      Gene = names(means),
      MeanExpression = means,
      stringsAsFactors = FALSE
    )
    df_list[[length(df_list) + 1]] <- df
  }
}

if(length(df_list) == 0) {
  stop("None of the marker genes were found in the imputed matrices.")
}

df_qc <- do.call(rbind, df_list)

# Annotate expected expression in CD8 cells
df_qc$Type <- factor(
  ifelse(df_qc$Gene %in% pos_markers, "Positive Control (T-cell)", "Negative Control (Myeloid/Monocyte)"),
  levels = c("Positive Control (T-cell)", "Negative Control (Myeloid/Monocyte)")
)

# Identify key compartments based on typical CIBERSORTx naming conventions
focus_cts <- grep("CD8|Neutrophil|Monocyte", unique(df_qc$CellType), ignore.case = TRUE, value = TRUE)
# If none found via grep, just pick top 3 by alphabetical to avoid empty plots
if (length(focus_cts) == 0) {
  focus_cts <- head(sort(unique(df_qc$CellType)), 3)
}

df_qc_focus <- df_qc[df_qc$CellType %in% focus_cts, ]

cat(sprintf("Plotting markers across compartments: %s\n", paste(focus_cts, collapse=", ")))

# Sort genes for plotting
df_qc_focus$Gene <- factor(df_qc_focus$Gene, levels = all_markers)

# Plot
p <- ggplot(df_qc_focus, aes(x = CellType, y = MeanExpression, fill = CellType)) +
  geom_bar(stat = "identity", position = "dodge", color="black", width=0.7) +
  facet_wrap(~ Gene, scales = "free_y", ncol = 4) +
  theme_bw() +
  scale_fill_brewer(palette = "Set2") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    strip.background = element_rect(fill="lightgrey"),
    strip.text = element_text(face="bold"),
    legend.position = "none"
  ) +
  labs(title = "TCA Imputation Quality Control: Lineage Markers",
       subtitle = "Validation of compartment-specific signal unmixing",
       y = "Mean Imputed Expression",
       x = "Imputed Compartment")

dir.create("results/figures/qc", showWarnings = FALSE, recursive = TRUE)
out_pdf <- "results/figures/qc/TCA_imputation_marker_QC.pdf"
ggsave(out_pdf, p, width = 12, height = 6)

cat("Successfully saved QC plot to:", out_pdf, "\n")
