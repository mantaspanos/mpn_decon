#!/usr/bin/env Rscript
# src/high_vs_low_exhaustion_DE.R
#
# Stratifies MPN patients (n=162) into High vs Low CD8 Exhaustion groups
# and performs differential gene expression on the bMIND-imputed CD8 matrix.
# This identifies the specific genes driving the exhaustion/metabolic phenotype.

suppressPackageStartupMessages({
  library(dplyr)
  library(GSVA)
  library(ggplot2)
  library(ggrepel)
})

cat("=== High vs Low CD8 Exhaustion Differential Expression ===\n\n")

# 1. Load bMIND CD8 matrix
res_file <- "results/tables/bmind_subset/bMIND_subset_expression.rds"
bmind_res <- readRDS(res_file)
cd8_mat <- bmind_res$A[, "T.cells.CD8", ]

# 2. Exclude Healthy (batch-confounded)
is_mpn <- !grepl("^Ctrl", colnames(cd8_mat))
cd8_mat <- cd8_mat[, is_mpn]
cat(sprintf("Running DE on %d MPN samples across %d genes.\n", ncol(cd8_mat), nrow(cd8_mat)))

# 3. Calculate Exhaustion Scores
exh_gmt <- "data/03_genesets/MPN_Robust_Exhaustion.gmt"
lines <- readLines(exh_gmt, warn = FALSE)
exh_genes <- strsplit(lines[1], "\t")[[1]][-(1:2)]
exh_genes <- intersect(exh_genes, rownames(cd8_mat))

scores_mat <- gsva(gsvaParam(cd8_mat, list(Exhaustion = exh_genes), kcdf = "Gaussian"), verbose = FALSE)
scores <- as.numeric(scores_mat[1, ])

# 4. Stratify into High vs Low (Median split)
med_score <- median(scores)
strata <- ifelse(scores > med_score, "High", "Low")
cat(sprintf("Split: %d High Exhaustion, %d Low Exhaustion\n", sum(strata == "High"), sum(strata == "Low")))

# 5. Differential Expression (Wilcoxon test per gene)
cat("Running differential expression...\n")
de_results <- data.frame(
  Gene = rownames(cd8_mat),
  Log2FC = numeric(nrow(cd8_mat)),
  P_Value = numeric(nrow(cd8_mat)),
  stringsAsFactors = FALSE
)

idx_high <- which(strata == "High")
idx_low <- which(strata == "Low")

for (i in seq_len(nrow(cd8_mat))) {
  expr_high <- cd8_mat[i, idx_high]
  expr_low <- cd8_mat[i, idx_low]
  
  wt <- wilcox.test(expr_high, expr_low, exact = FALSE)
  lfc <- mean(expr_high) - mean(expr_low)
  
  de_results$Log2FC[i] <- lfc
  de_results$P_Value[i] <- wt$p.value
}

de_results$FDR <- p.adjust(de_results$P_Value, method = "BH")
de_results <- de_results %>% arrange(FDR)

# Define significant hits (FDR < 0.05)
de_results$Significant <- ifelse(de_results$FDR < 0.05, 
                                 ifelse(de_results$Log2FC > 0, "Up in High Exh", "Down in High Exh"), 
                                 "Not Sig")

cat(sprintf("\nFound %d significant DE genes (FDR < 0.05)\n", sum(de_results$FDR < 0.05)))
print(head(de_results, 15))

# 6. Save Table
out_dir <- "results/tables/bmind_cd8_analysis"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(de_results, file.path(out_dir, "high_vs_low_exhaustion_DE.csv"), row.names = FALSE)

# 7. Volcano Plot
p <- ggplot(de_results, aes(x = Log2FC, y = -log10(FDR), color = Significant)) +
  geom_point(alpha = 0.8, size = 1.5) +
  scale_color_manual(values = c("Down in High Exh" = "#2E86AB", "Not Sig" = "grey80", "Up in High Exh" = "#E84855")) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", alpha = 0.5) +
  geom_text_repel(data = head(de_results %>% filter(FDR < 0.05), 20), 
                  aes(label = Gene), size = 3, color = "black", max.overlaps = 20) +
  labs(title = "CD8 Differential Expression: High vs Low Exhaustion (bMIND)",
       x = "Log2 Fold Change (High - Low)", y = "-log10(FDR)") +
  theme_minimal() +
  theme(legend.position = "bottom")

dir.create("results/figures/mechanistic", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/mechanistic/High_vs_Low_Exhaustion_Volcano.pdf", p, width = 8, height = 7)

cat("\nOutputs saved to results/figures/mechanistic/ and results/tables/bmind_cd8_analysis/\n")
cat("=== DONE ===\n")
