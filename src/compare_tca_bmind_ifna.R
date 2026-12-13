#!/usr/bin/env Rscript
# src/compare_tca_bmind_ifna.R
# This script runs BOTH TCA and bMIND on the exact same IFNA paired samples,
# calculates the CD8 CYT and Exhaustion scores, and compares them 
# to prove cross-algorithm robustness.

suppressPackageStartupMessages({
  library(TCA)
  library(MIND)
  library(GSVA)
  library(dplyr)
  library(ggplot2)
})

cat("=== Step 1: Loading IFNA Data ===\n")
bulk_log2 <- "results/tables/IFNA_paired_bulk_expression_log2.txt"
bulk_linear <- "results/tables/IFNA_paired_bulk_expression.txt" # We will use the log2 file for both since bMIND needs log2 and TCA can take log2 or linear (though we originally gave TCA log2 in the recovery script)
frac_file <- "results/tables/CIBERSORTx_IFNA_paired_bulk_expression_linear.csv"

bulk_mat <- as.matrix(read.table(bulk_log2, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE))
frac_raw <- read.csv(frac_file, row.names = 1, check.names = FALSE)
if ("P-value" %in% colnames(frac_raw)) frac_raw <- frac_raw[, !colnames(frac_raw) %in% c("P-value", "Correlation", "RMSE")]

common_samples <- intersect(colnames(bulk_mat), rownames(frac_raw))
bulk_mat <- bulk_mat[, common_samples]
frac_mat <- as.matrix(frac_raw[common_samples, ])

# Clean up fraction columns (CIBERSORTx safe names)
colnames(frac_mat) <- make.names(colnames(frac_mat), unique = TRUE)

# Filter low abundance cell types
col_means <- colMeans(frac_mat)
keep_ct <- names(col_means[col_means >= 0.01])
critical_ct <- c("T.cells.CD8", "T.cells.CD4.memory.resting")
keep_ct <- unique(c(keep_ct, intersect(critical_ct, names(col_means))))
frac_mat <- frac_mat[, keep_ct, drop = FALSE]
frac_mat <- frac_mat / rowSums(frac_mat)

cat(sprintf("Aligned data: %d samples, %d genes, %d cell types.\n", ncol(bulk_mat), nrow(bulk_mat), ncol(frac_mat)))

cat("=== Step 2: Loading Signatures ===\n")
gmt_files <- c(
  "data/03_genesets/h.all.v6.2.symbols.gmt",
  "data/03_genesets/MPN_Robust_Exhaustion.gmt"
)

parse_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nchar(trimws(lines)) > 0]
  out <- list()
  for (line in lines) {
    parts <- strsplit(line, "\t")[[1]]
    if (length(parts) >= 3) {
      name  <- parts[1]
      genes <- parts[3:length(parts)]
      out[[name]] <- genes[nchar(trimws(genes)) > 0]
    }
  }
  out
}

all_genesets <- list()
for (path in gmt_files) if(file.exists(path)) all_genesets <- c(all_genesets, parse_gmt(path))
target_pathways <- c("HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS", "HALLMARK_IL2_STAT5_SIGNALING", "MPN_Robust_Exhaustion")
all_genesets <- all_genesets[names(all_genesets) %in% target_pathways]

# Subset genes for faster execution (we only need CYT and target pathway genes)
target_genes <- c("GZMA", "PRF1", unlist(all_genesets))
target_genes <- unique(intersect(target_genes, rownames(bulk_mat)))
bulk_mat_sub <- bulk_mat[target_genes, ]
cat(sprintf("Subsetting matrix to %d signature genes for fast execution.\n", nrow(bulk_mat_sub)))


cat("=== Step 3: Running bMIND on IFNA CD8s ===\n")
set.seed(42)
# Run fast bMIND on subset
bmind_res <- bMIND(
  bulk = bulk_mat_sub,
  frac = frac_mat,
  sample_id = 1:ncol(bulk_mat_sub),
  ncore = 1
)
dimnames(bmind_res$A) <- list(rownames(bulk_mat_sub), colnames(frac_mat), colnames(bulk_mat_sub))
bmind_cd8 <- bmind_res$A[, "T.cells.CD8", ]


cat("=== Step 4: Running TCA on IFNA CD8s ===\n")
set.seed(42)
tca.mdl <- tca(X = bulk_mat_sub, W = frac_mat, parallel = TRUE, max_iter = 3)
tensors <- tensor(X = bulk_mat_sub, tca.mdl = tca.mdl)
names(tensors) <- colnames(frac_mat)
tca_cd8 <- tensors[["T.cells.CD8"]]


cat("=== Step 5: Calculating Scores ===\n")
get_scores <- function(mat) {
  gs_filtered <- lapply(all_genesets, function(g) intersect(g, rownames(mat)))
  gs_filtered <- gs_filtered[sapply(gs_filtered, length) >= 5]
  scores <- gsva(ssgseaParam(exprData = mat, geneSets = gs_filtered), verbose=FALSE)
  if (all(c("GZMA", "PRF1") %in% rownames(mat))) {
    cyt <- colMeans(mat[c("GZMA", "PRF1"), , drop=FALSE])
    scores <- rbind(scores, "CYT_SCORE" = cyt)
  }
  return(as.data.frame(t(scores)))
}

scores_bmind <- get_scores(bmind_cd8)
scores_tca <- get_scores(tca_cd8)

# Merge
scores_bmind$Sample <- rownames(scores_bmind)
scores_tca$Sample <- rownames(scores_tca)

merged <- merge(scores_bmind, scores_tca, by="Sample", suffixes=c("_bMIND", "_TCA"))

# NEW: Save the raw extracted numbers so you have them for the manuscript
write.csv(merged, "results/tables/ifna_tca_vs_bmind_raw_scores.csv", row.names=FALSE)
cat("Raw extracted scores saved to: results/tables/ifna_tca_vs_bmind_raw_scores.csv\n")

cat("=== Step 6: Plotting Concordance ===\n")
out_dir <- "results/figures/ifna_recovery"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

plot_concordance <- function(feat) {
  x_col <- paste0(feat, "_TCA")
  y_col <- paste0(feat, "_bMIND")
  
  if (!x_col %in% colnames(merged) || !y_col %in% colnames(merged)) return(NULL)
  
  # Run cor.test to get p-value
  ctest <- cor.test(merged[[x_col]], merged[[y_col]], method="spearman", exact=FALSE)
  r <- ctest$estimate
  p_val <- ctest$p.value
  n_samples <- nrow(merged)
  
  # Print to console for the user
  cat(sprintf("%s: Spearman R = %.3f, p = %.2e (n = %d)\n", feat, r, p_val, n_samples))
  
  p <- ggplot(merged, aes_string(x=x_col, y=y_col)) +
    geom_point(alpha=0.6, color="#4575b4", size=2) +
    geom_smooth(method="lm", color="black", linetype="dashed", se=FALSE) +
    labs(title=sprintf("%s", feat),
         subtitle=sprintf("Spearman R = %.3f | p = %.2e | n = %d", r, p_val, n_samples),
         x="TCA Score", y="bMIND Score") +
    theme_minimal() +
    theme(title = element_text(size=9))
  return(p)
}

p1 <- plot_concordance("CYT_SCORE")
p2 <- plot_concordance("MPN_Robust_Exhaustion")
p3 <- plot_concordance("HALLMARK_OXIDATIVE_PHOSPHORYLATION")
p4 <- plot_concordance("HALLMARK_GLYCOLYSIS")
p5 <- plot_concordance("HALLMARK_IL2_STAT5_SIGNALING")

library(patchwork)
final_plot <- (p1 | p2 | p3) / (p4 | p5)
ggsave(file.path(out_dir, "Cross_Algorithm_Concordance.pdf"), final_plot, width=15, height=10)

cat("\n=== DONE ===\n")
cat("Concordance plot saved to: results/figures/ifna_recovery/Cross_Algorithm_Concordance.pdf\n")

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/compare_tca_bmind_ifna_sessionInfo.txt")
print(sessionInfo())
sink()
