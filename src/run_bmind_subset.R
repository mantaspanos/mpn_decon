#!/usr/bin/env Rscript

# src/run_bmind_subset.R
# Runs bMIND specifically on a targeted subset of genes (CYT, Exhaustion, Glycolysis, OxPhos)
# to dramatically speed up execution while validating the core biological hypothesis.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# Ensure bMIND is installed
if (!requireNamespace("MIND", quietly = TRUE)) {
  stop("Package 'MIND' (bMIND) is not installed. Please install it first.")
}
library(MIND)

cat("=== Loading Data ===\n")
BULK_FILE <- "results/tables/MPN_bulk_log2_RMA.txt"
FRAC_FILE <- "results/tables/CIBERSORTx_results/LM22_ref.csv"

if (!file.exists(BULK_FILE) || !file.exists(FRAC_FILE)) {
  stop("Missing bulk or fraction files. Check Phase 2 output.")
}

bulk_mat <- as.matrix(read.table(BULK_FILE, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE))
frac_raw <- read.csv(FRAC_FILE, row.names = 1, check.names = FALSE)
frac_cols_to_drop <- c("P-value", "Correlation", "RMSE")
frac_raw <- frac_raw[, !colnames(frac_raw) %in% frac_cols_to_drop]

common_samples <- intersect(colnames(bulk_mat), rownames(frac_raw))
bulk_mat <- bulk_mat[, common_samples]
frac_mat <- as.matrix(frac_raw[common_samples, ])

colnames(frac_mat) <- make.names(colnames(frac_mat), unique = TRUE)

# Filter low abundance cell types (similar to TCA logic) to stabilize inversion
col_means <- colMeans(frac_mat)
keep_ct <- names(col_means[col_means >= 0.01])
critical_ct <- c("T.cells.CD8", "T.cells.CD4.memory.resting")
keep_ct <- unique(c(keep_ct, intersect(critical_ct, names(col_means))))
frac_mat <- frac_mat[, keep_ct, drop=FALSE]
frac_mat <- frac_mat / rowSums(frac_mat)

cat(sprintf("Aligned data: %d samples and %d cell types.\n", nrow(frac_mat), ncol(frac_mat)))

cat("\n=== Loading Signatures to Subset Genes ===\n")
gmt_files <- c(
  "data/03_genesets/h.all.v6.2.symbols.gmt",
  "data/03_genesets/MPN_Robust_Exhaustion.gmt"
)

# Start with CYT Score genes
target_genes <- c("GZMA", "PRF1") 

for (path in gmt_files) {
  if (file.exists(path)) {
    lines <- readLines(path, warn=FALSE)
    for (line in lines) {
      # Target the specific pathways we care about
      if (grepl("GLYCOLYSIS|OXIDATIVE_PHOSPHORYLATION|IL2_STAT5|Exhaustion", line, ignore.case=TRUE)) {
        genes <- strsplit(line, "\t")[[1]][-(1:2)]
        target_genes <- c(target_genes, genes[nchar(trimws(genes)) > 0])
      }
    }
  }
}

target_genes <- unique(target_genes)
target_genes <- intersect(target_genes, rownames(bulk_mat))

cat(sprintf("Subsetting from %d total genes down to %d target signature genes...\n", nrow(bulk_mat), length(target_genes)))
bulk_mat_sub <- bulk_mat[target_genes, ]

cat("\n=== Running bMIND on Subset ===\n")
# Set explicit seed for reproducible MCMC estimation
set.seed(42)
# Run bMIND strictly on the reduced gene set.
# We use the uppercase bMIND() function which matches our main pipeline,
# and explicitly provide the sample_id to prevent subscript errors.
# We set ncore=1 to prevent parallel execution bugs.

bmind_res <- bMIND(
  bulk = bulk_mat_sub,
  frac = frac_mat,
  sample_id = 1:ncol(bulk_mat_sub),
  ncore = 1
)

if (!is.null(bmind_res) && !is.null(bmind_res$A)) {
  dimnames(bmind_res$A) <- list(
    rownames(bulk_mat_sub),
    colnames(frac_mat),
    colnames(bulk_mat_sub)
  )
}

cat("\n=== Saving Results ===\n")
dir.create("results/tables/bmind_subset", showWarnings = FALSE, recursive = TRUE)
out_file <- "results/tables/bmind_subset/bMIND_subset_expression.rds"
saveRDS(bmind_res, out_file)

cat("Successfully saved bMIND subset results to:", out_file, "\n")

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/run_bmind_subset_sessionInfo.txt")
cat("Script: src/run_bmind_subset.R\nSeed: 42\n\n")
print(sessionInfo())
sink()
