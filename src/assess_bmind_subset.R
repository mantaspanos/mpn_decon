#!/usr/bin/env Rscript

# src/assess_bmind_subset.R
# Diagnostic script to evaluate the output tensor from the bMIND subset run

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

res_file <- "results/tables/bmind_subset/bMIND_subset_expression.rds"

if (!file.exists(res_file)) {
  stop("Cannot find bMIND subset results at: ", res_file)
}

cat("=== Loading bMIND Subset Results ===\n")
res <- readRDS(res_file)

cat("Keys in object:", paste(names(res), collapse=", "), "\n\n")

if (!is.null(res$A)) {
  dims <- dim(res$A)
  cat(sprintf("=== Tensor A (Expression) Dimensions ===\n"))
  cat(sprintf("Genes: %d\n", dims[1]))
  cat(sprintf("Cell Types: %d\n", dims[2]))
  cat(sprintf("Samples: %d\n", dims[3]))
  
  cat("\nCell Types included:\n")
  print(dimnames(res$A)[[2]])
  
  na_count <- sum(is.na(res$A))
  cat("\nNumber of NA values in Tensor A:", na_count, "\n")
  
  # Basic sanity check: look at a known Exhaustion/CYT gene in CD8 T cells
  target_gene <- "GZMA"
  target_ct <- "T.cells.CD8"
  
  if (target_gene %in% dimnames(res$A)[[1]] && target_ct %in% dimnames(res$A)[[2]]) {
    expr_vals <- res$A[target_gene, target_ct, ]
    cat(sprintf("\n=== Distribution of %s in %s ===\n", target_gene, target_ct))
    print(summary(expr_vals))
  }
  
  # Same for Exhaustion signature gene if available
  target_gene2 <- "PDCD1"
  if (target_gene2 %in% dimnames(res$A)[[1]] && target_ct %in% dimnames(res$A)[[2]]) {
    expr_vals2 <- res$A[target_gene2, target_ct, ]
    cat(sprintf("\n=== Distribution of %s in %s ===\n", target_gene2, target_ct))
    print(summary(expr_vals2))
  }
  
} else {
  cat("Tensor $A not found in the results! bMIND may have failed.\n")
}
