#!/usr/bin/env Rscript

# derive_exhaustion_signature.R
# Fetches the John Wherry exhaustion signatures from MSigDB.
# We bypass empirical extraction as trusting the validated MSigDB signature 
# is more rigorous and avoids circular logic from our empirical CD8 splits.

suppressPackageStartupMessages({
  library(msigdbr)
  library(dplyr)
})

cat("\n=== Fetching Canonical MSigDB Signatures (John Wherry) ===\n")
# Fetch all human genesets to be completely robust to msigdbr category/collection deprecations
mdf <- msigdbr(species = "Homo sapiens")

get_genes <- function(gs) {
  genes <- unique(mdf[mdf$gs_name == gs, ]$gene_symbol)
  return(genes)
}

wherry_9650  <- get_genes("GSE9650_EFFECTOR_VS_EXHAUSTED_CD8_TCELL_DN")
wherry_41867 <- get_genes("GSE41867_DAY15_EFFECTOR_VS_DAY30_EXHAUSTED_CD8_TCELL_DN")

# If GSE41867 returns 0, let's search for the exact name in MSigDB
if (length(wherry_41867) == 0) {
  cat("[DEBUG] GSE41867 returned 0 genes. Searching for correct name...\n")
  matches_41867 <- grep("GSE41867", unique(mdf$gs_name), value = TRUE, ignore.case = TRUE)
  if (length(matches_41867) > 0) {
    cat("Found matching name(s) for GSE41867:\n")
    print(matches_41867)
    # Try to grab the first match dynamically
    wherry_41867 <- get_genes(matches_41867[1])
  }
}

wherry_combined <- unique(c(wherry_9650, wherry_41867))


if (length(wherry_combined) == 0) {
  cat("[DEBUG] msigdbr table dimensions:", paste(dim(mdf), collapse = " x "), "\n")
  cat("[DEBUG] Columns in msigdbr table:", paste(colnames(mdf), collapse = ", "), "\n")
  cat("[DEBUG] Searching for matching gene set names in MSigDB...\n")
  matches <- grep("GSE9650|GSE41867|EXHAUSTED.*CD8", unique(mdf$gs_name), value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) {
    cat("Found potential gene set matches:\n")
    print(head(matches, 10))
  } else {
    cat("No matching gene sets found at all in the database.\n")
  }
  stop("Retrieved 0 genes from MSigDB. Check the debug output above.")
}

cat(sprintf("Retrieved %d genes from GSE9650 + %d from GSE41867 = %d total\n",
            length(wherry_9650), length(wherry_41867), length(wherry_combined)))


cat("\n=== Writing Final Validated GMT ===\n")
dir.create("data/03_genesets", showWarnings = FALSE, recursive = TRUE)
out_gmt <- "data/03_genesets/MPN_Robust_Exhaustion.gmt"

# Write as standard GMT format (Name \t Description \t Gene1 \t Gene2 ...)
writeLines(paste(c("MPN_Robust_Exhaustion", "Wherry_MSigDB", wherry_combined),
                 collapse = "\t"), out_gmt)
                 
cat("Successfully saved exhaustion signature to:", out_gmt, "\n")
