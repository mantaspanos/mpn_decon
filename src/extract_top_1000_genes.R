################################################################################
# extract_top_1000_genes.R
#
# Purpose: Build the CIBERSORTx High-Resolution Gene Subset file (≤1000 genes).
#
# Strategy (in priority order):
#   1. Extract all genes from every .gmt file in data/03_genesets/
#   2. Extract gene symbols from the LM22.txt signature matrix (column 1)
#   3. Extract genes from infl_genes.txt (one gene per line, no header)
#   4. Union all of the above → "wishlist" genes
#   5. Filter wishlist to only genes actually present in the bulk matrix
#   6. Calculate the top 1000 most variable genes in the bulk matrix
#   7. Start the final list with the wishlist genes (priority)
#   8. Fill the remaining slots (up to 1000) with the most variable genes
#      not already in the wishlist
#   9. Write the final list as a single-column, no-header text file
#
# Output: results/tables/gene_subset_1000.txt
#
# Author: Panagiotis Mantas
# Date: 2026-06-28
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(matrixStats)
  library(tibble)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
GENESET_DIR  <- "data/03_genesets"
BULK_FILE    <- "results/tables/MPN_bulk_linear_CIBERSORTx_input.txt"
LM22_FILE    <- file.path(GENESET_DIR, "LM22.txt")
INFL_FILE    <- file.path(GENESET_DIR, "infl_genes.txt")
OUTPUT_FILE  <- "results/tables/gene_subset_1000.txt"
MAX_GENES    <- 1000L

# ── Step 1: Parse all .gmt files in the genesets directory ────────────────────
cat("=== Step 1: Parsing .gmt files ===\n")

gmt_files <- list.files(GENESET_DIR, pattern = "\\.gmt$", full.names = TRUE)
cat(sprintf("  Found %d .gmt files:\n", length(gmt_files)))

gmt_genes <- character(0)
for (f in gmt_files) {
  lines <- readLines(f)
  for (line in lines) {
    # GMT format: PathwayName \t URL/description \t gene1 \t gene2 ...
    fields <- strsplit(line, "\t")[[1]]
    if (length(fields) > 2) {
      # Fields 3 onwards are gene symbols (skip name and description)
      genes_in_path <- trimws(fields[3:length(fields)])
      genes_in_path <- genes_in_path[genes_in_path != ""]
      gmt_genes     <- c(gmt_genes, genes_in_path)
    }
  }
  cat(sprintf("  Parsed: %s\n", basename(f)))
}

gmt_genes <- unique(gmt_genes)
cat(sprintf("  → %d unique genes from .gmt files\n\n", length(gmt_genes)))


# ── Step 2: Extract gene symbols from LM22.txt (column 1 = "Gene symbol") ────
cat("=== Step 2: Parsing LM22.txt ===\n")

lm22 <- read.table(LM22_FILE, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE)
lm22_genes <- unique(trimws(lm22[["Gene symbol"]]))
lm22_genes <- lm22_genes[lm22_genes != "" & !is.na(lm22_genes)]
cat(sprintf("  → %d unique genes from LM22.txt\n\n", length(lm22_genes)))


# ── Step 3: Parse infl_genes.txt (one gene per line, no header) ───────────────
cat("=== Step 3: Parsing infl_genes.txt ===\n")

infl_genes <- readLines(INFL_FILE)
infl_genes <- unique(trimws(infl_genes))
infl_genes <- infl_genes[infl_genes != "" & !is.na(infl_genes)]
cat(sprintf("  → %d unique genes from infl_genes.txt\n\n", length(infl_genes)))


# ── Step 4: Union all genes into the wishlist ──────────────────────────────────
cat("=== Step 4: Building wishlist ===\n")

wishlist_raw <- unique(c(gmt_genes, lm22_genes, infl_genes))
cat(sprintf("  Total unique wishlist genes (before filtering to bulk): %d\n\n",
            length(wishlist_raw)))


# ── Step 5: Load bulk matrix and filter wishlist ───────────────────────────────
cat("=== Step 5: Loading bulk matrix and filtering wishlist ===\n")

bulk <- read.table(BULK_FILE, header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE)
bulk_genes <- bulk$GeneSymbol
cat(sprintf("  Bulk matrix contains %d genes across %d samples\n",
            length(bulk_genes), ncol(bulk) - 1))

# Keep only wishlist genes that actually appear in the bulk matrix
wishlist_present <- wishlist_raw[wishlist_raw %in% bulk_genes]
wishlist_absent  <- wishlist_raw[!wishlist_raw %in% bulk_genes]

cat(sprintf("  Wishlist genes present in bulk:  %d\n", length(wishlist_present)))
cat(sprintf("  Wishlist genes absent from bulk: %d (not on this microarray platform)\n\n",
            length(wishlist_absent)))


# ── Step 6: Calculate per-gene variance in the bulk matrix ────────────────────
cat("=== Step 6: Calculating gene variance ===\n")

expr_matrix <- as.matrix(bulk[, -1])  # drop GeneSymbol column
rownames(expr_matrix) <- bulk_genes

gene_vars <- rowVars(expr_matrix)
var_df <- data.frame(GeneSymbol = bulk_genes, Variance = gene_vars,
                     stringsAsFactors = FALSE) %>%
  arrange(desc(Variance))

cat(sprintf("  Top 5 most variable genes:\n"))
print(head(var_df, 5))
cat("\n")


# ── Step 7 & 8: Build final list (wishlist first, then fill with top variable) ─
cat("=== Steps 7-8: Building final 1000-gene list ===\n")

# Start with all wishlist genes present in bulk (these are GUARANTEED to be included)
wishlist_final <- wishlist_present

if (length(wishlist_final) >= MAX_GENES) {
  # More wishlist genes than the limit: keep the most variable ones among the wishlist
  cat(sprintf("  WARNING: Wishlist (%d genes) exceeds limit of %d. Keeping most variable from wishlist.\n",
              length(wishlist_final), MAX_GENES))
  wishlist_vars <- var_df %>% filter(GeneSymbol %in% wishlist_final)
  final_genes   <- wishlist_vars$GeneSymbol[1:MAX_GENES]
} else {
  # How many slots remain after reserving all wishlist genes?
  fill_count     <- MAX_GENES - length(wishlist_final)
  cat(sprintf("  Wishlist genes included:    %d\n", length(wishlist_final)))
  cat(sprintf("  Slots to fill from top-var: %d\n", fill_count))

  # Fill remaining slots with top-variable genes NOT already in the wishlist
  top_var_fill  <- var_df %>%
    filter(!GeneSymbol %in% wishlist_final) %>%
    slice_head(n = fill_count) %>%
    pull(GeneSymbol)

  final_genes   <- c(wishlist_final, top_var_fill)
}

cat(sprintf("\n  Final gene subset size: %d\n\n", length(final_genes)))


# ── Step 9: Write output ───────────────────────────────────────────────────────
cat("=== Step 9: Writing output file ===\n")

# CIBERSORTx Gene Subset file format: single column, one gene per line, NO header
write.table(
  x         = final_genes,
  file      = OUTPUT_FILE,
  row.names = FALSE,
  col.names = FALSE,
  quote     = FALSE
)

cat(sprintf("  Written to: %s\n", OUTPUT_FILE))


# ── Summary report ─────────────────────────────────────────────────────────────
cat("\n======= SUMMARY =======\n")
cat(sprintf("  Genes from .gmt files:       %d\n", length(gmt_genes)))
cat(sprintf("  Genes from LM22.txt:         %d\n", length(lm22_genes)))
cat(sprintf("  Genes from infl_genes.txt:   %d\n", length(infl_genes)))
cat(sprintf("  Total wishlist (unique):      %d\n", length(wishlist_raw)))
cat(sprintf("  Wishlist present in bulk:     %d\n", length(wishlist_present)))
cat(sprintf("  Top-variable fill-in genes:  %d\n", length(final_genes) - length(wishlist_present)))
cat(sprintf("  ─────────────────────────────\n"))
cat(sprintf("  FINAL GENE SUBSET COUNT:     %d\n", length(final_genes)))
cat(sprintf("  Output file: %s\n", OUTPUT_FILE))
cat("=======================\n")
