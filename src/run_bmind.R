#!/usr/bin/env Rscript

# run_bmind.R
# Runs bMIND (Bayesian estimation of MINd) for:
#   1. Cell-type-specific (CTS) expression reconstruction via bMIND()
#   2. CTS differential expression (CTS-DE) via bmind_de()
#
# Inputs:
#   results/tables/MPN_bulk_log2_RMA.txt          - log2 RMA bulk expression (genes x samples)
#   results/tables/CIBERSORTx_results/LM22_ref.csv - CIBERSORTx LM22 cell fractions
#   results/tables/MPN_bulk_sample_metadata.txt    - Sample metadata (Disease, Cohort)
#
# Key design decisions:
#   - Uses LM22 proportions (22 immune cell types): more cell types → richer CTS expression
#   - log2 RMA values are passed directly (bMIND expects continuous, log-scale)
#   - Cohort (batch) included as a bulk-level covariate to control cross-study variation
#   - Disease subtype (ET, PV, PMF vs Healthy) is the primary phenotype of interest
#   - np = TRUE (non-informative prior) is used for the main DE test to avoid bias
#
# Outputs:
#   results/tables/bMIND_CTS_expression.rds        - CTS expression array (genes x samples x cell types)
#   results/tables/bMIND_CTS_de_results.rds        - Full CTS-DE result object
#   results/tables/bMIND_top_de_<celltype>.csv     - Top DE genes per cell type
#
# Run from project root:
#   Rscript src/run_bmind.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
})

# ── Check bMIND is available ───────────────────────────────────────────────
if (!requireNamespace("MIND", quietly = TRUE)) {
  stop(paste(
    "Package 'MIND' (bMIND) is not installed.",
    "Install with: devtools::install_github('randel/MIND')",
    "Or from CRAN: install.packages('MIND')",
    sep = "\n"
  ))
}
library(MIND)

# ── Paths ──────────────────────────────────────────────────────────────────
BULK_FILE  <- "results/tables/MPN_bulk_log2_RMA.txt"
FRAC_FILE  <- "results/tables/CIBERSORTx_results/LM22_ref.csv"
META_FILE  <- "results/tables/MPN_bulk_sample_metadata.txt"
OUT_DIR    <- "results/tables"
FIG_DIR    <- "results/figures/bmind"

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ── 1. Load Bulk Expression Matrix ─────────────────────────────────────────
cat("\n=== Step 1: Loading Bulk Expression ===\n")
bulk_raw <- read.table(BULK_FILE, header = TRUE, sep = "\t",
                       row.names = 1, check.names = FALSE)

# bMIND requires: genes x samples matrix (rows = genes, cols = samples)
bulk_mat <- as.matrix(bulk_raw)
cat(sprintf("Bulk matrix: %d genes x %d samples\n", nrow(bulk_mat), ncol(bulk_mat)))
cat(sprintf("Value range: [%.2f, %.2f] (log2 RMA, as expected by bMIND)\n",
            min(bulk_mat), max(bulk_mat)))

# ── 2. Load CIBERSORTx Cell Fractions ──────────────────────────────────────
cat("\n=== Step 2: Loading Cell Fractions (LM22) ===\n")
frac_raw <- read.csv(FRAC_FILE, row.names = 1, check.names = FALSE)

# Remove non-fraction columns (CIBERSORTx adds P-value, Correlation, RMSE)
frac_cols_to_drop <- c("P-value", "Correlation", "RMSE")
frac_raw <- frac_raw[, !colnames(frac_raw) %in% frac_cols_to_drop]

cat(sprintf("Raw fractions: %d samples x %d cell types\n",
            nrow(frac_raw), ncol(frac_raw)))
cat("Cell types:", paste(colnames(frac_raw), collapse = ", "), "\n")

# ── 3. Align Samples Between Bulk and Fractions ────────────────────────────
cat("\n=== Step 3: Aligning Samples ===\n")
common_samples <- intersect(colnames(bulk_mat), rownames(frac_raw))
cat(sprintf("Common samples: %d (bulk has %d, fractions have %d)\n",
            length(common_samples), ncol(bulk_mat), nrow(frac_raw)))

bulk_mat  <- bulk_mat[, common_samples]
frac_raw  <- frac_raw[common_samples, ]

# bMIND requires frac as: samples x cell types numeric matrix
frac_mat <- as.matrix(frac_raw)

# CRITICAL: sanitize column names — bMIND uses them as R variable names internally.
# Characters like spaces, hyphens, parentheses will cause "object 'Tregs' not found" errors.
orig_ct_names <- colnames(frac_mat)
safe_ct_names <- make.names(orig_ct_names, unique = TRUE)
colnames(frac_mat) <- safe_ct_names

# Build a lookup table for human-readable display later
ct_name_map <- setNames(orig_ct_names, safe_ct_names)
cat("Cell type name mapping (original -> safe):\n")
for (i in seq_along(safe_ct_names)) {
  if (orig_ct_names[i] != safe_ct_names[i])
    cat(sprintf("  '%s' -> '%s'\n", orig_ct_names[i], safe_ct_names[i]))
}

# Filter to cell types with sufficient signal (mean proportion >= 1%).
# Near-zero proportions cause numerical instability in bMIND's Bayesian solver.
col_means <- colMeans(frac_mat)
keep_ct   <- names(col_means[col_means >= 0.01])
cat(sprintf("\nKeeping %d / %d cell types (mean proportion >= 1%%):\n",
            length(keep_ct), ncol(frac_mat)))
print(round(sort(col_means[keep_ct], decreasing = TRUE), 4))
dropped <- setdiff(names(col_means), keep_ct)
if (length(dropped) > 0)
  cat("Dropped (< 1%):", paste(ct_name_map[dropped], collapse = ", "), "\n")
frac_mat <- frac_mat[, keep_ct, drop = FALSE]

# Re-normalise rows to sum to 1 after dropping cell types
frac_mat <- frac_mat / rowSums(frac_mat)

# ── 4. Load Metadata and Build Covariates ──────────────────────────────────
cat("\n=== Step 4: Building Covariates ===\n")
meta <- read.table(META_FILE, header = TRUE, sep = "\t", check.names = FALSE)
rownames(meta) <- meta$SampleID
meta <- meta[common_samples, ]

# Disease subtype → binary outcome (MPN vs Healthy)
meta$is_MPN <- as.integer(meta$Disease != "Control")

# Encode disease subtype as ordered factor
meta$subtype <- factor(dplyr::case_when(
  meta$Disease == "Control" ~ "Healthy",
  meta$Disease == "ET"      ~ "ET",
  meta$Disease == "PV"      ~ "PV",
  meta$Disease == "PMF"     ~ "PMF",
  TRUE ~ meta$Disease
), levels = c("Healthy", "ET", "PV", "PMF"))

# Encode cohort as numeric for batch covariate
meta$cohort_num <- as.integer(factor(meta$Cohort))

cat("Subtype distribution:\n")
print(table(meta$subtype))
cat("Cohort distribution:\n")
print(table(meta$Cohort))

# Covariates for bMIND:
# bmind_de() expects covariate as a data.frame; covariate_bulk is a column name string
covariate_df <- data.frame(
  cohort = as.integer(factor(meta$Cohort)),
  row.names = common_samples
)

# Primary phenotype variable: MPN (1) vs Healthy (0)
y <- meta$is_MPN

cat(sprintf("\nPhenotype: %d Healthy, %d MPN patients\n",
            sum(y == 0), sum(y == 1)))

# ── 5. Run bMIND CTS-DE (Bayesian Cell-Type-Specific DE) ──────────────────
# bmind_de() simultaneously:
#   (a) Estimates cell-type-specific expression via the bMIND Bayesian model
#   (b) Tests for differential expression in each cell type (y = MPN vs Healthy)
#   np = TRUE: non-informative prior (recommended when prior data is unavailable)
cat("\n=== Step 5: Running bMIND CTS-DE (MPN vs Healthy) ===\n")
cat("This may take several minutes (Bayesian model fitting per cell type)...\n")

set.seed(42)
t_start <- proc.time()
bmind_result <- tryCatch({
  bmind_de(
    bulk           = bulk_mat,       # genes x samples log2 matrix
    frac           = frac_mat,       # samples x cell types (sanitized, filtered)
    y              = y,              # primary phenotype (0/1 numeric vector)
    covariate      = covariate_df,   # data.frame: samples x covariates
    covariate_bulk = "cohort",       # column name string for bulk-level correction
    np             = TRUE,           # non-informative prior
    ncore          = max(1L, parallel::detectCores() - 2L)
  )
}, error = function(e) {
  cat("[ERROR] bmind_de() failed:", conditionMessage(e), "\n")
  cat("Skipping CTS-DE. Will still run bMIND() for CTS expression.\n")
  NULL
})
t_elapsed <- proc.time() - t_start
cat(sprintf("bMIND CTS-DE completed in %.1f seconds.\n", t_elapsed["elapsed"]))

# ── 6. Estimate CTS Expression (bMIND) ────────────────────────────────────
cat("\n=== Step 6: Estimating Cell-Type-Specific Expression (bMIND) ===\n")
# sample_id must be provided explicitly to avoid internal subscript errors
# Use column names of bulk matrix as unique sample identifiers
cts_result <- tryCatch({
  res <- bMIND(
    bulk      = bulk_mat,
    frac      = frac_mat,
    sample_id = 1:ncol(bulk_mat),
    ncore     = max(1L, parallel::detectCores() - 2L)
  )
  if (!is.null(res) && !is.null(res$A)) {
    dimnames(res$A) <- list(
      rownames(bulk_mat),
      colnames(frac_mat),
      colnames(bulk_mat)
    )
  }
  res
}, error = function(e) {
  cat("[ERROR] bMIND() failed:", conditionMessage(e), "\n")
  NULL
})

if (is.null(cts_result) || is.null(cts_result$A)) {
  cat("[ERROR] bMIND() returned NULL. Check inputs and MIND package version.\n")
  quit(status = 1)
}
cts_dims <- dim(cts_result$A)
cat(sprintf("CTS expression array: %d genes x %d samples x %d cell types\n",
            cts_dims[1], cts_dims[2], cts_dims[3]))

# Save CTS expression
cts_path <- file.path(OUT_DIR, "bMIND_CTS_expression.rds")
saveRDS(cts_result, cts_path)
cat("CTS expression object saved to:", cts_path, "\n")

# ── 7. Parse and Save CTS-DE Results ──────────────────────────────────────
if (!is.null(bmind_result)) {
  cat("\n=== Step 7: Saving CTS-DE Results ===\n")
  
  de_path <- file.path(OUT_DIR, "bMIND_CTS_de_results.rds")
  saveRDS(bmind_result, de_path)
  cat("Full CTS-DE object saved to:", de_path, "\n")
  
  # Extract top DE genes per cell type
  cell_types <- names(bmind_result)
  cat(sprintf("Cell types with DE results: %d\n", length(cell_types)))
  
  for (ct in cell_types) {
    ct_res <- bmind_result[[ct]]
    
    if (is.null(ct_res)) next
    
    # Convert to data frame; handle different bMIND output structures
    if (is.data.frame(ct_res)) {
      ct_df <- ct_res
    } else if (is.list(ct_res) && !is.null(ct_res$coef)) {
      ct_df <- as.data.frame(ct_res$coef)
    } else {
      ct_df <- tryCatch(as.data.frame(ct_res), error = function(e) NULL)
    }
    
    if (is.null(ct_df)) {
      cat(sprintf("  [WARN] Could not parse results for cell type: %s\n", ct))
      next
    }
    
    ct_df$Gene <- rownames(ct_df)
    
    # Sort by p-value if available
    if ("p.value" %in% colnames(ct_df)) {
      ct_df <- ct_df[order(ct_df$p.value), ]
    } else if ("pval" %in% colnames(ct_df)) {
      ct_df <- ct_df[order(ct_df$pval), ]
    }
    
    # Safe filename: strip special characters
    safe_ct <- gsub("[^A-Za-z0-9_]", "_", ct)
    out_path <- file.path(OUT_DIR, sprintf("bMIND_top_de_%s.csv", safe_ct))
    write.csv(ct_df, out_path, row.names = FALSE)
    
    # Print top 5
    cat(sprintf("\n--- Top 5 DE genes in [%s] (MPN vs Healthy) ---\n", ct))
    print(head(ct_df, 5))
  }
}

# ── 8. Quick Sanity Check: CTS Expression Heatmap ─────────────────────────
cat("\n=== Step 8: CTS Expression Sanity Check ===\n")

# For a subset of exhaustion genes, show mean CTS expression across cell types
exhaustion_genes <- c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "GZMB", "CD8A")
genes_present <- intersect(exhaustion_genes, dimnames(cts_result$A)[[1]])
cat("Exhaustion genes present in CTS expression:", paste(genes_present, collapse = ", "), "\n")

if (length(genes_present) > 0) {
  # genes x cell_types: mean across all MPN samples
  mpn_idx <- which(y == 1)
  hlt_idx <- which(y == 0)
  
  cat("\nMean CTS expression of exhaustion genes (MPN samples):\n")
  for (g in genes_present) {
    cts_vals <- cts_result$A[g, mpn_idx, ]
    cat(sprintf("  %s: %s\n", g,
                paste(sprintf("%s=%.2f", colnames(cts_vals), colMeans(cts_vals)), collapse = " | ")))
  }
}

cat("\n=== ALL DONE ===\n")
cat("Files written:\n")
cat("  results/tables/bMIND_CTS_expression.rds\n")
cat("  results/tables/bMIND_CTS_de_results.rds  (if bmind_de succeeded)\n")
cat("  results/tables/bMIND_top_de_<celltype>.csv  (one per cell type)\n")

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/run_bmind_sessionInfo.txt")
cat("Script: src/run_bmind.R\nSeed: 42\n\n")
print(sessionInfo())
sink()
