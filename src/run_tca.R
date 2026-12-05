#!/usr/bin/env Rscript

# run_tca.R
# Runs TCA (Tensor Composition Analysis) on MPN bulk microarray data to impute
# cell-type-specific (CTS) expression matrices.
#
# Strategy (per methodological note):
#   - Impute PARENT compartments (e.g. T cells CD8, Monocytes, NK cells resting)
#     from the bulk signal, NOT sub-cluster labels like CD8_Exhausted.
#   - Once CTS matrices are estimated, run Exhaustion/Cytotoxicity ssGSEA
#     directly on the CD8 T-cell compartment.
#
# Inputs:
#   results/tables/MPN_bulk_log2_RMA.txt          - log2 RMA bulk expression (genes x samples)
#   results/tables/CIBERSORTx_results/LM22_ref.csv - CIBERSORTx LM22 cell fractions
#   results/tables/MPN_bulk_sample_metadata.txt    - Sample metadata (Disease, Cohort)
#   data/03_genesets/*.gmt                         - Exhaustion gene sets for CD8 scoring
#
# Outputs:
#   results/tables/TCA_CTS_expression.rds          - TCA model object (includes mu tensor)
#   results/tables/TCA_cd8_ssGSEA_scores.csv       - ssGSEA scores on imputed CD8 expression
#   results/figures/tca/                           - Diagnostic and result plots
#
# Run from project root:
#   Rscript src/run_tca.R

suppressPackageStartupMessages({
  library(TCA)
  library(GSVA)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

# ── Paths ──────────────────────────────────────────────────────────────────
BULK_FILE  <- "results/tables/MPN_bulk_log2_RMA.txt"
FRAC_FILE  <- "results/tables/CIBERSORTx_results/LM22_ref.csv"
META_FILE  <- "results/tables/MPN_bulk_sample_metadata.txt"
GMT_FILES  <- c(
  "Robust_Exhaustion" = "data/03_genesets/MPN_Robust_Exhaustion.gmt",
  "Exhaustion"        = "data/03_genesets/CD8_Tcell_exhaustion_sign.gmt",
  "Hallmarks"         = "data/03_genesets/h.all.v6.2.symbols.gmt",
  "Genesets"          = "data/03_genesets/genesets.gmt"
)
OUT_DIR    <- "results/tables"
FIG_DIR    <- "results/figures/tca"

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Helper: parse GMT ─────────────────────────────────────────────────────
parse_gmt <- function(path) {
  lines <- readLines(path)
  gs <- lapply(lines, function(l) {
    parts <- strsplit(l, "\t")[[1]]
    genes <- parts[3:length(parts)]
    genes[genes != ""]
  })
  names(gs) <- sapply(lines, function(l) strsplit(l, "\t")[[1]][1])
  gs[sapply(gs, length) > 0]
}

# ── Helper: run ssGSEA robustly across GSVA API versions ─────────────────
run_ssgsea <- function(expr_mat, genesets) {
  if (exists("ssgseaParam", where = asNamespace("GSVA"))) {
    param <- ssgseaParam(exprData = expr_mat, geneSets = genesets, normalize = TRUE)
    return(gsva(param, verbose = FALSE))
  } else {
    return(gsva(expr_mat, genesets, method = "ssgsea",
                ssgsea.norm = TRUE, kcdf = "Gaussian", verbose = FALSE))
  }
}

# ── 1. Load Bulk Expression ───────────────────────────────────────────────
cat("\n=== Step 1: Loading Bulk Expression ===\n")
bulk_raw <- read.table(BULK_FILE, header = TRUE, sep = "\t",
                       row.names = 1, check.names = FALSE)
bulk_mat <- as.matrix(bulk_raw)
cat(sprintf("Bulk matrix: %d genes x %d samples\n", nrow(bulk_mat), ncol(bulk_mat)))
cat(sprintf("Value range: [%.2f, %.2f] (log2 RMA)\n", min(bulk_mat), max(bulk_mat)))

# TCA expects X as m (features) x n (samples): already correct
X <- bulk_mat

# ── 2. Load & Process Cell Fractions ─────────────────────────────────────
cat("\n=== Step 2: Loading Cell Fractions (LM22) ===\n")
frac_raw <- read.csv(FRAC_FILE, row.names = 1, check.names = FALSE)
frac_raw <- frac_raw[, !colnames(frac_raw) %in% c("P-value", "Correlation", "RMSE")]

# Align samples
common_samples <- intersect(colnames(X), rownames(frac_raw))
cat(sprintf("Common samples: %d\n", length(common_samples)))
X        <- X[, common_samples]
frac_raw <- frac_raw[common_samples, ]
frac_mat <- as.matrix(frac_raw)

# Sanitize colnames: TCA uses them as variable names internally
orig_ct_names  <- colnames(frac_mat)
safe_ct_names  <- make.names(orig_ct_names, unique = TRUE)
colnames(frac_mat) <- safe_ct_names
ct_name_map <- setNames(orig_ct_names, safe_ct_names)

# Filter to cell types with mean proportion >= 1% (numerical stability)
col_means <- colMeans(frac_mat)
keep_ct   <- names(col_means[col_means >= 0.01])
dropped   <- setdiff(names(col_means), keep_ct)
cat(sprintf("Keeping %d / %d cell types (mean >= 1%%):\n", length(keep_ct), ncol(frac_mat)))
print(round(sort(col_means[keep_ct], decreasing = TRUE), 4))
if (length(dropped) > 0)
  cat("Dropped (< 1%):", paste(ct_name_map[dropped], collapse = ", "), "\n")
frac_mat <- frac_mat[, keep_ct, drop = FALSE]

# Re-normalise to sum to 1 after dropping cell types
frac_mat <- frac_mat / rowSums(frac_mat)

# TCA W matrix: n x k (samples x cell types)
W <- frac_mat
cat(sprintf("\nFinal W matrix: %d samples x %d cell types\n", nrow(W), ncol(W)))

# ── 3. Load Metadata ──────────────────────────────────────────────────────
cat("\n=== Step 3: Loading Metadata ===\n")
meta <- read.table(META_FILE, header = TRUE, sep = "\t", check.names = FALSE)
rownames(meta) <- meta$SampleID
meta <- meta[common_samples, ]

# Encode subtype
meta$subtype <- factor(dplyr::case_when(
  meta$Disease == "Control" ~ "Healthy",
  meta$Disease == "ET"      ~ "ET",
  meta$Disease == "PV"      ~ "PV",
  meta$Disease == "PMF"     ~ "PMF",
  TRUE ~ meta$Disease
), levels = c("Healthy", "ET", "PV", "PMF"))

# Cohort covariate for TCA (C2 = sample-level covariate applied to all cell types)
C2 <- matrix(as.integer(factor(meta$Cohort)), ncol = 1,
             dimnames = list(common_samples, "cohort"))

cat("Subtype distribution:\n")
print(table(meta$subtype))
cat("Cohort distribution:\n")
print(table(meta$Cohort))

# ── 4. Run TCA ────────────────────────────────────────────────────────────
# tca(X, W) estimates cell-type-specific expression.
#   X:  m x n matrix (genes x samples)
#   W:  n x k matrix (samples x cell types)
#   C2: n x p matrix of sample-level covariates (optional: cohort batch correction)
#   tca() returns model parameters including mu (m x k mean CTS expression)
#   tensor() uses the fitted model to produce individual CTS matrices (m x n per cell type)
cat("\n=== Step 4: Fitting TCA Model ===\n")
cat("This may take several minutes...\n")

set.seed(42)
t_start <- proc.time()
tca_mdl <- tryCatch({
  tca(
    X          = X,
    W          = W,
    C2         = C2,           # cohort correction at sample level
    parallel   = TRUE,
    num_cores  = max(1L, parallel::detectCores() - 2L),
    log_file   = file.path(FIG_DIR, "TCA.log"),
    verbose    = TRUE
  )
}, error = function(e) {
  cat("[ERROR] tca() failed:", conditionMessage(e), "\n")
  NULL
})
t_elapsed <- proc.time() - t_start
cat(sprintf("TCA model fitting completed in %.1f seconds.\n", t_elapsed["elapsed"]))

if (is.null(tca_mdl)) {
  cat("[FATAL] TCA model is NULL. Check inputs.\n")
  quit(status = 1)
}

# Save the full model object
tca_path <- file.path(OUT_DIR, "TCA_model.rds")
saveRDS(tca_mdl, tca_path)
cat("TCA model saved to:", tca_path, "\n")

# ── 5. Extract Cell-Type-Specific Expression Tensors ─────────────────────
cat("\n=== Step 5: Extracting CTS Expression Tensors ===\n")
cat("Running tensor() to impute per-sample CTS expression matrices...\n")
# tensor() returns a list of k matrices, each m x n (genes x samples)
cts_list <- tryCatch({
  TCA::tensor(
    X       = X,
    tca.mdl = tca_mdl,
    parallel  = TRUE,
    num_cores = max(1L, parallel::detectCores() - 2L),
    log_file  = file.path(FIG_DIR, "TCA_tensor.log"),
    verbose   = TRUE
  )
}, error = function(e) {
  cat("[ERROR] tensor() failed:", conditionMessage(e), "\n")
  NULL
})

if (!is.null(cts_list)) {
  # TCA::tensor() doesn't preserve cell type names; manually assign them from W
  names(cts_list) <- colnames(W)
  
  cat(sprintf("CTS tensors extracted: %d cell types\n", length(cts_list)))
  cat("Cell types:", paste(names(cts_list), collapse = ", "), "\n")
  
  # Verify dimensions
  first_ct <- cts_list[[1]]
  cat(sprintf("Dimensions per cell type: %d genes x %d samples\n",
              nrow(first_ct), ncol(first_ct)))
  
  cts_path <- file.path(OUT_DIR, "TCA_CTS_expression.rds")
  saveRDS(cts_list, cts_path)
  cat("CTS expression tensors saved to:", cts_path, "\n")
} else {
  cat("[WARN] tensor() returned NULL; skipping downstream ssGSEA.\n")
}

# ── 6. Load Gene Sets ─────────────────────────────────────────────────────
cat("\n=== Step 6: Loading Gene Sets ===\n")
all_genesets <- list()
for (nm in names(GMT_FILES)) {
  if (file.exists(GMT_FILES[[nm]])) {
    gs <- parse_gmt(GMT_FILES[[nm]])
    cat(sprintf("  Loaded %s: %d gene sets\n", nm, length(gs)))
    all_genesets <- c(all_genesets, gs)
  } else {
    cat(sprintf("  WARNING: %s not found, skipping\n", GMT_FILES[[nm]]))
  }
}
all_genesets <- all_genesets[!duplicated(names(all_genesets))]

# ── 7. ssGSEA on Imputed T-Cell Compartments (The Key Analysis) ─────────────
# Per methodological note: unmix the parent compartment first, THEN score exhaustion.
# This eliminates the rarity/noise problem of trying to detect exhaustion directly in bulk.

score_and_plot_compartment <- function(ct_key, compartment_label) {
  if (!is.null(cts_list) && !is.na(ct_key) && (ct_key %in% names(cts_list))) {
    mat <- cts_list[[ct_key]]
    cat(sprintf("\n=== ssGSEA on Imputed %s Compartment ===\n", compartment_label))
    cat(sprintf("Using compartment: '%s' (%d genes x %d samples)\n",
                ct_key, nrow(mat), ncol(mat)))
    
    # Filter to gene sets present in this matrix
    genes    <- rownames(mat)
    genesets <- lapply(all_genesets, function(g) intersect(g, genes))
    genesets <- genesets[sapply(genesets, length) >= 5]
    cat(sprintf("Gene sets with >= 5 genes in %s matrix: %d\n", compartment_label, length(genesets)))
    
    scores <- tryCatch(
      run_ssgsea(as.matrix(mat), genesets),
      error = function(e) { cat("[ERROR] ssGSEA failed:", conditionMessage(e), "\n"); NULL }
    )
    
    if (!is.null(scores)) {
      # Save scores
      scores_df           <- as.data.frame(t(scores))
      scores_df$Sample    <- rownames(scores_df)
      scores_df$Subtype   <- as.character(meta$subtype)
      safe_label          <- gsub("[^A-Za-z0-9_]", "_", compartment_label)
      scores_path <- file.path(OUT_DIR, sprintf("TCA_%s_ssGSEA_scores.csv", safe_label))
      write.csv(scores_df, scores_path, row.names = FALSE)
      cat(sprintf("%s ssGSEA scores saved to: %s\n", compartment_label, scores_path))
      
      # Wilcoxon test on exhaustion gene sets vs Healthy
      exh_sets   <- grep("exhaust|Exhaust|EXHAUST", rownames(scores), value = TRUE)
      subtype_vec <- meta$subtype
      
      if (length(exh_sets) > 0) {
        cat(sprintf("\n--- Wilcoxon tests: %s exhaustion score vs Healthy ---\n", compartment_label))
        
        # Collect all tests for FDR correction
        test_results <- list()
        for (gs in exh_sets) {
          hlt_scores <- scores[gs, subtype_vec == "Healthy"]
          for (sub in c("ET", "PV", "PMF")) {
            sub_scores <- scores[gs, subtype_vec == sub]
            if (length(sub_scores) > 0) {
              wt <- wilcox.test(sub_scores, hlt_scores, exact = FALSE)
              test_results[[paste(gs, sub, sep = "|")]] <- list(
                GeneSet = gs, Subtype = sub,
                p.value = wt$p.value,
                med_sub = median(sub_scores),
                med_hlt = median(hlt_scores)
              )
            }
          }
        }
        
        # Apply BH-FDR correction
        pvals <- sapply(test_results, function(x) x$p.value)
        qvals <- p.adjust(pvals, method = "BH")
        for (i in seq_along(test_results)) {
          test_results[[i]]$q.value <- qvals[i]
        }
        
        # Print results
        for (gs in exh_sets) {
          cat(sprintf("\n  Gene set: %s\n", gs))
          for (sub in c("ET", "PV", "PMF")) {
            key <- paste(gs, sub, sep = "|")
            if (key %in% names(test_results)) {
              res <- test_results[[key]]
              cat(sprintf("    %-5s vs Healthy: p = %.5f (FDR = %.5f)  |  median_%s=%.4f  median_Healthy=%.4f\n",
                          res$Subtype, res$p.value, res$q.value,
                          res$Subtype, res$med_sub, res$med_hlt))
            }
          }
        }
        
        # Boxplot of exhaustion scores
        plot_data <- lapply(exh_sets, function(gs) {
          data.frame(
            Score   = scores[gs, ],
            Subtype = subtype_vec,
            GeneSet = gs,
            stringsAsFactors = FALSE
          )
        })
        plot_df <- do.call(rbind, plot_data)
        plot_df$Subtype <- factor(plot_df$Subtype, levels = c("Healthy", "ET", "PV", "PMF"))
        
        p <- ggplot(plot_df, aes(x = Subtype, y = Score, fill = Subtype)) +
          geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
          geom_jitter(width = 0.1, alpha = 0.4, size = 1.2, color = "black") +
          scale_fill_manual(values = c("Healthy" = "#2E86AB", "ET" = "#F6AE2D",
                                       "PV" = "#F26419", "PMF" = "#E84855")) +
          facet_wrap(~GeneSet, scales = "free_y", ncol = 2) +
          labs(
            title    = sprintf("%s Exhaustion Scores (TCA-imputed)", compartment_label),
            subtitle = sprintf("ssGSEA applied to de-mixed %s parent compartment - MPN vs Healthy", compartment_label),
            x        = NULL, y = "ssGSEA score"
          ) +
          theme_minimal(base_size = 12) +
          theme(
            legend.position  = "none",
            strip.text       = element_text(face = "bold", size = 8),
            plot.title       = element_text(face = "bold", hjust = 0.5),
            plot.subtitle    = element_text(hjust = 0.5, color = "grey50"),
            panel.border     = element_rect(fill = NA, color = "grey80")
          )
        
        fig_path <- file.path(FIG_DIR, sprintf("%s_exhaustion_ssgsea_boxplot.pdf", tolower(safe_label)))
        ggsave(fig_path, p, width = 10, height = 6)
        cat(sprintf("\nBoxplot saved to: %s\n", fig_path))
      }
    }
  } else {
    cat(sprintf("[WARN] Could not find %s cell type in TCA output.\n", compartment_label))
  }
}

cat("\n=== Step 7: ssGSEA on Imputed T-Cell Compartments ===\n")
cat("(Strategy: score exhaustion on de-mixed parent compartments,\n")
cat(" not on bulk data where the signal is diluted)\n\n")

cd8_key <- grep("CD8|T.cells.CD8", names(cts_list), value = TRUE)[1]
cd4_mem_key <- grep("CD4\\.memory\\.resting", names(cts_list), value = TRUE)[1]

score_and_plot_compartment(cd8_key, "CD8")
score_and_plot_compartment(cd4_mem_key, "CD4_memory_resting")

# ── 8. Optional: CTS-regression with tcareg (MPN vs Healthy) ─────────────
cat("\n=== Step 8: TCA Regression (MPN vs Healthy) ===\n")
# tcareg expects y to be an n x 1 matrix with row names matching samples
y_vec <- as.integer(meta$Disease != "Control")
y_mat <- matrix(y_vec, ncol = 1, dimnames = list(rownames(meta), "MPN"))
cat(sprintf("Phenotype: %d Healthy, %d MPN\n", sum(y_vec == 0), sum(y_vec == 1)))

# Run tcareg on exhaustion gene sets if model fitted successfully
if (!is.null(tca_mdl) && !is.null(cd8_key) && !is.null(cts_list)) {
  cat("Running tcareg() for CTS-specific association with MPN phenotype...\n")
  
  # IMPORTANT: tcareg requires the FULL X matrix that was used for tca() fitting.
  # The internal model parameters (mu, sigma) are indexed by gene position,
  # so passing a gene subset causes "non-conformable arrays".
  cat(sprintf("Running tcareg on full X matrix: %d genes x %d samples\n",
              nrow(X), ncol(X)))
  cat("Using fast_mode=TRUE for speed (sort_results disabled)\n")
  
  reg_result <- tryCatch({
    tcareg(
      X            = X,           # MUST be the same X used for tca()
      tca.mdl      = tca_mdl,
      y            = y_mat,
      C3           = C2,          # cohort correction at the regression level
      test         = "marginal_conditional",
      fast_mode    = TRUE,        # much faster; required for large gene sets
      sort_results = FALSE,       # incompatible with fast_mode=TRUE
      parallel     = TRUE,
      num_cores    = max(1L, parallel::detectCores() - 2L),
      log_file     = file.path(FIG_DIR, "TCA_reg.log"),
      verbose      = TRUE
    )
  }, error = function(e) {
    cat("[ERROR] tcareg() failed:", conditionMessage(e), "\n")
    NULL
  })
  
  if (!is.null(reg_result)) {
    # tcareg returns a list with p-values per cell type
    # Each element: matrix of genes x tests (e.g. "marginal" column)
    # tcareg under fast_mode=TRUE returns a list of matrices (pvals, qvals, stats, beta, etc.)
    # where rows are genes and columns are cell types.
    if ("pvals" %in% names(reg_result)) {
      cell_types <- colnames(reg_result$pvals)
      for (ct in cell_types) {
        # Build a dataframe for this cell type combining the metrics
        ct_df <- data.frame(
          Gene  = rownames(reg_result$pvals),
          p.val = reg_result$pvals[, ct],
          q.val = reg_result$qvals[, ct],
          beta  = reg_result$beta[, ct],
          stat  = reg_result$stats[, ct],
          stringsAsFactors = FALSE
        )
        ct_df <- ct_df[order(ct_df$p.val), ]
        safe_ct <- gsub("[^A-Za-z0-9_]", "_", ct)
        out_path <- file.path(OUT_DIR, sprintf("TCA_reg_DE_%s.csv", safe_ct))
        write.csv(ct_df, out_path, row.names = FALSE)
      }
      cat("tcareg CTS-DE results saved (one file per cell type).\n")
      
      # Show top hits for CD8
      if (cd8_key %in% cell_types) {
        cat(sprintf("\n--- Top 10 MPN-associated genes in [%s] (tcareg) ---\n",
                    ct_name_map[cd8_key]))
        cd8_df <- data.frame(
          Gene  = rownames(reg_result$pvals),
          p.val = reg_result$pvals[, cd8_key],
          q.val = reg_result$qvals[, cd8_key]
        )
        cd8_df <- cd8_df[order(cd8_df$p.val), ]
        print(head(cd8_df, 10), row.names = FALSE)
      }
      
      # Show top hits for CD4 memory resting
      if (!is.null(cd4_mem_key) && (cd4_mem_key %in% cell_types)) {
        cat(sprintf("\n--- Top 10 MPN-associated genes in [%s] (tcareg) ---\n",
                    ct_name_map[cd4_mem_key]))
        cd4_df <- data.frame(
          Gene  = rownames(reg_result$pvals),
          p.val = reg_result$pvals[, cd4_mem_key],
          q.val = reg_result$qvals[, cd4_mem_key]
        )
        cd4_df <- cd4_df[order(cd4_df$p.val), ]
        print(head(cd4_df, 10), row.names = FALSE)
      }
    } else {
      cat("[WARN] Unexpected tcareg output format. Skipping DE export.\n")
    }
  }
}

cat("\n=== ALL DONE ===\n")
cat("Outputs:\n")
cat("  results/tables/TCA_model.rds               (fitted TCA model)\n")
cat("  results/tables/TCA_CTS_expression.rds      (per-cell-type expression tensors)\n")
cat("  results/tables/TCA_cd8_ssGSEA_scores.csv   (ssGSEA on imputed CD8 compartment)\n")
cat("  results/tables/TCA_reg_<celltype>.csv      (tcareg CTS-DE per cell type)\n")
cat("  results/figures/tca/cd8_exhaustion_ssgsea_boxplot.pdf\n")

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/run_tca_sessionInfo.txt")
cat("Script: src/run_tca.R\nSeed: 42\n\n")
print(sessionInfo())
sink()
