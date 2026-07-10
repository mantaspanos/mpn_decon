#!/usr/bin/env Rscript

# run_enrichment_scoring.R
# Runs three enrichment scoring algorithms (GSVA, ssGSEA, singscore)
# on bulk microarray data using curated gene signatures (including the Wherry signature)
# and compares their results across clinical subtypes (Healthy, ET, PV, PMF).

suppressPackageStartupMessages({
  library(GSVA)
  library(limma)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

# Try loading singscore
has_singscore <- requireNamespace("singscore", quietly = TRUE)
if (has_singscore) {
  library(singscore)
  cat("singscore package detected and loaded.\n")
} else {
  cat("[WARN] 'singscore' package is not installed. singscore steps will be skipped.\n")
  cat("  Install with: mamba install -c conda-forge -c bioconda bioconductor-singscore\n")
}

# ── Paths ──────────────────────────────────────────────────────────────────
BULK_FILE  <- "results/tables/MPN_bulk_log2_RMA.txt"
GMT_FILES  <- c(
  "Robust_Exhaustion" = "data/03_genesets/MPN_Robust_Exhaustion.gmt",
  "Exhaustion"        = "data/03_genesets/CD8_Tcell_exhaustion_sign.gmt",
  "Hallmarks"         = "data/03_genesets/h.all.v6.2.symbols.gmt",
  "Genesets"          = "data/03_genesets/genesets.gmt"
)
OUT_DIR    <- "results/figures/gsva"
OUT_TABLE_DIR <- "results/tables"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Helper: parse GMT file ─────────────────────────────────────────────────
parse_gmt <- function(path) {
  lines <- readLines(path)
  gs <- lapply(lines, function(l) {
    parts <- strsplit(l, "\t")[[1]]
    genes <- parts[3:length(parts)]
    genes <- genes[genes != ""]
    genes
  })
  names(gs) <- sapply(lines, function(l) strsplit(l, "\t")[[1]][1])
  gs[sapply(gs, length) > 0]
}

# ── Helper: Robust GSVA/ssGSEA wrapper ─────────────────────────────────────
run_gsva_safe <- function(expr, genesets, method = "gsva") {
  if (exists("gsvaParam", where = asNamespace("GSVA"))) {
    # New GSVA S4 API (v1.50+)
    if (method == "gsva") {
      param <- gsvaParam(exprData = expr, geneSets = genesets, kcdf = "Gaussian", maxDiff = TRUE)
    } else if (method == "ssgsea") {
      # ssgsea.norm corresponds to normalize=TRUE in the new API
      param <- ssgseaParam(exprData = expr, geneSets = genesets, normalize = TRUE)
    } else {
      stop("Unsupported method for GSVA wrapper")
    }
    return(gsva(param, verbose = FALSE))
  } else {
    # Legacy GSVA API
    return(gsva(expr, genesets, method = method, kcdf = "Gaussian", mx.diff = TRUE, ssgsea.norm = TRUE, verbose = FALSE))
  }
}

# ── 1. Load Expression Data ────────────────────────────────────────────────
cat("\n=== Step 1: Loading Bulk Expression ===\n")
bulk_raw <- read.table(BULK_FILE, header = TRUE, sep = "\t",
                       row.names = 1, check.names = FALSE)
expr_mat <- as.matrix(bulk_raw)
cat(sprintf("Expression matrix: %d genes x %d samples\n", nrow(expr_mat), ncol(expr_mat)))
cat(sprintf("Value range: [%.2f, %.2f] (log2 RMA)\n", min(expr_mat), max(expr_mat)))

# Derive subtype groups (Healthy, ET, PV, PMF)
sample_names <- colnames(expr_mat)
subtype <- dplyr::case_when(
  grepl("^Ctrl", sample_names) ~ "Healthy",
  grepl("^ET",   sample_names) ~ "ET",
  grepl("^PV",   sample_names) ~ "PV",
  grepl("^PMF",  sample_names) ~ "PMF",
  TRUE ~ "Unknown"
)
subtype <- factor(subtype, levels = c("Healthy", "ET", "PV", "PMF"))
cat("Samples per group:\n")
print(table(subtype))

# ── 2. Load Gene Sets ──────────────────────────────────────────────────────
cat("\n=== Step 2: Loading Gene Sets ===\n")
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

# Remove duplicate gene sets
all_genesets <- all_genesets[!duplicated(names(all_genesets))]
cat(sprintf("Total unique gene sets: %d\n", length(all_genesets)))

# Filter to gene sets with at least 5 genes present in bulk data
present_genes <- rownames(expr_mat)
all_genesets <- lapply(all_genesets, function(gs) intersect(gs, present_genes))
min_size <- 5
all_genesets <- all_genesets[sapply(all_genesets, length) >= min_size]
cat(sprintf("Gene sets after filtering (min %d genes present): %d\n",
            min_size, length(all_genesets)))

# ── 3. Run Calculations ────────────────────────────────────────────────────
scoring_results <- list()

# 3a. GSVA
cat("\n=== Step 3a: Running GSVA ===\n")
scoring_results[["GSVA"]] <- run_gsva_safe(expr_mat, all_genesets, "gsva")
cat("GSVA complete.\n")

# 3b. ssGSEA
cat("\n=== Step 3b: Running ssGSEA ===\n")
scoring_results[["ssGSEA"]] <- run_gsva_safe(expr_mat, all_genesets, "ssgsea")
cat("ssGSEA complete.\n")

# 3c. singscore
if (has_singscore) {
  cat("\n=== Step 3c: Running singscore ===\n")
  # singscore expects ranked expression data
  ranked_data <- singscore::rankGenes(expr_mat)
  # multiScore accepts a list of gene sets
  sing_out <- singscore::multiScore(rankData = ranked_data, upSetColc = all_genesets,
                                   knownDirection = FALSE, centerScore = FALSE)

  # multiScore returns either:
  #   (a) a list with $Scores (data.frame, samples x genesets) when multiple sets
  #   (b) a plain data.frame (samples x genesets) in some versions
  if (is.list(sing_out) && !is.data.frame(sing_out)) {
    sing_mat <- sing_out$Scores
    if (is.null(sing_mat)) sing_mat <- sing_out$scores
    if (is.null(sing_mat)) sing_mat <- sing_out[[1]]
  } else {
    sing_mat <- sing_out
  }
  sing_mat <- as.matrix(sing_mat)

  # Orientation: we need genesets x samples (to match GSVA/ssGSEA format)
  # multiScore gives samples x genesets → transpose
  if (nrow(sing_mat) == ncol(expr_mat)) {
    sing_mat <- t(sing_mat)
  }
  if (ncol(sing_mat) != ncol(expr_mat)) {
    cat(sprintf("[WARN] singscore matrix has unexpected dims: %d x %d, expected genesets x %d.\n",
                nrow(sing_mat), ncol(sing_mat), ncol(expr_mat)))
  }

  scoring_results[["singscore"]] <- sing_mat
  cat("singscore complete.\n")
}

# ── 4. Differential Expression & Score Saving ──────────────────────────────
cat("\n=== Step 4: Subtype Differential Analysis (limma) ===\n")

design <- model.matrix(~ subtype)

for (method in names(scoring_results)) {
  scores <- scoring_results[[method]]
  
  # Run limma
  fit <- lmFit(scores, design)
  fit <- eBayes(fit)
  
  # Extract comparisons against Healthy
  res_et  <- topTable(fit, coef = "subtypeET", n = Inf, sort.by = "P")
  res_pv  <- topTable(fit, coef = "subtypePV", n = Inf, sort.by = "P")
  res_pmf <- topTable(fit, coef = "subtypePMF", n = Inf, sort.by = "P")
  
  res_et$GeneSet  <- rownames(res_et)
  res_pv$GeneSet  <- rownames(res_pv)
  res_pmf$GeneSet <- rownames(res_pmf)
  
  # Save differential tables
  write.csv(res_et,  file.path(OUT_TABLE_DIR, sprintf("diff_%s_ET_vs_Healthy.csv", method)),  row.names = FALSE)
  write.csv(res_pv,  file.path(OUT_TABLE_DIR, sprintf("diff_%s_PV_vs_Healthy.csv", method)),  row.names = FALSE)
  write.csv(res_pmf, file.path(OUT_TABLE_DIR, sprintf("diff_%s_PMF_vs_Healthy.csv", method)), row.names = FALSE)
  
  # Save raw scores matrix
  scores_df <- as.data.frame(t(scores))
  scores_df$Sample <- rownames(scores_df)
  scores_df$Subtype <- as.character(subtype)
  write.csv(scores_df, file.path(OUT_TABLE_DIR, sprintf("scores_%s.csv", method)), row.names = FALSE)
  
  cat(sprintf("\n--- Top 3 enriched gene sets in ET vs Healthy [%s] ---\n", method))
  print(head(res_et[, c("GeneSet","logFC","P.Value","adj.P.Val")], 3))
}

# ── 5. Comparative Visualization ───────────────────────────────────────────
cat("\n=== Step 5: Generating Comparative Plot ===\n")

# Find exhaustion gene sets
exh_sets <- grep("exhaust|Exhaust|EXHAUST", names(all_genesets), value = TRUE)
cat("Exhaustion gene sets found for visualization:\n"); print(exh_sets)

if (length(exh_sets) > 0) {
  plot_data_list <- list()
  
  for (method in names(scoring_results)) {
    scores <- scoring_results[[method]]
    
    # Extract only the exhaustion scores
    valid_sets <- intersect(exh_sets, rownames(scores))
    if (length(valid_sets) == 0) next
    
    method_df <- as.data.frame(t(scores[valid_sets, , drop = FALSE]))
    method_df$Sample <- rownames(method_df)
    method_df$Subtype <- subtype
    method_df$Method <- method
    
    method_long <- method_df %>%
      pivot_longer(cols = -c(Sample, Subtype, Method),
                   names_to = "GeneSet", values_to = "Score")
    
    plot_data_list[[method]] <- method_long
  }
  
  plot_long <- bind_rows(plot_data_list)
  
  # Make the comparative boxplot
  p_compare <- ggplot(plot_long, aes(x = Subtype, y = Score, fill = Subtype)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
    geom_jitter(width = 0.1, alpha = 0.3, size = 1, color = "black") +
    scale_fill_manual(values = c("Healthy" = "#2E86AB", "ET" = "#F6AE2D", "PV" = "#F26419", "PMF" = "#E84855")) +
    facet_grid(Method ~ GeneSet, scales = "free_y") +
    labs(title = "CD8 T-Cell Exhaustion Scoring Comparison",
         subtitle = "GSVA vs ssGSEA vs singscore across MPN subtypes",
         x = NULL, y = "Score") +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      strip.text = element_text(face = "bold", size = 8),
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.border = element_rect(fill = NA, color = "grey80")
    )
  
  ggsave(file.path(OUT_DIR, "exhaustion_comparison_methods.pdf"), p_compare, width = 12, height = 8)
  cat("Comparative boxplot saved to: results/figures/gsva/exhaustion_comparison_methods.pdf\n")
  
  # Wilcoxon tests comparisons
  cat("\nWilcoxon tests across methods (vs Healthy):\n")
  for (method in names(scoring_results)) {
    cat(sprintf("\n--- Method: %s ---\n", method))
    scores <- scoring_results[[method]]
    
    for (gs in intersect(exh_sets, rownames(scores))) {
      cat(sprintf("  Gene Set: %s\n", gs))
      scores_hlt <- scores[gs, subtype == "Healthy"]
      
      for (sub in c("ET", "PV", "PMF")) {
        scores_sub <- scores[gs, subtype == sub]
        if (length(scores_sub) > 0) {
          wt <- wilcox.test(scores_sub, scores_hlt)
          cat(sprintf("    %-5s vs Healthy: p = %.5f  |  median_%-3s=%.3f vs median_Healthy=%.3f\n",
                      sub, wt$p.value, sub, median(scores_sub), median(scores_hlt)))
        }
      }
    }
  }
}

cat("\n=== ALL DONE ===\n")
