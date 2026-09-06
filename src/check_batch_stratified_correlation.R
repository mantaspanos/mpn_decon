#!/usr/bin/env Rscript
# src/check_batch_stratified_correlation.R
#
# Purpose: Verify that the Exhaustion–OxPhos INVERSE correlation in CD8+ T-cells
#          (r = -0.56 from bMIND analysis) holds independently within each GEO
#          study batch (GSE26049, GSE61629, GSE57793).
#
# IMPORTANT: This uses the bMIND-imputed expression (bMIND_subset_expression.rds)
#            with ssGSEA scoring, NOT the TCA scores. These are different methods
#            and only bMIND produced the r = -0.56 result cited in the manuscript.
#
# Batch assignment is derived from sample name prefix:
#   _a_ prefix or ^Ctrl => GSE26049 (dt1)
#   _b_ prefix          => GSE61629 (dt2)
#   _c_ prefix          => GSE57793 (dt3)

suppressPackageStartupMessages({
  library(dplyr)
  library(GSVA)
})

cat("=== Batch-Stratified Exhaustion-OxPhos Correlation (bMIND) ===\n\n")

# ── 1. Load bMIND results ─────────────────────────────────────────────────────
res_file <- "results/tables/bmind_subset/bMIND_subset_expression.rds"
if (!file.exists(res_file)) stop("bMIND RDS not found: ", res_file)

bmind_res <- readRDS(res_file)
cd8_mat <- bmind_res$A[, "T.cells.CD8", ]
cat(sprintf("CD8 bMIND matrix: %d genes x %d samples\n", nrow(cd8_mat), ncol(cd8_mat)))

# ── 2. Load gene sets ─────────────────────────────────────────────────────────
parse_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  gs <- lapply(lines, function(l) {
    parts <- strsplit(l, "\t")[[1]]
    parts[3:length(parts)]
  })
  names(gs) <- sapply(lines, function(l) strsplit(l, "\t")[[1]][1])
  gs[sapply(gs, length) > 0]
}

exh_genes <- parse_gmt("data/03_genesets/MPN_Robust_Exhaustion.gmt")[["MPN_Robust_Exhaustion"]]
hallmarks  <- parse_gmt("data/03_genesets/h.all.v6.2.symbols.gmt")
ox_genes   <- hallmarks[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]]

genesets <- list(
  Exhaustion = intersect(exh_genes, rownames(cd8_mat)),
  OxPhos     = intersect(ox_genes,  rownames(cd8_mat))
)
cat(sprintf("Exhaustion genes in matrix: %d; OxPhos genes: %d\n",
    length(genesets$Exhaustion), length(genesets$OxPhos)))

# ── 3. Run ssGSEA ─────────────────────────────────────────────────────────────
cat("Running ssGSEA on bMIND CD8 matrix...\n")
scores_mat <- gsva(gsvaParam(cd8_mat, genesets, kcdf = "Gaussian"), verbose = FALSE)
scores_df  <- as.data.frame(t(scores_mat))
scores_df$Sample <- rownames(scores_df)

# ── 4. Assign batch and subtype from sample name ──────────────────────────────
scores_df <- scores_df %>%
  mutate(
    Subtype = case_when(
      grepl("^Ctrl", Sample) ~ "Healthy",
      grepl("^ET",   Sample) ~ "ET",
      grepl("^PV",   Sample) ~ "PV",
      grepl("^PMF",  Sample) ~ "PMF",
      TRUE ~ "Unknown"
    ),
    Batch = case_when(
      grepl("_a_", Sample) | grepl("^Ctrl", Sample) ~ "GSE26049 (dt1)",
      grepl("_b_", Sample)                           ~ "GSE61629 (dt2)",
      grepl("_c_", Sample)                           ~ "GSE57793 (dt3)",
      TRUE ~ "Unknown"
    )
  )

cat("\nFull sample × batch × subtype breakdown:\n")
print(table(scores_df$Batch, scores_df$Subtype))

# ── 5. Exclude Healthy (batch-confounded: all in GSE26049) ────────────────────
mpn_df <- scores_df %>% filter(Subtype != "Healthy")
cat(sprintf("\nMPN samples after excluding Healthy: %d\n", nrow(mpn_df)))

# ── 6. Pooled correlation (all MPN, all batches) ──────────────────────────────
pooled <- cor.test(mpn_df$Exhaustion, mpn_df$OxPhos, method = "spearman", exact = FALSE)
cat(sprintf("\nPooled MPN correlation (bMIND, all batches):\n  Spearman r = %.3f, p = %.3e, N = %d\n",
    pooled$estimate, pooled$p.value, nrow(mpn_df)))

# ── 7. Batch-stratified correlations ─────────────────────────────────────────
cat("\n=== Batch-Stratified Results ===\n")
batches <- sort(unique(mpn_df$Batch))
results <- lapply(batches, function(b) {
  sub <- mpn_df %>% filter(Batch == b)
  if (nrow(sub) < 5) { message("Skipping ", b, ": n=", nrow(sub)); return(NULL) }
  ct <- cor.test(sub$Exhaustion, sub$OxPhos, method = "spearman", exact = FALSE)
  data.frame(Batch = b, N = nrow(sub),
             Spearman_r = round(ct$estimate, 4),
             p_value    = ct$p.value,
             stringsAsFactors = FALSE)
})
results_df <- do.call(rbind, Filter(Negate(is.null), results))
print(results_df, row.names = FALSE)

# ── 8. Interpretation ─────────────────────────────────────────────────────────
cat("\nInterpretation:\n")
for (i in seq_len(nrow(results_df))) {
  r <- results_df$Spearman_r[i]; p <- results_df$p_value[i]
  dir <- if (r < -0.3) "INVERSE (expected)" else if (r < 0) "weak inverse" else "POSITIVE (unexpected)"
  sig <- if (p < 0.05) "p<0.05" else "ns"
  cat(sprintf("  %s: r=%.3f, %s — %s\n", results_df$Batch[i], r, sig, dir))
}

# ── 9. Save ───────────────────────────────────────────────────────────────────
out_file <- "results/tables/bmind_cd8_analysis/batch_stratified_correlation_bmind.csv"
write.csv(results_df, out_file, row.names = FALSE)
cat(sprintf("\nSaved to: %s\n", out_file))
cat("=== DONE ===\n")
