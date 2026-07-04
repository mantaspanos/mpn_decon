#!/usr/bin/env Rscript

# run_gsva_exhaustion.R
# Runs GSVA on bulk microarray data using curated gene signatures
# to score T cell exhaustion and other immune programs per sample.
# This is more sensitive than CIBERSORTx for rare populations on microarray data.

suppressPackageStartupMessages({
  library(GSVA)
  library(limma)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

# ── Paths ──────────────────────────────────────────────────────────────────
BULK_FILE  <- "results/tables/MPN_bulk_linear_CIBERSORTx_input.txt"
GMT_FILES  <- c(
  "Exhaustion"  = "data/03_genesets/CD8_Tcell_exhaustion_sign.gmt",
  "Hallmarks"   = "data/03_genesets/h.all.v6.2.symbols.gmt",
  "Genesets"    = "data/03_genesets/genesets.gmt"
)
OUT_DIR    <- "results/figures/gsva"
OUT_TABLE  <- "results/tables/GSVA_scores.csv"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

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

cat("=== Step 1: Loading Bulk Expression ===\n")
bulk_raw <- read.table(BULK_FILE, header = TRUE, sep = "\t",
                       row.names = 1, check.names = FALSE)

# Log2-transform the linear RMA values (GSVA works on log scale)
expr_mat <- log2(as.matrix(bulk_raw) + 1)
cat(sprintf("Expression matrix: %d genes x %d samples\n", nrow(expr_mat), ncol(expr_mat)))

# Derive condition
sample_names <- colnames(expr_mat)
condition <- factor(ifelse(grepl("^Ctrl", sample_names), "Healthy", "ET/MPN"),
                    levels = c("Healthy", "ET/MPN"))
cat(sprintf("Conditions: %d Healthy, %d ET/MPN\n",
            sum(condition == "Healthy"), sum(condition == "ET/MPN")))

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

# Remove duplicates
all_genesets <- all_genesets[!duplicated(names(all_genesets))]
cat(sprintf("Total unique gene sets: %d\n", length(all_genesets)))

# Filter to gene sets with at least 5 genes present in bulk data
present_genes <- rownames(expr_mat)
all_genesets <- lapply(all_genesets, function(gs) intersect(gs, present_genes))
min_size <- 5
all_genesets <- all_genesets[sapply(all_genesets, length) >= min_size]
cat(sprintf("Gene sets after filtering (min %d genes present): %d\n",
            min_size, length(all_genesets)))

cat("\n=== Step 3: Running GSVA ===\n")
# Use kcdf="Gaussian" for microarray (log-normalized continuous data)
gsva_param <- gsvaParam(
  exprData = expr_mat,
  geneSets = all_genesets,
  kcdf = "Gaussian",       # Gaussian for microarray log-scale
  minSize = 5,
  maxSize = 500
)
gsva_scores <- gsva(gsva_param, verbose = FALSE)
cat(sprintf("GSVA scores: %d gene sets x %d samples\n",
            nrow(gsva_scores), ncol(gsva_scores)))

cat("\n=== Step 4: Differential GSVA — ET vs Healthy (limma) ===\n")
design <- model.matrix(~ condition)
fit <- lmFit(gsva_scores, design)
fit <- eBayes(fit)
results <- topTable(fit, coef = "conditionET/MPN", n = Inf, sort.by = "P")
results$GeneSet <- rownames(results)

write.csv(results, file.path(dirname(OUT_TABLE), "GSVA_differential_results.csv"),
          row.names = FALSE)
cat("Top 10 differentially enriched gene sets (ET/MPN vs Healthy):\n")
print(head(results[, c("GeneSet","logFC","AveExpr","t","P.Value","adj.P.Val")], 10))

# Save all scores
scores_df <- as.data.frame(t(gsva_scores))
scores_df$Sample <- rownames(scores_df)
scores_df$Condition <- as.character(condition)
write.csv(scores_df, OUT_TABLE, row.names = FALSE)

cat("\n=== Step 5: Focused Plot — Exhaustion Signature ===\n")
# Find exhaustion gene sets
exh_sets <- grep("exhaust|Exhaust|EXHAUST", rownames(gsva_scores), value = TRUE)
cat("Exhaustion gene sets found:\n"); print(exh_sets)

if (length(exh_sets) > 0) {
  plot_df <- data.frame(
    Sample    = sample_names,
    Condition = condition
  )
  for (gs in exh_sets) {
    plot_df[[make.names(gs)]] <- gsva_scores[gs, ]
  }
  
  plot_long <- plot_df %>%
    pivot_longer(cols = -c(Sample, Condition),
                 names_to = "GeneSet", values_to = "Score")
  
  p_exh <- ggplot(plot_long, aes(x = Condition, y = Score, fill = Condition)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
    geom_jitter(width = 0.1, alpha = 0.5, size = 1.5, color = "black") +
    scale_fill_manual(values = c("Healthy" = "#2E86AB", "ET/MPN" = "#E84855")) +
    facet_wrap(~ GeneSet, scales = "free_y") +
    labs(title = "CD8 T Cell Exhaustion Signature — GSVA Score",
         subtitle = "ET/MPN vs Healthy bulk microarray",
         x = NULL, y = "GSVA Enrichment Score") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none",
          strip.text = element_text(face = "bold", size = 9),
          plot.title = element_text(face = "bold", hjust = 0.5))
  
  ggsave(file.path(OUT_DIR, "exhaustion_gsva.pdf"), p_exh, width = 10, height = 6)
  
  # Wilcoxon test per exhaustion set
  cat("\nWilcoxon tests — Exhaustion sets (ET vs Healthy):\n")
  for (gs in exh_sets) {
    scores_et  <- gsva_scores[gs, condition == "ET/MPN"]
    scores_hlt <- gsva_scores[gs, condition == "Healthy"]
    wt <- wilcox.test(scores_et, scores_hlt)
    cat(sprintf("  %-55s p = %.4f  median_ET=%.3f  median_Healthy=%.3f\n",
                gs, wt$p.value,
                median(scores_et), median(scores_hlt)))
  }
}

cat("\n=== ALL DONE ===\n")
cat("Files written:\n")
cat("  results/tables/GSVA_scores.csv\n")
cat("  results/tables/GSVA_differential_results.csv\n")
cat("  results/figures/gsva/exhaustion_gsva.pdf\n")
