#!/usr/bin/env Rscript
# src/explore_ifna_rescue_possibilities.R
# Exhaustively tests all combinations of:
#   - Imputation methods (TCA linear fractions, TCA log fractions, bMIND, Bulk)
#   - Cell types (CD8, CD4, NK cells, Monocytes, Bulk)
#   - Exhaustion signatures (MPN_Robust_Exhaustion vs Wherry CD8_Tcell_exhaustion_sign)
#   - Statistical tests (Paired Wilcoxon vs Paired t-test)
# to see where the CYT rescue (p = 0.0038) and Wherry exhaustion (p = 0.187) originate.

suppressPackageStartupMessages({
  library(TCA)
  library(MIND)
  library(GSVA)
  library(dplyr)
  library(tidyr)
})

cat("=================================================================\n")
cat("=== EXHAUSTIVE EXPLORATION OF IFNA RECOVERY POSSIBILITIES ===\n")
cat("=================================================================\n\n")

# 1. Load Data
bulk_log2_file   <- "results/tables/IFNA_paired_bulk_expression_log2.txt"
frac_linear_file <- "results/tables/CIBERSORTx_IFNA_paired_bulk_expression_linear.csv"
frac_old_file    <- "results/tables/CIBERSORTx_IFNA_paired_bulk_expression.csv"
map_file         <- "results/tables/IFNA_patient_mapping.csv"

bulk_mat <- as.matrix(read.delim(bulk_log2_file, row.names = 1, check.names = FALSE))
map <- read.csv(map_file, stringsAsFactors = FALSE)

load_frac <- function(path) {
  f <- read.csv(path, row.names = 1, check.names = FALSE)
  f <- f[, !colnames(f) %in% c("P-value", "Correlation", "RMSE")]
  colnames(f) <- make.names(colnames(f), unique = TRUE)
  f
}

frac_linear <- load_frac(frac_linear_file)
frac_old    <- load_frac(frac_old_file)

# Align samples
common <- intersect(colnames(bulk_mat), rownames(frac_linear))
bulk_mat <- bulk_mat[, common]
frac_linear <- frac_linear[common, ]
frac_old <- frac_old[common, ]
map <- map[map$SampleName %in% common, ]

# 2. Load Gene Sets (including Wherry signature!)
parse_gmt <- function(path) {
  if (!file.exists(path)) return(list())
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

gsets <- list()
gsets <- c(gsets, parse_gmt("data/03_genesets/MPN_Robust_Exhaustion.gmt"))
gsets <- c(gsets, parse_gmt("data/03_genesets/CD8_Tcell_exhaustion_sign.gmt"))
gsets <- c(gsets, parse_gmt("data/03_genesets/h.all.v6.2.symbols.gmt"))

# Ensure CYT is defined
CYT_genes <- c("GZMA", "PRF1")

# Subset bulk matrix to target signature genes for lightning-fast execution
target_genes <- unique(c(CYT_genes, unlist(gsets)))
target_genes <- intersect(target_genes, rownames(bulk_mat))
cat(sprintf("Subsetting bulk matrix from %d total genes down to %d target signature genes for fast execution...\n", nrow(bulk_mat), length(target_genes)))
bulk_mat <- bulk_mat[target_genes, ]

# Helper to run paired test
run_paired_test <- function(mat, geneset_list, label) {
  results <- list()
  
  # 1. CYT score
  if (all(CYT_genes %in% rownames(mat))) {
    cyt_vals <- colMeans(mat[CYT_genes, , drop=FALSE])
    df <- map
    df$Score <- cyt_vals[df$SampleName]
    wide <- pivot_wider(df, id_cols = PatientCode, names_from = Timepoint, values_from = Score)
    wide <- na.omit(wide)
    if (nrow(wide) >= 5) {
      w_p <- wilcox.test(wide$`2`, wide$`1`, paired = TRUE)$p.value
      t_p <- t.test(wide$`2`, wide$`1`, paired = TRUE)$p.value
      results[[length(results) + 1]] <- data.frame(
        Label = label, Signature = "CYT_SCORE (GZMA+PRF1)", N = nrow(wide),
        Mean_Pre = mean(wide$`1`), Mean_Post = mean(wide$`2`),
        Wilcox_P = w_p, tTest_P = t_p
      )
    }
  }
  
  # 2. GMT Gene sets via ssGSEA
  available_genes <- rownames(mat)
  gs_filt <- lapply(geneset_list, function(g) intersect(g, available_genes))
  gs_filt <- gs_filt[sapply(gs_filt, length) >= 3]
  
  if (length(gs_filt) > 0) {
    scores <- gsva(ssgseaParam(exprData = mat, geneSets = gs_filt), verbose = FALSE)
    for (gs_name in rownames(scores)) {
      df <- map
      df$Score <- as.numeric(scores[gs_name, df$SampleName])
      wide <- pivot_wider(df, id_cols = PatientCode, names_from = Timepoint, values_from = Score)
      wide <- na.omit(wide)
      if (nrow(wide) >= 5) {
        w_p <- wilcox.test(wide$`2`, wide$`1`, paired = TRUE)$p.value
        t_p <- t.test(wide$`2`, wide$`1`, paired = TRUE)$p.value
        results[[length(results) + 1]] <- data.frame(
          Label = label, Signature = gs_name, N = nrow(wide),
          Mean_Pre = mean(wide$`1`), Mean_Post = mean(wide$`2`),
          Wilcox_P = w_p, tTest_P = t_p
        )
      }
    }
  }
  
  do.call(rbind, results)
}

all_results <- list()

# -----------------------------------------------------------------
# Scenario A: Bulk RNA (Whole Blood - No deconvolution)
# -----------------------------------------------------------------
cat("Testing Scenario A: Whole Bulk Expression (No Deconvolution)...\n")
res_bulk <- run_paired_test(bulk_mat, gsets, "Bulk_Whole_Blood")
all_results[[length(all_results) + 1]] <- res_bulk

# -----------------------------------------------------------------
# Scenario B: TCA Imputation (New Linear Fractions)
# -----------------------------------------------------------------
cat("Testing Scenario B: TCA with Linear Fractions (CD8 & NK & CD4)...\n")
keep_ct_lin <- names(colMeans(frac_linear)[colMeans(frac_linear) >= 0.01])
flin_norm <- frac_linear[, keep_ct_lin] / rowSums(frac_linear[, keep_ct_lin])
tca_lin <- tca(X = bulk_mat, W = as.matrix(flin_norm), parallel = TRUE, max_iter = 3)
tensors_lin <- tensor(X = bulk_mat, tca.mdl = tca_lin)
names(tensors_lin) <- colnames(flin_norm)

for (ct in names(tensors_lin)) {
  res_tca_lin <- run_paired_test(tensors_lin[[ct]], gsets, paste0("TCA_Linear_", ct))
  all_results[[length(all_results) + 1]] <- res_tca_lin
}

# -----------------------------------------------------------------
# Scenario C: TCA Imputation (Old Log2 Fractions)
# -----------------------------------------------------------------
cat("Testing Scenario C: TCA with Old Log2 Fractions...\n")
keep_ct_old <- names(colMeans(frac_old)[colMeans(frac_old) >= 0.01])
fold_norm <- frac_old[, keep_ct_old] / rowSums(frac_old[, keep_ct_old])
tca_old <- tca(X = bulk_mat, W = as.matrix(fold_norm), parallel = TRUE, max_iter = 3)
tensors_old <- tensor(X = bulk_mat, tca.mdl = tca_old)
names(tensors_old) <- colnames(fold_norm)

for (ct in names(tensors_old)) {
  res_tca_old <- run_paired_test(tensors_old[[ct]], gsets, paste0("TCA_OldLog_", ct))
  all_results[[length(all_results) + 1]] <- res_tca_old
}

# -----------------------------------------------------------------
# Scenario D: bMIND Imputation
# -----------------------------------------------------------------
cat("Testing Scenario D: bMIND Imputation...\n")
bmind_res <- bMIND(bulk = bulk_mat, frac = as.matrix(flin_norm), sample_id = 1:ncol(bulk_mat), ncore = 1)
dimnames(bmind_res$A) <- list(rownames(bulk_mat), colnames(flin_norm), colnames(bulk_mat))

for (ct in colnames(flin_norm)) {
  res_bmind <- run_paired_test(bmind_res$A[, ct, ], gsets, paste0("bMIND_", ct))
  all_results[[length(all_results) + 1]] <- res_bmind
}

# Combine all results
final_df <- do.call(rbind, all_results)

# Filter for significant or interesting hits (p < 0.05)
cat("\n=================================================================\n")
cat("=== ALL RESULTS (FILTERED FOR INTERESTING P-VALUES < 0.10) ===\n")
cat("=================================================================\n\n")

print(final_df %>% filter(Wilcox_P < 0.10 | tTest_P < 0.10) %>% arrange(Wilcox_P))

write.csv(final_df, "results/tables/IFNA_exhaustive_exploration_results.csv", row.names = FALSE)
cat("\nFull exhaustive table saved to: results/tables/IFNA_exhaustive_exploration_results.csv\n")
