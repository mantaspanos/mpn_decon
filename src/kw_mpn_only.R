#!/usr/bin/env Rscript
# src/kw_mpn_only.R
#
# Reruns the Kruskal-Wallis test for all bMIND CD8 pathway scores across
# ET/PV/PMF only (excluding batch-confounded Healthy controls).
# This produces the correct intra-MPN p-values for Section 3.

suppressPackageStartupMessages({
  library(dplyr)
  library(GSVA)
})

cat("=== MPN-Only Kruskal-Wallis (CD8 bMIND) ===\n\n")

bmind_res <- readRDS("results/tables/bmind_subset/bMIND_subset_expression.rds")
cd8_mat <- bmind_res$A[, "T.cells.CD8", ]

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
hallmarks <- parse_gmt("data/03_genesets/h.all.v6.2.symbols.gmt")

genesets <- list(
  MPN_Robust_Exhaustion = intersect(exh_genes, rownames(cd8_mat)),
  OXIDATIVE_PHOSPHORYLATION = intersect(hallmarks[["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]], rownames(cd8_mat)),
  GLYCOLYSIS = intersect(hallmarks[["HALLMARK_GLYCOLYSIS"]], rownames(cd8_mat)),
  CYT_Score = intersect(c("GZMA", "PRF1"), rownames(cd8_mat))
)
genesets <- genesets[sapply(genesets, length) > 0]

cat("Running ssGSEA...\n")
scores_mat <- gsva(gsvaParam(cd8_mat, genesets, kcdf = "Gaussian"), verbose = FALSE)
scores_df <- as.data.frame(t(scores_mat))
scores_df$Sample <- rownames(scores_df)
scores_df <- scores_df %>%
  mutate(Subtype = case_when(
    grepl("^Ctrl", Sample) ~ "Healthy",
    grepl("^ET",   Sample) ~ "ET",
    grepl("^PV",   Sample) ~ "PV",
    grepl("^PMF",  Sample) ~ "PMF",
    TRUE ~ "Unknown"
  )) %>%
  filter(Subtype != "Healthy")

scores_df$Subtype <- factor(scores_df$Subtype, levels = c("ET", "PV", "PMF"))

cat(sprintf("\nMPN samples: %d (ET=%d, PV=%d, PMF=%d)\n\n",
    nrow(scores_df),
    sum(scores_df$Subtype == "ET"),
    sum(scores_df$Subtype == "PV"),
    sum(scores_df$Subtype == "PMF")))

features <- setdiff(colnames(scores_df), c("Sample", "Subtype"))
kw_results <- data.frame(Feature = character(), KW_chi2 = numeric(),
                          KW_p = numeric(), stringsAsFactors = FALSE)

for (feat in features) {
  kt <- kruskal.test(scores_df[[feat]] ~ scores_df$Subtype)
  cat(sprintf("  %s: KW chi2 = %.2f, p = %.4e\n", feat, kt$statistic, kt$p.value))
  kw_results <- rbind(kw_results, data.frame(
    Feature = feat, KW_chi2 = round(kt$statistic, 2), KW_p = kt$p.value
  ))
}

kw_results$FDR <- p.adjust(kw_results$KW_p, method = "BH")
cat("\n=== With FDR correction ===\n")
print(kw_results)

write.csv(kw_results, "results/tables/bmind_cd8_analysis/kw_mpn_only.csv", row.names = FALSE)
cat("\nSaved to: results/tables/bmind_cd8_analysis/kw_mpn_only.csv\n")
cat("=== DONE ===\n")
