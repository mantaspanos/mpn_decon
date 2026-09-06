#!/usr/bin/env Rscript

# src/analyze_bmind_cd4_specificity.R
# Runs the identical bMIND analysis as analyze_bmind_cd8.R but on the CD4 compartment(s)
# to serve as a specificity control (testing whether the OxPhos/Exhaustion coupling
# is a generic T-cell effect or CD8-specific).
# Loops through all available CD4 subtypes (naive, memory resting, memory activated).

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
  library(GSVA)
})

cat("=== Loading Data ===\n")
res_file <- "results/tables/bmind_subset/bMIND_subset_expression.rds"
if (!file.exists(res_file)) stop("bMIND subset results not found.")

bmind_res <- readRDS(res_file)
if (is.null(bmind_res$A)) stop("Tensor A not found in bMIND results.")

# Identify all CD4 subsets in the bMIND tensor
cd4_types <- grep("CD4", dimnames(bmind_res$A)[[2]], value = TRUE)
if (length(cd4_types) == 0) stop("No CD4 subsets found in bMIND tensor.")
cat("Found CD4 subtypes:", paste(cd4_types, collapse = ", "), "\n")

out_dir_base <- "results/figures/bmind_cd4_specificity"
tables_dir_base <- "results/tables/bmind_cd4_specificity"

cat("\n=== Loading Signatures ===\n")
parse_gmt <- function(path) {
  lines <- readLines(path, warn=FALSE)
  gs <- lapply(lines, function(l) {
    parts <- strsplit(l, "\t")[[1]]
    genes <- parts[3:length(parts)]
    genes[genes != ""]
  })
  names(gs) <- sapply(lines, function(l) strsplit(l, "\t")[[1]][1])
  gs[sapply(gs, length) > 0]
}

exh_gmt <- "data/03_genesets/MPN_Robust_Exhaustion.gmt"
hallmark_gmt <- "data/03_genesets/h.all.v6.2.symbols.gmt"

genesets_base <- list()
if (file.exists(exh_gmt)) genesets_base <- c(genesets_base, parse_gmt(exh_gmt))
if (file.exists(hallmark_gmt)) {
  hm <- parse_gmt(hallmark_gmt)
  keep_hm <- c("HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "HALLMARK_GLYCOLYSIS")
  genesets_base <- c(genesets_base, hm[intersect(names(hm), keep_hm)])
}
genesets_base[["CYT_Score"]] <- c("GZMA", "PRF1")


for (cd4_ct in cd4_types) {
  cat(sprintf("\n\n#########################################################\n"))
  cat(sprintf("### Processing Compartment: %s \n", cd4_ct))
  cat(sprintf("#########################################################\n"))
  
  safe_name <- gsub("T\\.cells\\.", "", cd4_ct)
  out_dir <- file.path(out_dir_base, safe_name)
  tables_dir <- file.path(tables_dir_base, safe_name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(tables_dir, showWarnings = FALSE, recursive = TRUE)
  
  cd4_mat <- bmind_res$A[, cd4_ct, ]
  cat(sprintf("Extracted %s matrix: %d genes x %d samples\n", cd4_ct, nrow(cd4_mat), ncol(cd4_mat)))
  
  sample_names <- colnames(cd4_mat)
  get_subtype <- function(s) {
    if (grepl("^Ctrl", s)) return("Healthy")
    if (grepl("^ET", s)) return("ET")
    if (grepl("^PV", s)) return("PV")
    if (grepl("^PMF", s)) return("PMF")
    return("Other")
  }
  condition <- factor(sapply(sample_names, get_subtype), levels = c("Healthy", "ET", "PV", "PMF"))
  
  present_genes <- rownames(cd4_mat)
  genesets <- lapply(genesets_base, function(gs) intersect(gs, present_genes))
  genesets <- genesets[sapply(genesets, length) > 0]
  
  cat("Calculating Scores (GSVA)...\n")
  gsva_param <- gsvaParam(
    exprData = cd4_mat,
    geneSets = genesets,
    kcdf = "Gaussian"
  )
  scores_mat <- gsva(gsva_param, verbose = FALSE)
  
  scores_df <- as.data.frame(t(scores_mat))
  scores_df$Sample <- rownames(scores_df)
  scores_df$Condition <- condition
  colnames(scores_df) <- gsub("HALLMARK_", "", colnames(scores_df))
  
  features_to_plot <- setdiff(colnames(scores_df), c("Sample", "Condition"))
  
  cat("Subtype Differences (Kruskal-Wallis):\n")
  for (feat in features_to_plot) {
    kt <- kruskal.test(scores_df[[feat]] ~ scores_df$Condition)
    cat(sprintf("  %s -> Kruskal-Wallis p = %.5e\n", feat, kt$p.value))
  }
  
  cat("\nCorrelating Exhaustion vs Metabolism...\n")
  et_df <- scores_df %>% filter(Condition %in% c("ET", "PV", "PMF"))
  meta_feats <- intersect(features_to_plot, c("OXIDATIVE_PHOSPHORYLATION", "REACTIVE_OXYGEN_SPECIES_PATHWAY", "GLYCOLYSIS", "CYT_Score"))
  exh_feat <- intersect(features_to_plot, "MPN_Robust_Exhaustion")
  
  if (length(exh_feat) == 1 && length(meta_feats) > 0) {
    for (mf in meta_feats) {
      pooled_r <- cor(et_df[[exh_feat]], et_df[[mf]], method = "spearman")
      pooled_p <- cor.test(et_df[[exh_feat]], et_df[[mf]], method = "spearman", exact=FALSE)$p.value
      
      cat(sprintf("  %s vs Exhaustion: Pooled Spearman r = %.3f (p = %.3e)\n", mf, pooled_r, pooled_p))
      
      sub_cors <- et_df %>%
        group_by(Condition) %>%
        summarise(
          Spearman_r = cor(get(exh_feat), get(mf), method = "spearman"),
          p_value = cor.test(get(exh_feat), get(mf), method = "spearman", exact=FALSE)$p.value,
          N = n(), .groups = "drop"
        )
      write.csv(sub_cors, file.path(tables_dir, sprintf("correlation_%s.csv", mf)), row.names = FALSE)
    }
  }
}

cat("\n=== ALL DONE ===\n")
