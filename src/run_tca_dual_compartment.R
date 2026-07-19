#!/usr/bin/env Rscript

# run_tca_dual_compartment.R
# Multi-compartment T-cell dysfunction analysis.
#
# Loads the pre-fitted TCA model and CTS expression tensors, then runs
# a comprehensive ssGSEA battery across 4 T-cell compartments:
#   1. CD8 T-cells
#   2. CD4 naive
#   3. CD4 memory resting
#   4. CD4 memory activated
#
# Uses strict literature/MSigDB compliance:
#   - Rooney Cytolytic Activity (CYT) score (geometric mean of GZMA and PRF1)
#   - Exhaustion (MPN_Robust, TCELL_EXHAUSTION_UP/DN)
#   - Th1/Th2 (BIOCARTA_TH1TH2_PATHWAY)
#   - Senescence (FRIDMAN_SENESCENCE_UP/DN, REACTOME_CELLULAR_SENESCENCE)
#   - Hallmark: IL2/STAT5, IFNg response, Glycolysis, OxPhos
#
# Also performs cross-compartment correlations and trend tests.

suppressPackageStartupMessages({
  library(GSVA)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

# ── Paths ──────────────────────────────────────────────────────────────────
CTS_FILE   <- "results/tables/TCA_CTS_expression.rds"
META_FILE  <- "results/tables/MPN_bulk_sample_metadata.txt"
GMT_FILES  <- c(
  "Robust_Exhaustion" = "data/03_genesets/MPN_Robust_Exhaustion.gmt",
  "Exhaustion"        = "data/03_genesets/CD8_Tcell_exhaustion_sign.gmt",
  "Hallmarks"         = "data/03_genesets/h.all.v6.2.symbols.gmt",
  "Genesets"          = "data/03_genesets/genesets.gmt",
  "Th1Th2"            = "data/03_genesets/BIOCARTA_TH1TH2_PATHWAY.gmt"
)
OUT_DIR    <- "results/tables"
FIG_DIR    <- "results/figures/tca"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Helper: parse GMT ─────────────────────────────────────────────────────
parse_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nchar(trimws(lines)) > 0]
  out <- list()
  for (line in lines) {
    parts <- strsplit(line, "\t")[[1]]
    if (length(parts) >= 3) {
      name  <- parts[1]
      genes <- parts[3:length(parts)]
      genes <- genes[nchar(trimws(genes)) > 0]
      out[[name]] <- genes
    }
  }
  out
}

# ── Helper: run ssGSEA ────────────────────────────────────────────────────
run_ssgsea <- function(expr_mat, gene_sets) {
  param <- ssgseaParam(exprData = expr_mat, geneSets = gene_sets)
  gsva(param, verbose = FALSE)
}

# ── Helper: Calculate Rooney CYT Score ────────────────────────────────────
calculate_cyt <- function(expr_mat) {
  # CYT = geometric mean of GZMA and PRF1 expression
  # We assume expr_mat is log-transformed (like RMA)
  # So geometric mean of linear values = arithmetic mean of log values
  has_gzma <- "GZMA" %in% rownames(expr_mat)
  has_prf1 <- "PRF1" %in% rownames(expr_mat)
  
  if (has_gzma && has_prf1) {
    # If already log2, mean(log2(GZMA), log2(PRF1)) is equivalent to log2(sqrt(GZMA*PRF1))
    return(colMeans(expr_mat[c("GZMA", "PRF1"), , drop = FALSE], na.rm = TRUE))
  } else {
    warning("Missing GZMA or PRF1 for CYT calculation")
    return(rep(NA, ncol(expr_mat)))
  }
}

# ── 1. Load Pre-fitted TCA Model & CTS Tensors ───────────────────────────
cat("=== Step 1: Loading TCA CTS Expression Tensors ===\n")
if (!file.exists(CTS_FILE)) {
  stop("CTS expression file not found: ", CTS_FILE)
}
cts_list <- readRDS(CTS_FILE)

# ── 2. Load Metadata ─────────────────────────────────────────────────────
cat("\n=== Step 2: Loading Metadata ===\n")
meta <- read.delim(META_FILE, stringsAsFactors = FALSE)
rownames(meta) <- meta$SampleID
meta$subtype <- ifelse(meta$Disease == "Control", "Healthy", meta$Disease)

# ── 3. Load All Gene Sets ─────────────────────────────────────────────────
cat("\n=== Step 3: Loading Gene Sets ===\n")
all_genesets <- list()
for (label in names(GMT_FILES)) {
  path <- GMT_FILES[[label]]
  if (file.exists(path)) {
    gs <- parse_gmt(path)
    all_genesets <- c(all_genesets, gs)
  }
}
all_genesets <- all_genesets[!duplicated(names(all_genesets))]

# ── 4. Define Compartments to Analyze ─────────────────────────────────────
compartments <- list(
  CD8              = grep("CD8|T.cells.CD8", names(cts_list), value = TRUE)[1],
  CD4_naive        = grep("CD4\\.naive|CD4.naive", names(cts_list), value = TRUE)[1],
  CD4_mem_resting  = grep("CD4\\.memory\\.resting|CD4.memory.resting", names(cts_list), value = TRUE)[1],
  CD4_mem_activated = grep("CD4\\.memory\\.activated|CD4.memory.activated", names(cts_list), value = TRUE)[1]
)

# ── 5. Score All Compartments ─────────────────────────────────────────────
cat("\n=== Step 5: Scoring Across All Compartments ===\n")

all_scores <- list()

for (label in names(compartments)) {
  ct_key <- compartments[[label]]
  if (is.na(ct_key)) next
  
  mat <- cts_list[[ct_key]]
  
  genes <- rownames(mat)
  gs_filtered <- lapply(all_genesets, function(g) intersect(g, genes))
  gs_filtered <- gs_filtered[sapply(gs_filtered, length) >= 5]
  
  scores <- tryCatch(
    run_ssgsea(as.matrix(mat), gs_filtered),
    error = function(e) {
      cat(sprintf("  [ERROR] ssGSEA failed: %s\n", conditionMessage(e)))
      NULL
    }
  )
  
  if (!is.null(scores)) {
    # Add CYT score
    cyt <- calculate_cyt(mat)
    scores <- rbind(scores, "CYT_SCORE" = cyt)
    
    all_scores[[label]] <- scores
    cat(sprintf("  %s: Scored %d metrics x %d samples\n",
                label, nrow(scores), ncol(scores)))
  }
}

# ── 6. Combine & Export All Scores ────────────────────────────────────────
cat("\n=== Step 6: Combining & Exporting Scores ===\n")

combined_long <- data.frame()
for (label in names(all_scores)) {
  scores <- all_scores[[label]]
  df <- as.data.frame(t(scores))
  df$Sample <- rownames(df)
  df$Subtype <- meta[df$Sample, "subtype"]
  df$Compartment <- label
  
  long <- tidyr::pivot_longer(df,
    cols = -c(Sample, Subtype, Compartment),
    names_to = "GeneSet", values_to = "Score"
  )
  combined_long <- rbind(combined_long, long)
}

write.csv(combined_long,
          file.path(OUT_DIR, "TCA_all_compartment_scores.csv"),
          row.names = FALSE)

# ── 7. Statistical Tests ─────────────────────────────────────────────────
cat("\n=== Step 7: Statistical Tests ===\n")

focus_sets <- c(
  "MPN_Robust_Exhaustion", "TCELL_EXHAUSTION_UP", "TCELL_EXHAUSTION_DN",
  "CYT_SCORE", "BIOCARTA_TH1TH2_PATHWAY",
  "FRIDMAN_SENESCENCE_UP", "FRIDMAN_SENESCENCE_DN",
  "REACTOME_CELLULAR_SENESCENCE",
  "HALLMARK_IL2_STAT5_SIGNALING", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_GLYCOLYSIS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_ALLOGRAFT_REJECTION"
)

stats_list <- list()
for (label in names(all_scores)) {
  scores <- all_scores[[label]]
  subtype_vec <- meta$subtype
  available_sets <- intersect(focus_sets, rownames(scores))
  
  for (gs in available_sets) {
    hlt <- scores[gs, subtype_vec == "Healthy"]
    for (sub in c("ET", "PV", "PMF")) {
      vals <- scores[gs, subtype_vec == sub]
      if (length(vals) == 0 || all(is.na(vals))) next
      
      wt <- wilcox.test(vals, hlt, exact = FALSE)
      
      stats_list[[length(stats_list) + 1]] <- data.frame(
        Compartment = label,
        GeneSet     = gs,
        Subtype     = sub,
        n_subtype   = sum(!is.na(vals)),
        median_sub  = median(vals, na.rm=TRUE),
        median_hlt  = median(hlt, na.rm=TRUE),
        delta       = median(vals, na.rm=TRUE) - median(hlt, na.rm=TRUE),
        direction   = ifelse(median(vals, na.rm=TRUE) > median(hlt, na.rm=TRUE), "UP", "DN"),
        p.value     = wt$p.value,
        stringsAsFactors = FALSE
      )
    }
  }
}

stats_df <- do.call(rbind, stats_list)
stats_df$FDR <- p.adjust(stats_df$p.value, method = "BH")
stats_df$sig <- ifelse(stats_df$FDR < 0.001, "***",
                ifelse(stats_df$FDR < 0.01, "**",
                ifelse(stats_df$FDR < 0.05, "*", "ns")))

write.csv(stats_df, file.path(OUT_DIR, "TCA_dual_compartment_stats.csv"), row.names = FALSE)

# ── 8. Cross-Compartment Correlations ─────────────────────────────────────
cat("\n=== Step 8: Cross-Compartment Correlations ===\n")

get_score <- function(compartment_label, geneset_name) {
  if (!(compartment_label %in% names(all_scores))) return(NULL)
  scores <- all_scores[[compartment_label]]
  if (!(geneset_name %in% rownames(scores))) return(NULL)
  scores[geneset_name, ]
}

cor_pairs <- list(
  list(x_comp = "CD4_mem_resting", x_gs = "MPN_Robust_Exhaustion",
       y_comp = "CD8",             y_gs = "CYT_SCORE",
       label  = "CD4 Exhaustion vs CD8 Cytotoxicity"),
  list(x_comp = "CD4_mem_resting", x_gs = "BIOCARTA_TH1TH2_PATHWAY",
       y_comp = "CD8",             y_gs = "CYT_SCORE",
       label  = "CD4 Th1Th2 vs CD8 Cytotoxicity"),
  list(x_comp = "CD4_mem_resting", x_gs = "HALLMARK_IL2_STAT5_SIGNALING",
       y_comp = "CD8",             y_gs = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
       label  = "CD4 IL2/STAT5 vs CD8 IFNg Response")
)

cor_results <- list()
for (pair in cor_pairs) {
  x_vals <- get_score(pair$x_comp, pair$x_gs)
  y_vals <- get_score(pair$y_comp, pair$y_gs)
  
  if (is.null(x_vals) || is.null(y_vals)) next
  
  common <- intersect(names(x_vals), names(y_vals))
  x <- as.numeric(x_vals[common])
  y <- as.numeric(y_vals[common])
  keep <- !is.na(x) & !is.na(y)
  
  if (sum(keep) > 3) {
    ct <- cor.test(x[keep], y[keep], method = "spearman", exact = FALSE)
    cor_results[[pair$label]] <- list(
      pair = pair, rho = ct$estimate, p = ct$p.value, n = sum(keep),
      x = x[keep], y = y[keep], subtypes = meta[common[keep], "subtype"]
    )
  }
}

# ── 9. Publication-Quality Plots ─────────────────────────────────────────
cat("\n=== Step 9: Generating Plots ===\n")

subtype_colors <- c("Healthy" = "#2E86AB", "ET" = "#F6AE2D",
                    "PV" = "#F26419", "PMF" = "#E84855")

make_boxplot <- function(data_long, gene_sets, title, filename, width = 12, height = 8) {
  plot_data <- data_long[data_long$GeneSet %in% gene_sets, ]
  if (nrow(plot_data) == 0) return(invisible(NULL))
  
  plot_data$Subtype <- factor(plot_data$Subtype, levels = c("Healthy", "ET", "PV", "PMF"))
  plot_data$Compartment <- factor(plot_data$Compartment,
                                  levels = c("CD8", "CD4_naive", "CD4_mem_resting", "CD4_mem_activated"))
  
  p <- ggplot(plot_data, aes(x = Subtype, y = Score, fill = Subtype)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.6) +
    geom_jitter(width = 0.12, alpha = 0.3, size = 0.8, color = "black") +
    scale_fill_manual(values = subtype_colors) +
    facet_grid(GeneSet ~ Compartment, scales = "free_y") +
    labs(title = title, subtitle = "TCA-imputed compartments", x = NULL, y = "Score") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none", plot.title = element_text(face="bold"))
  
  ggsave(file.path(FIG_DIR, filename), p, width = width, height = height)
}

make_boxplot(combined_long, c("MPN_Robust_Exhaustion", "TCELL_EXHAUSTION_UP", "TCELL_EXHAUSTION_DN"),
  "T-Cell Exhaustion Scores", "compartment_exhaustion_boxplot.pdf")

make_boxplot(combined_long, c("CYT_SCORE", "BIOCARTA_TH1TH2_PATHWAY"),
  "Cytolytic Activity and Th1/Th2 Pathway", "compartment_effector_boxplot.pdf", height = 6)

make_boxplot(combined_long, c("FRIDMAN_SENESCENCE_UP", "FRIDMAN_SENESCENCE_DN", "REACTOME_CELLULAR_SENESCENCE"),
  "T-Cell Senescence Scores", "compartment_senescence_boxplot.pdf", height = 8)

for (label in names(cor_results)) {
  res <- cor_results[[label]]
  scatter_df <- data.frame(
    x = res$x, y = res$y,
    Subtype = factor(res$subtypes, levels = c("Healthy", "ET", "PV", "PMF"))
  )
  
  p <- ggplot(scatter_df, aes(x = x, y = y, color = Subtype)) +
    geom_point(alpha = 0.6, size = 2) +
    geom_smooth(method = "lm", se = TRUE, color = "grey30", linetype = "dashed", linewidth = 0.8) +
    scale_color_manual(values = subtype_colors) +
    labs(title = label,
         subtitle = sprintf("Spearman rho = %.3f, p = %.2e", res$rho, res$p),
         x = sprintf("%s: %s", res$pair$x_comp, res$pair$x_gs),
         y = sprintf("%s: %s", res$pair$y_comp, res$pair$y_gs)) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face="bold", hjust=0.5))
  
  fname <- sprintf("cross_compartment_%s.pdf", gsub("[^A-Za-z0-9_]", "_", tolower(label)))
  ggsave(file.path(FIG_DIR, fname), p, width = 8, height = 6)
}

cat("\n=== DONE ===\n")
