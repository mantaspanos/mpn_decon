#!/usr/bin/env Rscript
# src/run_ifna_recovery_analysis.R
# This script performs TCA imputation and Paired Wilcoxon Signed-Rank tests
# on the IFNA-treated patient cohort.

suppressPackageStartupMessages({
  library(TCA)
  library(GSVA)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(ggpubr) # for paired line plots
})

cat("=== Step 1: Loading Data ===\n")
bulk_file <- "results/tables/IFNA_paired_bulk_expression_log2.txt"
frac_file <- "results/tables/CIBERSORTx_IFNA_paired_bulk_expression_linear.csv"
map_file  <- "results/tables/IFNA_patient_mapping.csv"

if (!file.exists(bulk_file) || !file.exists(frac_file)) {
  stop("Missing bulk or fraction files. Run CIBERSORTx first!")
}

bulk <- read.delim(bulk_file, row.names = 1, check.names=FALSE)
# CIBERSORTx fractions: remove standard CIBERSORTx columns
frac <- read.csv(frac_file, row.names = 1, check.names=FALSE)
if ("P-value" %in% colnames(frac)) frac <- frac[, !colnames(frac) %in% c("P-value", "Correlation", "RMSE")]

map <- read.csv(map_file, stringsAsFactors=FALSE)

# Ensure sample ordering matches
common_samples <- intersect(colnames(bulk), rownames(frac))
bulk <- bulk[, common_samples]
frac <- frac[common_samples, ]
map  <- map[map$SampleName %in% common_samples, ]

cat(sprintf("Loaded %d matched samples.\n", length(common_samples)))

cat("=== Step 2: Running TCA Imputation ===\n")
# Filter fractions to stable cell types (mean >= 1%) but strictly retain CD8 and CD4
col_means <- colMeans(frac)
keep_ct <- names(col_means[col_means >= 0.01])
critical_ct <- c("T cells CD8", "T cells CD4 memory resting")
keep_ct <- unique(c(keep_ct, intersect(critical_ct, names(col_means))))

frac <- frac[, keep_ct, drop = FALSE]
frac <- frac / rowSums(frac)

set.seed(42)
cat(sprintf("Running TCA with %d filtered cell types.\n", ncol(frac)))
tca.mdl <- tca(X = as.matrix(bulk), W = as.matrix(frac), parallel = TRUE, max_iter = 3)

cat("=== Step 3: Extracting CD8 and CD4 memory resting tensors ===\n")
tensors <- tensor(X = as.matrix(bulk), tca.mdl = tca.mdl)
names(tensors) <- colnames(frac)

compartment_keys <- list(
  CD8 = grep("CD8", names(tensors), value=TRUE)[1],
  CD4_mem_resting = grep("CD4\\.memory\\.resting|CD4 memory resting", names(tensors), value=TRUE)[1]
)

cat("=== Step 4: Loading Gene Sets ===\n")
gmt_files <- c(
  "data/03_genesets/h.all.v6.2.symbols.gmt",
  "data/03_genesets/BIOCARTA_TH1TH2_PATHWAY.gmt",
  "data/03_genesets/MPN_Robust_Exhaustion.gmt",
  "data/03_genesets/YAO_21_ISG_PANEL.gmt"
)

parse_gmt <- function(path) {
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

all_genesets <- list()
for (path in gmt_files) if(file.exists(path)) all_genesets <- c(all_genesets, parse_gmt(path))

cat("=== Step 5: Scoring (CYT & ssGSEA) ===\n")
all_scores <- list()

for (comp in names(compartment_keys)) {
  k <- compartment_keys[[comp]]
  if (is.na(k) || is.null(tensors[[k]])) {
    cat(sprintf("Skipping %s: not found in imputed tensors.\n", comp))
    next
  }
  
  mat <- tensors[[k]]
  
  # Filter gene sets to available genes
  genes <- rownames(mat)
  gs_filtered <- lapply(all_genesets, function(g) intersect(g, genes))
  gs_filtered <- gs_filtered[sapply(gs_filtered, length) >= 5]
  
  scores <- gsva(ssgseaParam(exprData = mat, geneSets = gs_filtered), verbose=FALSE)
  
  # Calculate CYT
  if (all(c("GZMA", "PRF1") %in% rownames(mat))) {
    cyt <- colMeans(mat[c("GZMA", "PRF1"), ])
    scores <- rbind(scores, "CYT_SCORE" = cyt)
  }
  
  all_scores[[comp]] <- scores
}

cat("=== Step 6: Paired Statistical Testing ===\n")
focus_sets <- c("CYT_SCORE", "HALLMARK_IL2_STAT5_SIGNALING", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS", "MPN_Robust_Exhaustion", "YAO_21_ISG_PANEL")

results_list <- list()
plot_data <- data.frame()

for (comp in names(all_scores)) {
  scores <- all_scores[[comp]]
  
  for (gs in intersect(focus_sets, rownames(scores))) {
    # Prepare paired data frame
    df <- map
    df$Score <- as.numeric(scores[gs, df$SampleName])
    
    # Pivot to wide for pairing
    wide <- pivot_wider(df, id_cols = PatientCode, names_from = Timepoint, values_from = Score)
    colnames(wide) <- c("PatientCode", "Pre", "Post")
    wide <- na.omit(wide)
    
    if (nrow(wide) > 5) {
      # Paired Wilcoxon Test
      wt <- wilcox.test(wide$Post, wide$Pre, paired = TRUE, exact = FALSE)
      med_pre <- median(wide$Pre)
      med_post <- median(wide$Post)
      
      results_list[[length(results_list) + 1]] <- data.frame(
        Compartment = comp,
        GeneSet = gs,
        N_Pairs = nrow(wide),
        Median_Pre = med_pre,
        Median_Post = med_post,
        Delta = med_post - med_pre,
        P_value = wt$p.value
      )
      
      # Add to plot data
      df$GeneSet <- gs
      df$Compartment <- comp
      df$TimepointLabel <- ifelse(df$Timepoint == 1, "Baseline", "IFN-alpha2")
      plot_data <- rbind(plot_data, df)
    }
  }
}

res_df <- do.call(rbind, results_list)
res_df$FDR <- p.adjust(res_df$P_value, method="BH")
write.csv(res_df, "results/tables/IFNA_paired_stats.csv", row.names=FALSE)
print(res_df)

cat("=== Step 7: Generating Paired Plots ===\n")
dir.create("results/figures/ifna_recovery", showWarnings = FALSE, recursive = TRUE)

write.csv(plot_data, "results/tables/IFNA_plot_data.csv", row.names = FALSE)
cat("Saved IFNA_plot_data.csv for figure generation.\n")

plot_data$TimepointLabel <- factor(plot_data$TimepointLabel, levels = c("Baseline", "IFN-alpha2"))

for (comp in unique(plot_data$Compartment)) {
  sub_data <- plot_data[plot_data$Compartment == comp, ]
  
  p <- ggpaired(sub_data, x = "TimepointLabel", y = "Score", 
                id = "PatientCode", color = "TimepointLabel", line.color = "gray", 
                line.size = 0.4, palette = c("#F6AE2D", "#2E86AB"),
                facet.by = "GeneSet", scales = "free_y") +
       stat_compare_means(paired = TRUE, label = "p.format", label.y.npc = "top") +
       theme_minimal() +
       theme(legend.position = "none") +
       labs(title = paste(comp, "- IFN-alpha2 Treatment Recovery"),
            x = "", y = "ssGSEA / CYT Score")
  
  ggsave(sprintf("results/figures/ifna_recovery/Paired_Recovery_%s.pdf", comp), p, width=10, height=8)
}

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/run_ifna_recovery_analysis_sessionInfo.txt")
cat("Script: src/run_ifna_recovery_analysis.R\nSeed: 42\n\n")
print(sessionInfo())
sink()
cat("=== DONE ===\n")
