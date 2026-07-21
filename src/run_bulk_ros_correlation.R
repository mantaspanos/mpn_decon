#!/usr/bin/env Rscript
# src/run_bulk_ros_correlation.R
# Calculates Bulk ROS score and correlates it against TCA-imputed CD8 CYT and OxPhos scores.

suppressPackageStartupMessages({
  library(dplyr)
  library(GSVA)
  library(ggplot2)
  library(ggpubr)
})

cat("=== Step 1: Calculate Bulk ROS Score ===\n")
bulk_file <- "results/tables/MPN_bulk_log2_RMA.txt"
if(!file.exists(bulk_file)) stop("Missing bulk expression matrix.")

bulk <- read.table(bulk_file, header=TRUE, row.names=1, sep="\t", check.names=FALSE)
bulk_mat <- as.matrix(bulk)

# Load signatures
gmt_path <- "data/03_genesets/h.all.v6.2.symbols.gmt"
lines <- readLines(gmt_path, warn=FALSE)
ros_genes <- NULL
ox_genes <- NULL

for (line in lines) {
  if (grepl("HALLMARK_REACTIVE_OXIGEN_SPECIES_PATHWAY", line, ignore.case=TRUE)) {
    ros_genes <- strsplit(line, "\t")[[1]][-(1:2)]
  }
  if (grepl("HALLMARK_OXIDATIVE_PHOSPHORYLATION", line, ignore.case=TRUE)) {
    ox_genes <- strsplit(line, "\t")[[1]][-(1:2)]
  }
}

if (is.null(ros_genes)) stop("Could not find ROS pathway in GMT.")
ros_genes <- ros_genes[nchar(trimws(ros_genes)) > 0]

cat(sprintf("Calculating ssGSEA for Bulk ROS (%d genes)...\n", length(ros_genes)))
gs <- list(HALLMARK_ROS = ros_genes)
param <- ssgseaParam(exprData = bulk_mat, geneSets = gs)
gsva_res <- gsva(param, verbose=FALSE)
bulk_ros <- data.frame(
  Sample = colnames(gsva_res),
  Bulk_ROS_Score = as.numeric(gsva_res[1, ]),
  stringsAsFactors = FALSE
)

cat("=== Step 2: Load Imputed CD8 Matrix ===\n")
cts_file <- "results/tables/TCA_CTS_expression.rds"
if(!file.exists(cts_file)) stop("Missing TCA CTS expression.")
cts <- readRDS(cts_file)

if(!"T.cells.CD8" %in% names(cts)) stop("CD8 T cells not found in TCA output.")
cd8_mat <- cts[["T.cells.CD8"]]

# Safely extract CYT Score (GZMA + PRF1)
if ("GZMA" %in% rownames(cd8_mat) && "PRF1" %in% rownames(cd8_mat)) {
  cyt_score <- (cd8_mat["GZMA", ] + cd8_mat["PRF1", ]) / 2
} else {
  stop("GZMA or PRF1 missing from imputed CD8 matrix.")
}

# Extract OxPhos Score
ox_genes <- ox_genes[nchar(trimws(ox_genes)) > 0]
common_ox <- intersect(ox_genes, rownames(cd8_mat))
cat(sprintf("Calculating CD8 OxPhos mean expression (%d genes)...\n", length(common_ox)))
oxphos_score <- colMeans(cd8_mat[common_ox, , drop=FALSE])

cd8_scores <- data.frame(
  Sample = colnames(cd8_mat),
  CD8_CYT_Score = cyt_score,
  CD8_OxPhos_Score = oxphos_score,
  stringsAsFactors = FALSE
)

cat("=== Step 3: Merge and Correlate ===\n")
df <- merge(bulk_ros, cd8_scores, by="Sample")
cat(sprintf("Merged %d samples for correlation analysis.\n", nrow(df)))

p1 <- ggscatter(df, x = "Bulk_ROS_Score", y = "CD8_CYT_Score",
                add = "reg.line", conf.int = TRUE,
                add.params = list(color = "blue", fill = "lightgray"),
                alpha = 0.6) +
  stat_cor(method = "spearman", label.x.npc = "center", label.y.npc = "top") +
  labs(title = "Bulk ROS vs CD8 Cytotoxicity",
       x = "Bulk ROS Score (ssGSEA)", y = "Imputed CD8 CYT Score") +
  theme_bw()

p2 <- ggscatter(df, x = "Bulk_ROS_Score", y = "CD8_OxPhos_Score",
                add = "reg.line", conf.int = TRUE,
                add.params = list(color = "red", fill = "lightgray"),
                alpha = 0.6) +
  stat_cor(method = "spearman", label.x.npc = "center", label.y.npc = "top") +
  labs(title = "Bulk ROS vs CD8 OxPhos",
       x = "Bulk ROS Score (ssGSEA)", y = "Imputed CD8 OxPhos Score") +
  theme_bw()

combined_plot <- ggarrange(p1, p2, ncol = 2, nrow = 1)

dir.create("results/figures/mechanistic", recursive=TRUE, showWarnings=FALSE)
out_fig <- "results/figures/mechanistic/Bulk_ROS_vs_CD8_Correlation.pdf"
ggsave(out_fig, combined_plot, width = 12, height = 5)

cat("Successfully saved correlation plot to:", out_fig, "\n")
