#!/usr/bin/env Rscript
# src/run_bulk_microenvironment_correlation.R
# Calculates Bulk ROS and Bulk Parainflammation scores and correlates them against 
# TCA-imputed CD8 CYT and OxPhos scores to validate the environmental toxicity hypothesis.

suppressPackageStartupMessages({
  library(dplyr)
  library(GSVA)
  library(ggplot2)
  library(ggpubr)
})

cat("=== Step 1: Loading Bulk Matrix ===\n")
bulk_file <- "results/tables/MPN_bulk_log2_RMA.txt"
if(!file.exists(bulk_file)) stop("Missing bulk expression matrix.")
bulk_mat <- as.matrix(read.table(bulk_file, header=TRUE, row.names=1, sep="\t", check.names=FALSE))

# Load signatures
h_gmt <- "data/03_genesets/h.all.v6.2.symbols.gmt"
pi_gmt <- "data/03_genesets/Parainflammation.gmt"

# Parse ROS and OxPhos Genes
lines_h <- readLines(h_gmt, warn=FALSE)
ros_genes <- NULL
ox_genes <- NULL
for (line in lines_h) {
  if (grepl("HALLMARK_REACTIVE_OXIGEN_SPECIES_PATHWAY", line, ignore.case=TRUE)) {
    ros_genes <- strsplit(line, "\t")[[1]][-(1:2)]
  }
  if (grepl("HALLMARK_OXIDATIVE_PHOSPHORYLATION", line, ignore.case=TRUE)) {
    ox_genes <- strsplit(line, "\t")[[1]][-(1:2)]
  }
}
ros_genes <- ros_genes[nchar(trimws(ros_genes)) > 0]
ox_genes <- ox_genes[nchar(trimws(ox_genes)) > 0]

# Parse Parainflammation Genes
lines_pi <- readLines(pi_gmt, warn=FALSE)
pi_genes <- strsplit(lines_pi[1], "\t")[[1]][-(1:2)]
pi_genes <- pi_genes[nchar(trimws(pi_genes)) > 0]

cat(sprintf("Loaded ROS (%d genes) and Parainflammation (%d genes) signatures.\n", length(ros_genes), length(pi_genes)))

# Calculate ssGSEA
gs <- list(
  Bulk_ROS = ros_genes,
  Bulk_Parainflammation = pi_genes
)
param <- ssgseaParam(exprData = bulk_mat, geneSets = gs)
gsva_res <- gsva(param, verbose=FALSE)

bulk_scores <- data.frame(
  Sample = colnames(gsva_res),
  Bulk_ROS = as.numeric(gsva_res["Bulk_ROS", ]),
  Bulk_Parainflammation = as.numeric(gsva_res["Bulk_Parainflammation", ]),
  stringsAsFactors = FALSE
)

cat("=== Step 2: Loading CD8 Imputed Matrix ===\n")
cts_file <- "results/tables/TCA_CTS_expression.rds"
if(!file.exists(cts_file)) stop("Missing TCA CTS expression.")
cts <- readRDS(cts_file)
cd8_mat <- cts[["T.cells.CD8"]]

# Extract CD8 scores
cyt_score <- (cd8_mat["GZMA", ] + cd8_mat["PRF1", ]) / 2
common_ox <- intersect(ox_genes, rownames(cd8_mat))
oxphos_score <- colMeans(cd8_mat[common_ox, , drop=FALSE])

cd8_scores <- data.frame(
  Sample = colnames(cd8_mat),
  CD8_CYT = cyt_score,
  CD8_OxPhos = oxphos_score,
  stringsAsFactors = FALSE
)

cat("=== Step 3: Merging & Plotting Correlations ===\n")
df <- merge(bulk_scores, cd8_scores, by="Sample")

# Fetch metadata to color by disease subtype
meta_file <- "results/tables/MPN_bulk_sample_metadata.txt"
if(file.exists(meta_file)) {
  meta <- read.table(meta_file, header=TRUE, sep="\t", check.names=FALSE)
  df <- merge(df, meta[, c("SampleID", "Disease")], by.x="Sample", by.y="SampleID")
} else {
  df$Disease <- "Unknown"
}

# Ensure Disease factor levels are ordered cleanly
df$Disease <- factor(df$Disease, levels=c("Control", "ET", "PV", "PMF"))

dir.create("results/figures/mechanistic", recursive=TRUE, showWarnings=FALSE)

# Generate a combined 2x2 multi-panel figure
p_pi_cyt <- ggscatter(df, x = "Bulk_Parainflammation", y = "CD8_CYT", color = "Disease", palette = "Set2",
                      add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk Parainflammation Score", y="CD8 CYT Score (Imputed)")

p_pi_ox <- ggscatter(df, x = "Bulk_Parainflammation", y = "CD8_OxPhos", color = "Disease", palette = "Set2",
                     add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk Parainflammation Score", y="CD8 OxPhos Score (Imputed)")

p_ros_cyt <- ggscatter(df, x = "Bulk_ROS", y = "CD8_CYT", color = "Disease", palette = "Set2",
                       add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk ROS Score", y="CD8 CYT Score (Imputed)")

p_ros_ox <- ggscatter(df, x = "Bulk_ROS", y = "CD8_OxPhos", color = "Disease", palette = "Set2",
                      add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk ROS Score", y="CD8 OxPhos Score (Imputed)")

combined_2x2 <- ggarrange(p_pi_cyt, p_pi_ox, p_ros_cyt, p_ros_ox, 
                          ncol=2, nrow=2, common.legend=TRUE, legend="right")
ggsave("results/figures/mechanistic/Microenvironment_vs_CD8_Paralysis_2x2.pdf", combined_2x2, width=11, height=9)

cat("Successfully generated 2x2 correlation plot at results/figures/mechanistic/Microenvironment_vs_CD8_Paralysis_2x2.pdf\n")
