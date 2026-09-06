#!/usr/bin/env Rscript
# src/run_bmind_microenvironment_correlation.R
#
# Calculates Bulk ROS and Bulk Parainflammation scores and correlates them against 
# bMIND-imputed CD8 CYT and OxPhos scores to validate the environmental toxicity hypothesis.
# Crucially, this version EXCLUDES the batch-confounded Healthy controls and uses
# the robust bMIND imputed expression (rather than TCA) to match the manuscript pipeline.

suppressPackageStartupMessages({
  library(dplyr)
  library(GSVA)
  library(ggplot2)
  library(ggpubr)
})

cat("=== Step 1: Loading Bulk Matrix for Microenvironment Scoring ===\n")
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

# Calculate ssGSEA on Bulk
gs <- list(
  Bulk_ROS = intersect(ros_genes, rownames(bulk_mat)),
  Bulk_Parainflammation = intersect(pi_genes, rownames(bulk_mat))
)
param <- gsvaParam(exprData = bulk_mat, geneSets = gs, kcdf = "Gaussian")
gsva_res <- gsva(param, verbose=FALSE)

bulk_scores <- data.frame(
  Sample = colnames(gsva_res),
  Bulk_ROS = as.numeric(gsva_res["Bulk_ROS", ]),
  Bulk_Parainflammation = as.numeric(gsva_res["Bulk_Parainflammation", ]),
  stringsAsFactors = FALSE
)

cat("=== Step 2: Loading bMIND CD8 Imputed Matrix ===\n")
bmind_res <- readRDS("results/tables/bmind_subset/bMIND_subset_expression.rds")
cd8_mat <- bmind_res$A[, "T.cells.CD8", ]

# Calculate CD8 ssGSEA scores
gs_cd8 <- list(
  CD8_OxPhos = intersect(ox_genes, rownames(cd8_mat)),
  CD8_CYT = intersect(c("GZMA", "PRF1"), rownames(cd8_mat))
)

cd8_param <- gsvaParam(exprData = cd8_mat, geneSets = gs_cd8, kcdf = "Gaussian")
cd8_gsva_res <- gsva(cd8_param, verbose=FALSE)

cd8_scores <- data.frame(
  Sample = colnames(cd8_gsva_res),
  CD8_OxPhos = as.numeric(cd8_gsva_res["CD8_OxPhos", ]),
  CD8_CYT = as.numeric(cd8_gsva_res["CD8_CYT", ]),
  stringsAsFactors = FALSE
)

cat("=== Step 3: Merging & Plotting Correlations (MPN Only) ===\n")
df <- merge(bulk_scores, cd8_scores, by="Sample")

# Filter out Healthy controls based on "Ctrl" prefix
df <- df %>% filter(!grepl("^Ctrl", Sample))

# Fetch metadata to color by disease subtype
df <- df %>%
  mutate(Disease = case_when(
    grepl("^ET", Sample) ~ "ET",
    grepl("^PV", Sample) ~ "PV",
    grepl("^PMF", Sample) ~ "PMF",
    TRUE ~ "Unknown"
  ))

df$Disease <- factor(df$Disease, levels=c("ET", "PV", "PMF"))

cat(sprintf("Running correlations on N=%d MPN samples...\n", nrow(df)))

dir.create("results/figures/mechanistic", recursive=TRUE, showWarnings=FALSE)

# Calculate and print stats
cor_pi_cyt <- cor.test(df$Bulk_Parainflammation, df$CD8_CYT, method="spearman", exact=FALSE)
cor_pi_ox <- cor.test(df$Bulk_Parainflammation, df$CD8_OxPhos, method="spearman", exact=FALSE)
cor_ros_cyt <- cor.test(df$Bulk_ROS, df$CD8_CYT, method="spearman", exact=FALSE)
cor_ros_ox <- cor.test(df$Bulk_ROS, df$CD8_OxPhos, method="spearman", exact=FALSE)

cat("\n--- Spearman Correlations (MPN Only, bMIND CD8) ---\n")
cat(sprintf("Parainflammation vs CYT   : r = %.3f, p = %.4f\n", cor_pi_cyt$estimate, cor_pi_cyt$p.value))
cat(sprintf("Parainflammation vs OxPhos: r = %.3f, p = %.4f\n", cor_pi_ox$estimate, cor_pi_ox$p.value))
cat(sprintf("ROS vs CYT                : r = %.3f, p = %.4f\n", cor_ros_cyt$estimate, cor_ros_cyt$p.value))
cat(sprintf("ROS vs OxPhos             : r = %.3f, p = %.4f\n", cor_ros_ox$estimate, cor_ros_ox$p.value))

# Generate a combined 2x2 multi-panel figure
p_pi_cyt <- ggscatter(df, x = "Bulk_Parainflammation", y = "CD8_CYT", color = "Disease", palette = "Set2",
                      add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk Parainflammation Score", y="CD8 CYT Score (bMIND)")

p_pi_ox <- ggscatter(df, x = "Bulk_Parainflammation", y = "CD8_OxPhos", color = "Disease", palette = "Set2",
                     add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk Parainflammation Score", y="CD8 OxPhos Score (bMIND)")

p_ros_cyt <- ggscatter(df, x = "Bulk_ROS", y = "CD8_CYT", color = "Disease", palette = "Set2",
                       add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk ROS Score", y="CD8 CYT Score (bMIND)")

p_ros_ox <- ggscatter(df, x = "Bulk_ROS", y = "CD8_OxPhos", color = "Disease", palette = "Set2",
                      add = "reg.line", conf.int = TRUE, add.params = list(color = "black", fill = "lightgray"), alpha = 0.7) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "bottom") +
  theme_bw() + labs(x="Bulk ROS Score", y="CD8 OxPhos Score (bMIND)")

combined_2x2 <- ggarrange(p_pi_cyt, p_pi_ox, p_ros_cyt, p_ros_ox, 
                          ncol=2, nrow=2, common.legend=TRUE, legend="right")
ggsave("results/figures/mechanistic/Microenvironment_vs_CD8_Paralysis_bMIND.pdf", combined_2x2, width=11, height=9)

# Save the stats to CSV
results_df <- data.frame(
  Comparison = c("Parainflammation_vs_CYT", "Parainflammation_vs_OxPhos", "ROS_vs_CYT", "ROS_vs_OxPhos"),
  Spearman_R = c(cor_pi_cyt$estimate, cor_pi_ox$estimate, cor_ros_cyt$estimate, cor_ros_ox$estimate),
  P_value = c(cor_pi_cyt$p.value, cor_pi_ox$p.value, cor_ros_cyt$p.value, cor_ros_ox$p.value)
)
write.csv(results_df, "results/tables/bmind_cd8_analysis/parainflammation_bmind_stats.csv", row.names = FALSE)

cat("\nSuccessfully generated correlation plots at results/figures/mechanistic/Microenvironment_vs_CD8_Paralysis_bMIND.pdf\n")
cat("Stats saved to results/tables/bmind_cd8_analysis/parainflammation_bmind_stats.csv\n")
cat("=== DONE ===\n")
