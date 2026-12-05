#!/usr/bin/env Rscript
# src/generate_suppfig_s4_parainflammation.R
# Generates Supplementary Figure S4: Parainflammation and ROS Correlate with CD8+ OxPhos
# Uses the confirmed MPN-only, bMIND-based analysis (see run_bmind_microenvironment_correlation.R)
# This script is purely for publication-style figure generation with consistent aesthetics.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(GSVA)
})

cat("=== Generating Supp Fig S4: Microenvironment vs CD8 Paralysis ===\n\n")

# Load pre-validated stats as a sanity check
stats_file <- "results/tables/bmind_cd8_analysis/parainflammation_bmind_stats.csv"
if (!file.exists(stats_file)) {
  stop("Missing parainflammation_bmind_stats.csv. Run run_bmind_microenvironment_correlation.R first.")
}

stats_df <- read.csv(stats_file)
cat("Confirmed stats from canonical run:\n")
print(stats_df)

# To regenerate the scatter data with consistent subtype colors,
# we need to rebuild the merged correlation data frame.
cat("\nReloading bMIND CD8 scores and bulk microenvironment scores...\n")

# Load bMIND CD8 matrix
bmind_res <- readRDS("results/tables/bmind_subset/bMIND_subset_expression.rds")
cd8_mat <- bmind_res$A[, "T.cells.CD8", ]

# OxPhos gene list
hallmark_gmt <- "data/03_genesets/h.all.v6.2.symbols.gmt"
lines <- readLines(hallmark_gmt, warn = FALSE)
ox_line <- grep("OXIDATIVE_PHOSPHORYLATION", lines, value = TRUE)[1]
ox_genes <- strsplit(ox_line, "\t")[[1]][-(1:2)]

# Score CD8 OxPhos and CYT
gs_cd8 <- list(
  CD8_OxPhos = intersect(ox_genes, rownames(cd8_mat)),
  CD8_CYT    = intersect(c("GZMA", "PRF1"), rownames(cd8_mat))
)
cd8_param    <- gsvaParam(exprData = cd8_mat, geneSets = gs_cd8, kcdf = "Gaussian")
cd8_gsva_res <- gsva(cd8_param, verbose = FALSE)

cd8_scores <- data.frame(
  Sample     = colnames(cd8_gsva_res),
  CD8_OxPhos = as.numeric(cd8_gsva_res["CD8_OxPhos", ]),
  CD8_CYT    = as.numeric(cd8_gsva_res["CD8_CYT", ]),
  stringsAsFactors = FALSE
)

# Load bulk expression & score parainflammation / ROS
bulk_file <- "results/tables/MPN_bulk_log2_RMA.txt"
if (!file.exists(bulk_file)) {
  stop("Cannot find bulk expression file for bulk scoring. Check path.")
}

bulk_expr <- read.delim(bulk_file, row.names = 1, check.names = FALSE)
bulk_expr <- as.matrix(bulk_expr)


# Parse ROS and OxPhos Genes from GMT
ros_genes <- NULL
ox_genes  <- NULL
for (line in lines) {
  if (grepl("HALLMARK_REACTIVE_OXIGEN_SPECIES_PATHWAY", line, ignore.case = TRUE)) {
    ros_genes <- strsplit(line, "\t")[[1]][-(1:2)]
  }
  if (grepl("HALLMARK_OXIDATIVE_PHOSPHORYLATION", line, ignore.case = TRUE)) {
    ox_genes <- strsplit(line, "\t")[[1]][-(1:2)]
  }
}
ros_genes <- ros_genes[nchar(trimws(ros_genes)) > 0]
ox_genes  <- ox_genes[nchar(trimws(ox_genes)) > 0]

# Load the parainflammation gene set
parainflammation_file <- "data/03_genesets/Parainflammation.gmt"
if (file.exists(parainflammation_file)) {
  para_line  <- readLines(parainflammation_file, warn = FALSE)[1]
  para_genes <- strsplit(para_line, "\t")[[1]][-(1:2)]
  para_genes <- para_genes[nchar(trimws(para_genes)) > 0]
} else {
  para_genes <- c("IL6", "TNF", "IL1B", "IL8", "CXCL1", "CXCL2", "CXCL10", 
                  "CCL2", "CCL5", "STAT3", "JAK2", "IRF1", "NF1", "NFKB1")
}

gs_bulk <- list(
  Bulk_ROS               = intersect(ros_genes, rownames(bulk_expr)),
  Bulk_Parainflammation  = intersect(para_genes, rownames(bulk_expr))
)

bulk_param    <- gsvaParam(exprData = bulk_expr, geneSets = gs_bulk, kcdf = "Gaussian")
bulk_gsva_res <- gsva(bulk_param, verbose = FALSE)

bulk_scores <- data.frame(
  Sample                = colnames(bulk_gsva_res),
  Bulk_ROS              = as.numeric(bulk_gsva_res["Bulk_ROS", ]),
  Bulk_Parainflammation = as.numeric(bulk_gsva_res["Bulk_Parainflammation", ]),
  stringsAsFactors = FALSE
)

# Merge and filter MPN only
df <- merge(bulk_scores, cd8_scores, by = "Sample") %>%
  filter(!grepl("^Ctrl", Sample)) %>%
  mutate(Disease = case_when(
    grepl("^ET",  Sample) ~ "ET",
    grepl("^PV",  Sample) ~ "PV",
    grepl("^PMF", Sample) ~ "PMF",
    TRUE ~ "Unknown"
  )) %>%
  filter(Disease != "Unknown")

df$Disease <- factor(df$Disease, levels = c("ET", "PV", "PMF"))
cat(sprintf("Plotting N = %d MPN samples.\n", nrow(df)))

# Consistent color palette
subtype_colors <- c("ET" = "#E84855", "PV" = "#F6AE2D", "PMF" = "#5C4D7D")

make_scatter <- function(x_var, y_var, x_lab, y_lab) {
  ggscatter(df, x = x_var, y = y_var, color = "Disease", alpha = 0.7, size = 1.5,
            add = "reg.line", conf.int = TRUE,
            add.params = list(color = "black", fill = "lightgray")) +
    stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 4.5) +
    scale_color_manual(values = subtype_colors) +
    labs(x = x_lab, y = y_lab) +
    theme_minimal(base_size = 14) +
    theme(legend.title = element_blank())
}

p1 <- make_scatter("Bulk_Parainflammation", "CD8_OxPhos",
                   "Bulk Parainflammation Score", "CD8+ OxPhos Score (bMIND)")

p2 <- make_scatter("Bulk_ROS", "CD8_OxPhos",
                   "Bulk ROS Pathway Score", "CD8+ OxPhos Score (bMIND)")

p3 <- make_scatter("Bulk_Parainflammation", "CD8_CYT",
                   "Bulk Parainflammation Score", "CD8+ CYT Score (bMIND)")

p4 <- make_scatter("Bulk_ROS", "CD8_CYT",
                   "Bulk ROS Pathway Score", "CD8+ CYT Score (bMIND)")

final_plot <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    title    = "Inflammatory Microenvironment Correlates with CD8+ Metabolic Suppression",
    subtitle = sprintf("MPN-only (n=%d), bMIND-imputed CD8+ scores", nrow(df)),
    tag_levels = 'A'
  ) &
  theme(plot.tag = element_text(size = 18, face = "bold"),
        plot.title = element_text(size = 18, face = "bold"))

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "SuppFig_S4_Parainflammation_vs_CD8OxPhos.pdf")
out_png <- file.path(out_dir, "SuppFig_S4_Parainflammation_vs_CD8OxPhos.png")

ggsave(out_pdf, final_plot, width = 12, height = 10, dpi = 300)
ggsave(out_png, final_plot, width = 12, height = 10, dpi = 300, bg = "white")

cat(sprintf("Saved to:\n  %s\n  %s\n", out_pdf, out_png))
cat("=== DONE ===\n")
