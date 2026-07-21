#!/usr/bin/env Rscript

#####################################################################
# Orthogonal scRNA-seq Validation: Donor-Level Pseudo-Bulk Analysis
# Healthy (HI105, HI108, HI111) vs. ET (PT139, PT158)
#
# IMPORTANT FRAMING NOTE:
# With n=3 healthy / n=2 ET donors, this analysis is DESCRIPTIVE /
# DIRECTION-OF-EFFECT only. Do NOT report p-values from this section
# as confirmatory statistics in the manuscript. Frame as an
# exploratory, hypothesis-generating orthogonal check that is
# qualitatively consistent (or not) with the bulk deconvolution
# findings. State the sample size limitation explicitly in the text.
#####################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(UCell)
  library(tidyr)
  library(patchwork)
})

# ---------------------------------------------------------------
# 0. SETUP: Paths and Outputs
# ---------------------------------------------------------------
OUT_DIR <- "results/figures/single_cell_validation"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/single_cell_validation", recursive = TRUE, showWarnings = FALSE)

donor_meta <- data.frame(
  sample_id = c("HI105", "HI108", "HI111", "PT139", "PT158"),
  group    = c("Healthy", "Healthy", "Healthy", "ET", "ET")
)

# ---------------------------------------------------------------
# 1. LOAD DATA
# ---------------------------------------------------------------
cat("Loading GSE244589 annotated scRNA-seq object...\n")
sc_obj <- readRDS("data/01_processed/GSE244589_backbone_annotated.rds")

# ---------------------------------------------------------------
# 2. DEFINE GENE SIGNATURES (Identical to Bulk Analysis)
# ---------------------------------------------------------------
cat("Parsing identical GMT gene sets used in bulk deconvolution...\n")

h_gmt <- "data/03_genesets/h.all.v6.2.symbols.gmt"
pi_gmt <- "data/03_genesets/Parainflammation.gmt"
ex_gmt <- "data/03_genesets/MPN_Robust_Exhaustion.gmt"

# Parse ROS and OxPhos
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

# Parse Parainflammation
lines_pi <- readLines(pi_gmt, warn=FALSE)
pi_genes <- strsplit(lines_pi[1], "\t")[[1]][-(1:2)]
pi_genes <- pi_genes[nchar(trimws(pi_genes)) > 0]

# Parse Exhaustion
lines_ex <- readLines(ex_gmt, warn=FALSE)
ex_genes <- strsplit(lines_ex[1], "\t")[[1]][-(1:2)]
ex_genes <- ex_genes[nchar(trimws(ex_genes)) > 0]

gene_sets <- list(
  Parainflammation = pi_genes,
  ROS               = ros_genes,
  CYT               = c("GZMA", "PRF1"),  # Exactly matches run_bulk_microenvironment_correlation.R
  OxPhos            = ox_genes,
  Exhaustion        = ex_genes
)

cat("Gene set sizes:\n")
lapply(gene_sets, length)

# ---------------------------------------------------------------
# 3. PSEUDO-BULK AGGREGATION PER DONOR PER COMPARTMENT
# ---------------------------------------------------------------
cat("\nAggregating pseudo-bulk expression...\n")

make_pseudobulk <- function(sc_obj, cell_types, donor_col = "sample_id", celltype_col = "cell_type") {
  sub <- subset(sc_obj, subset = !!sym(celltype_col) %in% cell_types)
  mat <- AggregateExpression(
    sub,
    group.by = donor_col,
    assays = "RNA",
    slot = "counts"
  )$RNA
  return(mat)
}

myeloid_types <- c("Monocytes")       # Matches Monaco Immune SingleR consensus
cd8_types     <- c("CD8+ T cells")    # Matches Monaco Immune SingleR consensus

myeloid_pb <- make_pseudobulk(sc_obj, myeloid_types)
cd8_pb     <- make_pseudobulk(sc_obj, cd8_types)

# ---------------------------------------------------------------
# 4. SCORE PSEUDO-BULK SIGNATURES (mean log-normalized expr)
# ---------------------------------------------------------------
score_pseudobulk <- function(pb_mat, genes) {
  genes <- intersect(genes, rownames(pb_mat))
  if (length(genes) == 0) return(rep(NA, ncol(pb_mat)))
  norm_mat <- log1p(pb_mat / colSums(pb_mat) * 1e6)  # CPM + log1p
  colMeans(norm_mat[genes, , drop = FALSE])
}

donor_scores <- donor_meta %>%
  mutate(
    Parainflammation = score_pseudobulk(myeloid_pb, gene_sets$Parainflammation)[sample_id],
    ROS               = score_pseudobulk(myeloid_pb, gene_sets$ROS)[sample_id],
    CYT               = score_pseudobulk(cd8_pb, gene_sets$CYT)[sample_id],
    OxPhos            = score_pseudobulk(cd8_pb, gene_sets$OxPhos)[sample_id],
    Exhaustion        = score_pseudobulk(cd8_pb, gene_sets$Exhaustion)[sample_id]
  )

write.csv(donor_scores, "results/tables/single_cell_validation/donor_level_pseudobulk_scores.csv", row.names = FALSE)

# ---------------------------------------------------------------
# 5. DIRECTION-OF-EFFECT PLOTS
# ---------------------------------------------------------------
cat("Generating donor-level direction-of-effect scatter plots...\n")

plot_direction_scatter <- function(data, x, y, xlab, ylab) {
  ggplot(data, aes(x = .data[[x]], y = .data[[y]], color = group, label = sample_id)) +
    geom_point(size = 4) +
    geom_text(vjust = -1, size = 3, show.legend = FALSE) +
    labs(
      x = xlab, y = ylab,
      title = paste(ylab, "vs.", xlab),
      subtitle = "(n=5 donors — descriptive direction-of-effect check)"
    ) +
    theme_minimal(base_size = 12) +
    scale_color_manual(values = c("Healthy" = "#4A90A4", "ET" = "#D9534F"))
}

p1 <- plot_direction_scatter(donor_scores, "Parainflammation", "CYT",
                             "Myeloid Parainflammation score", "CD8 CYT score")
p2 <- plot_direction_scatter(donor_scores, "ROS", "OxPhos",
                             "Myeloid ROS score", "CD8 OxPhos score")

combined_scatter <- p1 + p2
ggsave(file.path(OUT_DIR, "pseudobulk_direction_scatter.pdf"), combined_scatter, width = 10, height = 5)

scores_long <- donor_scores %>%
  pivot_longer(cols = c(Parainflammation, ROS, CYT, OxPhos, Exhaustion),
               names_to = "signature", values_to = "score")

p3 <- ggplot(scores_long, aes(x = group, y = score, color = group)) +
  geom_jitter(width = 0.05, size = 3, alpha = 0.8) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.3, color = "black") +
  facet_wrap(~signature, scales = "free_y", nrow = 1) +
  labs(
    title = "Donor-level signature scores: Healthy vs. ET",
    subtitle = "Individual points shown; descriptive direction-of-effect check only",
    y = "Mean pseudo-bulk signature score", x = NULL
  ) +
  theme_minimal(base_size = 12) +
  scale_color_manual(values = c("Healthy" = "#4A90A4", "ET" = "#D9534F")) +
  theme(legend.position = "none")

ggsave(file.path(OUT_DIR, "donor_level_signature_comparison.pdf"), p3, width = 12, height = 4)

# ---------------------------------------------------------------
# 6. SINGLE-CELL MODULE SCORES
# ---------------------------------------------------------------
cat("Computing single-cell UCell module scores...\n")
cd8_obj <- subset(sc_obj, subset = cell_type %in% cd8_types)

cd8_obj <- AddModuleScore_UCell(
  cd8_obj,
  features = list(OxPhos_UCell = gene_sets$OxPhos, CYT_UCell = gene_sets$CYT, Exh_UCell = gene_sets$Exhaustion),
  name = ""
)

cell_scores <- FetchData(cd8_obj, vars = c("sample_id", "OxPhos_UCell", "CYT_UCell", "Exh_UCell")) %>%
  left_join(donor_meta, by = "sample_id")

donor_mean_ucell <- cell_scores %>%
  group_by(sample_id, group) %>%
  summarise(
    mean_OxPhos = mean(OxPhos_UCell, na.rm = TRUE),
    mean_CYT    = mean(CYT_UCell, na.rm = TRUE),
    mean_Exh    = mean(Exh_UCell, na.rm = TRUE),
    n_cells     = n(),
    .groups = "drop"
  )

write.csv(donor_mean_ucell, "results/tables/single_cell_validation/donor_level_ucell_means.csv", row.names = FALSE)

plot_violin_with_means <- function(data, means_data, y_col, mean_col, title, ylab) {
  ggplot(data, aes(x = group, y = .data[[y_col]], fill = group)) +
    geom_violin(alpha = 0.4, scale = "width") +
    geom_point(
      data = means_data, aes(x = group, y = .data[[mean_col]]),
      color = "black", size = 3, shape = 21, fill = "white"
    ) +
    labs(
      title = title,
      subtitle = "Violin = cell distribution; Points = donor means",
      y = ylab, x = NULL
    ) +
    theme_minimal(base_size = 12) +
    scale_fill_manual(values = c("Healthy" = "#4A90A4", "ET" = "#D9534F")) +
    theme(legend.position = "none")
}

p4 <- plot_violin_with_means(cell_scores, donor_mean_ucell, "OxPhos_UCell", "mean_OxPhos", "CD8 OxPhos (UCell)", "OxPhos score")
p5 <- plot_violin_with_means(cell_scores, donor_mean_ucell, "CYT_UCell", "mean_CYT", "CD8 CYT (UCell)", "CYT score")
p6 <- plot_violin_with_means(cell_scores, donor_mean_ucell, "Exh_UCell", "mean_Exh", "CD8 Exhaustion (UCell)", "Exhaustion score")

combined_violins <- p4 + p5 + p6
ggsave(file.path(OUT_DIR, "cd8_ucell_violins_with_donor_means.pdf"), combined_violins, width = 12, height = 5)

cat("\nDone! Validation plots saved to:", OUT_DIR, "\n")
