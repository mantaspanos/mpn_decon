#!/usr/bin/env Rscript
# src/generate_suppfig_s2_cd4.R
# Generates Supplementary Figure S2: Exhaustion vs OxPhos Coupling across CD4 T-cell Subsets
# Shows that the exhaustion-OxPhos inverse correlation is a conserved pan-T-cell phenomenon.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(GSVA)
})

cat("=== Generating Supp Fig S2: CD4 T-Cell Exhaustion vs OxPhos ===\n\n")

# Load bMIND subset results
res_file <- "results/tables/bmind_subset/bMIND_subset_expression.rds"
if (!file.exists(res_file)) stop("bMIND subset results not found at ", res_file)

bmind_res <- readRDS(res_file)
if (is.null(bmind_res$A)) stop("Tensor A not found in bMIND results.")

cd4_types <- c("T.cells.CD4.naive", "T.cells.CD4.memory.resting", "T.cells.CD4.memory.activated")
existing_types <- intersect(cd4_types, dimnames(bmind_res$A)[[2]])

if (length(existing_types) == 0) {
  stop("None of the specified CD4 subtypes found in bMIND tensor.")
}

# Signatures
exh_gmt <- "data/03_genesets/MPN_Robust_Exhaustion.gmt"
hallmark_gmt <- "data/03_genesets/h.all.v6.2.symbols.gmt"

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

exh_genes <- parse_gmt(exh_gmt)[[1]]

lines_h <- readLines(hallmark_gmt, warn=FALSE)
ox_line <- grep("HALLMARK_OXIDATIVE_PHOSPHORYLATION", lines_h, value=TRUE)[1]
ox_genes <- strsplit(ox_line, "\t")[[1]][-(1:2)]

subtype_colors <- c("ET" = "#E84855", "PV" = "#F6AE2D", "PMF" = "#5C4D7D")

plots <- list()

labels_map <- c(
  "T.cells.CD4.naive" = "Naïve CD4+ T Cells",
  "T.cells.CD4.memory.resting" = "Resting Memory CD4+ T Cells",
  "T.cells.CD4.memory.activated" = "Activated Memory CD4+ T Cells"
)

for (ct in existing_types) {
  mat <- bmind_res$A[, ct, ]
  
  gs <- list(
    Exhaustion = intersect(exh_genes, rownames(mat)),
    OxPhos = intersect(ox_genes, rownames(mat))
  )
  
  param <- gsvaParam(exprData = mat, geneSets = gs, kcdf = "Gaussian")
  res <- gsva(param, verbose = FALSE)
  
  df <- data.frame(
    Sample = colnames(res),
    Exhaustion = as.numeric(res["Exhaustion", ]),
    OxPhos = as.numeric(res["OxPhos", ]),
    stringsAsFactors = FALSE
  ) %>%
    filter(!grepl("^Ctrl", Sample)) %>%
    mutate(Condition = case_when(
      grepl("^ET", Sample) ~ "ET",
      grepl("^PV", Sample) ~ "PV",
      grepl("^PMF", Sample) ~ "PMF",
      TRUE ~ "Unknown"
    )) %>%
    filter(Condition != "Unknown") %>%
    mutate(Condition = factor(Condition, levels = c("ET", "PV", "PMF")))
  
  title_name <- labels_map[ct]
  
  p <- ggscatter(df, x = "Exhaustion", y = "OxPhos", color = "Condition",
                 alpha = 0.7, size = 1.5,
                 add = "reg.line", conf.int = TRUE,
                 add.params = list(color = "black", fill = "lightgray")) +
    scale_color_manual(values = subtype_colors) +
    stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top", size = 4.5) +
    labs(title = title_name,
         subtitle = sprintf("Pooled MPN (n=%d)", nrow(df)),
         x = "CD4+ Exhaustion Score", y = "CD4+ OxPhos Score") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold", size = 15),
          legend.title = element_blank())
  
  plots[[ct]] <- p
}

cat("Assembling panels...\n")
n_mpn_cd4 <- nrow(df)
final_plot <- wrap_plots(plots, ncol = 3, guides = "collect") +
  plot_annotation(
    title = "Exhaustion–OxPhos Inverse Coupling is Conserved Across CD4+ T-Cell Lineages",
    subtitle = sprintf("bMIND-imputed CD4+ compartment scores in MPN patients (n=%d)", n_mpn_cd4),
    tag_levels = 'A'
  ) &
  theme(plot.tag = element_text(size = 16, face = "bold"),
        legend.position = "bottom")

out_dir <- "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "SuppFig_S2_CD4_Specificity.pdf")
out_png <- file.path(out_dir, "SuppFig_S2_CD4_Specificity.png")

ggsave(out_pdf, final_plot, width = 15, height = 5.5, dpi = 300)
ggsave(out_png, final_plot, width = 15, height = 5.5, dpi = 300, bg = "white")

cat(sprintf("Saved Supp Fig S2 to:\n  - %s\n  - %s\n", out_pdf, out_png))
cat("=== DONE ===\n")
