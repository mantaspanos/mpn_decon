#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(GSVA)
})

cat("=== Checking ISG Signature in Bulk Data ===\n")
bulk <- read.delim("results/tables/IFNA_paired_bulk_expression_log2.txt", row.names = 1, check.names=FALSE)
map <- read.csv("results/tables/IFNA_patient_mapping.csv", stringsAsFactors=FALSE)

# Filter map to matching samples
common <- intersect(colnames(bulk), map$SampleName)
bulk <- as.matrix(bulk[, common])
map <- map[map$SampleName %in% common, ]

lines <- readLines("data/03_genesets/h.all.v6.2.symbols.gmt")
isg_line <- grep("HALLMARK_INTERFERON_ALPHA_RESPONSE", lines, value=TRUE)
isg_genes <- strsplit(isg_line, "\t")[[1]][-(1:2)]

gs <- list(HALLMARK_INTERFERON_ALPHA_RESPONSE = intersect(isg_genes, rownames(bulk)))
cat(sprintf("Found %d ISG genes in bulk.\n", length(gs[[1]])))

scores <- gsva(ssgseaParam(exprData = bulk, geneSets = gs), verbose=FALSE)

map$Score <- as.numeric(scores["HALLMARK_INTERFERON_ALPHA_RESPONSE", map$SampleName])
wide <- pivot_wider(map, id_cols = PatientCode, names_from = Timepoint, values_from = Score)
colnames(wide) <- c("PatientCode", "Pre", "Post")
wide <- na.omit(wide)

wt <- wilcox.test(wide$Post, wide$Pre, paired=TRUE)
cat(sprintf("Paired Wilcoxon for Bulk ISG: p = %e\n", wt$p.value))
cat(sprintf("Median Pre: %.3f, Median Post: %.3f\n", median(wide$Pre), median(wide$Post)))
cat("===========================================\n")
