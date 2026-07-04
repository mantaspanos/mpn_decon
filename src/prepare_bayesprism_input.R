#!/usr/bin/env Rscript

# prepare_bayesprism_input.R
# Re-shapes CIBERSORTx inputs into BayesPrism expected formats

suppressPackageStartupMessages({
  library(data.table)
})

cat("=== Step 1: Loading CIBERSORTx Reference ===\n")
# Read single cell reference (genes in rows, cells in columns)
# CIBERSORTx_scRNA_reference.txt has GeneSymbol as first column
sc_file <- "results/tables/CIBERSORTx_scRNA_reference.txt"
sc_dt <- fread(sc_file, data.table = FALSE)

# Extract genes
sc_genes <- sc_dt[[1]]
sc_dt <- sc_dt[, -1, drop = FALSE]

# Extract cell types (they are the column names)
cell_types <- colnames(sc_dt)

# Transpose so cells are rows, genes are columns (BayesPrism format)
sc_mat <- t(as.matrix(sc_dt))
colnames(sc_mat) <- sc_genes

cat("SC Matrix:", nrow(sc_mat), "cells x", ncol(sc_mat), "genes\n")

cat("\n=== Step 2: Loading Bulk Data ===\n")
bk_file <- "results/tables/MPN_bulk_linear_CIBERSORTx_input.txt"
bk_dt <- fread(bk_file, data.table = FALSE)

# Extract genes
bk_genes <- bk_dt[[1]]
bk_dt <- bk_dt[, -1, drop = FALSE]

# Transpose bulk (samples in rows, genes in columns)
bk_mat <- t(as.matrix(bk_dt))
colnames(bk_mat) <- bk_genes

cat("Bulk Matrix:", nrow(bk_mat), "samples x", ncol(bk_mat), "genes\n")

cat("\n=== Step 3: Filtering Ribosomal and Mitochondrial Genes ===\n")
# BayesPrism strongly recommends removing ribosomal and mitochondrial genes
# as they can skew the distributions.
ribo_mito_pattern <- "^RPS|^RPL|^MT-"

sc_rm_idx <- grep(ribo_mito_pattern, colnames(sc_mat))
if (length(sc_rm_idx) > 0) {
  cat("Removing", length(sc_rm_idx), "Ribo/Mito genes from SC matrix...\n")
  sc_mat <- sc_mat[, -sc_rm_idx, drop = FALSE]
}

bk_rm_idx <- grep(ribo_mito_pattern, colnames(bk_mat))
if (length(bk_rm_idx) > 0) {
  cat("Removing", length(bk_rm_idx), "Ribo/Mito genes from Bulk matrix...\n")
  bk_mat <- bk_mat[, -bk_rm_idx, drop = FALSE]
}

# Also ensure bulk and sc have the intersection of genes (BayesPrism will do this anyway, 
# but good to clean up now)
common_genes <- intersect(colnames(sc_mat), colnames(bk_mat))
cat("\nCommon genes between SC and Bulk:", length(common_genes), "\n")

sc_mat <- sc_mat[, common_genes, drop = FALSE]
bk_mat <- bk_mat[, common_genes, drop = FALSE]

cat("\n=== Step 4: Saving BayesPrism Inputs ===\n")
output_file <- "results/tables/bayesprism_inputs.rds"
saveRDS(list(
  bk_dat = bk_mat,
  sc_dat = sc_mat,
  cell_types = cell_types
), output_file)

cat("Saved formatted inputs to", output_file, "\n")
cat("ALL DONE!\n")
