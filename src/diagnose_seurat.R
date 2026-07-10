#!/usr/bin/env Rscript

# diagnose_seurat.R
# Diagnostic script to inspect the Seurat object assays and structure

suppressPackageStartupMessages({
  library(Seurat)
})

seurat_file <- "data/01_processed/GSE244589_backbone_annotated.rds"
if (!file.exists(seurat_file)) {
  stop("Cannot find annotated Seurat object at: ", seurat_file)
}

cat("=== Loading Seurat Object ===\n")
obj <- readRDS(seurat_file)

cat("\n=== Seurat Object Info ===\n")
print(obj)

cat("\n=== Assays via names(obj@assays) ===\n")
print(names(obj@assays))

cat("\n=== Assays via Assays(obj) ===\n")
tryCatch({
  print(Assays(obj))
}, error = function(e) {
  cat("Error calling Assays(obj):", conditionMessage(e), "\n")
})

cat("\n=== Default Assay ===\n")
print(DefaultAssay(obj))

cat("\n=== Metadata Columns ===\n")
print(colnames(obj@meta.data))

cat("\n=== Head of Metadata ===\n")
print(head(obj@meta.data, 5))

cat("\n=== Available Layers in Default Assay ===\n")
tryCatch({
  print(Layers(obj))
}, error = function(e) {
  cat("Error calling Layers(obj):", conditionMessage(e), "\n")
})
