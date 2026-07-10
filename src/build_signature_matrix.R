#!/usr/bin/env Rscript

# build_signature_matrix.R
# Builds the CIBERSORTx-ready single cell reference matrix by:
#   1. Loading the annotated MPN backbone (GSE244589) with clean SingleR labels
#   2. Loading the decontaminated neutrophils (GSE188288)
#   3. Merging the two objects using gene UNION (preserves all genes)
#   4. Downsampling each cell type for computational feasibility
#   5. Exporting raw counts as tab-delimited .txt for CIBERSORTx upload
#
# NOTE: Cell type labels come directly from SingleR (Monaco Immune) via
#       annotate_gse244589.R. No CD8 sub-splitting is performed here.
#       Exhaustion scoring is done separately on bulk data via GSVA.
#
# CIBERSORTx scRNA-Seq input format:
#   - Tab-delimited text file
#   - Row 1: cell type labels (one per column)
#   - Column 1: gene symbols (no duplicates)
#   - Values: RAW counts (linear scale, not log-transformed)
#   - No zero-sum cells
#   - "Disable quantile normalization" should be CHECKED for RNA-Seq data
#
# Outputs:
#   results/tables/CIBERSORTx_scRNA_reference.txt   - the upload file
#   results/tables/CIBERSORTx_cell_summary.csv      - cell type counts summary
#
# Run from project root:
#   Rscript src/build_signature_matrix.R

# ---------------------------------------------------------------------------
# 0. Library checks
# ---------------------------------------------------------------------------
for (pkg in c("Seurat", "Matrix", "ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf(
      "Package '%s' is required. Please install it or activate the conda environment.", pkg
    ))
}

library(Seurat)
library(Matrix)
library(ggplot2)

# Helper function to get assay data in a Seurat v4/v5 compatible way
get_assay_data_robust <- function(obj, assay_name = "RNA", layer_name = "data") {
  available_assays <- names(obj@assays)
  if (!assay_name %in% available_assays) {
    # Try case-insensitive matching
    matching_idx <- which(tolower(available_assays) == tolower(assay_name))
    if (length(matching_idx) > 0) {
      assay_name <- available_assays[matching_idx[1]]
    } else {
      assay_name <- DefaultAssay(obj)
    }
  }
  
  assay_obj <- obj[[assay_name]]
  
  # Check if Assay5 (Seurat v5)
  if (inherits(assay_obj, "Assay5")) {
    val <- tryCatch({
      # Try standard LayerData
      if (exists("LayerData", where = asNamespace("SeuratObject"))) {
        SeuratObject::LayerData(assay_obj, layer = layer_name)
      } else {
        GetAssayData(assay_obj, layer = layer_name)
      }
    }, error = function(e) {
      tryCatch({
        # Fallback to direct layers list
        assay_obj@layers[[layer_name]]
      }, error = function(e2) {
        # Fallback to general GetAssayData
        GetAssayData(obj, assay = assay_name, layer = layer_name)
      })
    })
    return(val)
  }
  
  # Standard Seurat v3/v4 Assay
  val <- tryCatch({
    slot_name <- if (layer_name == "counts") "counts" else "data"
    GetAssayData(assay_obj, slot = slot_name)
  }, error = function(e) {
    tryCatch({
      slot_name <- if (layer_name == "counts") "counts" else "data"
      slot(assay_obj, slot_name)
    }, error = function(e2) {
      slot_name <- if (layer_name == "counts") "counts" else "data"
      GetAssayData(obj, assay = assay_name, slot = slot_name)
    })
  })
  return(val)
}

# ---------------------------------------------------------------------------
# 1. Paths
# ---------------------------------------------------------------------------
processed_data_dir <- file.path("data", "01_processed")
figures_dir        <- file.path("results", "figures")
tables_dir         <- file.path("results", "tables")

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir,  recursive = TRUE, showWarnings = FALSE)

backbone_rds <- file.path(processed_data_dir, "GSE244589_backbone_annotated.rds")
neut_rds     <- file.path(processed_data_dir, "GSE188288_neutrophils_decontaminated.rds")

for (f in c(backbone_rds, neut_rds)) {
  if (!file.exists(f)) stop("Required RDS not found: ", f)
}

# ---------------------------------------------------------------------------
# 2. Load annotated backbone
# ---------------------------------------------------------------------------
cat("=== Step 1: Loading annotated MPN backbone ===\n")
backbone <- readRDS(backbone_rds)
cat("Loaded:", ncol(backbone), "cells x", nrow(backbone), "genes\n")
cat("Cell types:", paste(sort(unique(backbone$cell_type)), collapse = ", "), "\n\n")

# ---------------------------------------------------------------------------
# 3. Load decontaminated neutrophils
# ---------------------------------------------------------------------------
cat("=== Step 2: Loading decontaminated neutrophils ===\n")
neutrophils <- readRDS(neut_rds)
cat("Loaded:", ncol(neutrophils), "cells x", nrow(neutrophils), "genes\n\n")

# Assign cell type label
neutrophils$cell_type <- "Neutrophil"

# ---------------------------------------------------------------------------
# 4. Merge using gene UNION
#    (preserves all backbone-specific genes)
# ---------------------------------------------------------------------------
cat("=== Step 3: Merging objects (gene UNION) ===\n")

merged <- merge(
  x = backbone,
  y = neutrophils,
  add.cell.ids = c("BB", "NT"),
  merge.data = FALSE    # keep raw counts; do not merge normalised layers
)

# JoinLayers to unify the count matrix
merged <- JoinLayers(merged)

cat("Merged object:", ncol(merged), "cells x", nrow(merged), "genes\n")
cat("Cell types in merged:\n")
print(sort(table(merged$cell_type), decreasing = TRUE))

# Verify critical genes survived
critical_genes <- c("PDCD1", "CTLA4", "HAVCR2", "LAG3", "TOX", "CD8A",
                     "ELANE", "S100A8", "CD14", "CD3E")
present <- critical_genes %in% rownames(merged)
cat("\n--- Critical gene verification ---\n")
for (i in seq_along(critical_genes)) {
  cat(sprintf("  %-8s : %s\n", critical_genes[i], ifelse(present[i], "PRESENT", "MISSING")))
}
cat("\n")

# ---------------------------------------------------------------------------
# 5. Downsample each cell type
# ---------------------------------------------------------------------------
cat("=== Step 4: Downsampling (max 500 cells per type) ===\n")

max_cells_per_type <- 500
set.seed(42)

cell_types <- unique(merged$cell_type)
sampled_cells <- c()

for (ct in cell_types) {
  ct_cells <- WhichCells(merged, expression = cell_type == ct)
  n_sample <- min(length(ct_cells), max_cells_per_type)
  sampled  <- sample(ct_cells, n_sample)
  sampled_cells <- c(sampled_cells, sampled)
  cat(sprintf("  %-20s : %5d -> %d\n", ct, length(ct_cells), n_sample))
}

merged_ds <- subset(merged, cells = sampled_cells)
cat("\nDownsampled object:", ncol(merged_ds), "cells x", nrow(merged_ds), "genes\n\n")

# ---------------------------------------------------------------------------
# 6. Export for CIBERSORTx
# ---------------------------------------------------------------------------
cat("=== Step 5: Exporting CIBERSORTx reference matrix ===\n")

# Extract RAW counts (linear scale, not log-transformed) in a v4/v5 robust way
counts <- get_assay_data_robust(merged_ds, assay = "RNA", layer_name = "counts")

# Remove any genes with zero total counts (CIBERSORTx requirement)
gene_sums <- Matrix::rowSums(counts)
counts <- counts[gene_sums > 0, ]
cat("Genes after removing zero-sum rows:", nrow(counts), "\n")

# Remove any cells with zero total counts (CIBERSORTx requirement)
cell_sums <- Matrix::colSums(counts)
if (any(cell_sums == 0)) {
  cat("[WARN] Removing", sum(cell_sums == 0), "zero-sum cells\n")
  counts <- counts[, cell_sums > 0]
}

# Check for duplicate gene symbols
dup_genes <- rownames(counts)[duplicated(rownames(counts))]
if (length(dup_genes) > 0) {
  cat("[WARN] Resolving", length(dup_genes), "duplicate gene symbols\n")
  # Append _1, _2 etc. to duplicates
  rn <- rownames(counts)
  for (g in unique(dup_genes)) {
    idx <- which(rn == g)
    rn[idx] <- paste0(g, "_", seq_along(idx))
  }
  rownames(counts) <- rn
}

# Build the cell type label row (first row of the output file)
# Order must match the column order of the counts matrix
cell_labels <- merged_ds$cell_type[colnames(counts)]

# Convert sparse matrix to dense for writing
cat("Converting to dense matrix for export...\n")
counts_dense <- as.matrix(counts)

# Build output: row 1 = "GeneSymbol" + cell type labels
#               rows 2+ = gene name + raw counts
output_file <- file.path(tables_dir, "CIBERSORTx_scRNA_reference.txt")

cat("Writing to", output_file, "...\n")

# Write header row
header <- c("GeneSymbol", as.character(cell_labels))
writeLines(paste(header, collapse = "\t"), con = output_file)

# Write data rows
con <- file(output_file, open = "a")
for (i in seq_len(nrow(counts_dense))) {
  line <- paste(c(rownames(counts_dense)[i], counts_dense[i, ]), collapse = "\t")
  writeLines(line, con = con)
}
close(con)

file_size_mb <- round(file.info(output_file)$size / 1e6, 1)
cat("Done! File size:", file_size_mb, "MB\n")

# ---------------------------------------------------------------------------
# 7. Summary table
# ---------------------------------------------------------------------------
cat("\n=== Step 6: Saving cell type summary ===\n")

summary_df <- as.data.frame(table(Cell_Type = cell_labels))
colnames(summary_df)[2] <- "N_cells"
summary_df <- summary_df[order(-summary_df$N_cells), ]

print(summary_df, row.names = FALSE)

write.csv(summary_df,
          file.path(tables_dir, "CIBERSORTx_cell_summary.csv"),
          row.names = FALSE)
cat("\nSaved summary to results/tables/CIBERSORTx_cell_summary.csv\n")

cat("\n=== ALL DONE ===\n")
cat("Upload", output_file, "to CIBERSORTx as 'Single cell reference matrix file'\n")
cat("Select: scRNA-Seq mode | Disable quantile normalization: CHECKED\n")
cat("Custom sig file name: MPN_neutrophil_reference\n")
