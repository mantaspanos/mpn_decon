#!/usr/bin/env Rscript

# decontaminate_gse188288.R
# Normalizes, clusters, and removes contaminating lineages (T-cells, RBCs) from the filtered GSE188288 dataset.
# Markers for removal: CD3G (T cells), HBA2 (RBCs), RPS8 (rRNA-dominated).

if (!requireNamespace("Seurat", quietly = TRUE)) stop("Package 'Seurat' is required.")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
if (!requireNamespace("dplyr", quietly = TRUE)) stop("Package 'dplyr' is required.")

library(Seurat)
library(ggplot2)
library(dplyr)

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
results_dir <- file.path("results", "figures")
input_rds  <- file.path(processed_data_dir, "GSE188288_neutrophils_filtered.rds")
output_rds <- file.path(processed_data_dir, "GSE188288_neutrophils_decontaminated.rds")

if (!file.exists(input_rds)) {
  stop("Input RDS not found at ", input_rds, "\nRun src/filter_gse188288.R first.")
}

# ---------------------------------------------------------------------------
# 2. Load Object
# ---------------------------------------------------------------------------
cat("=== Step 1: Loading object ===\n")
obj <- readRDS(input_rds)
cat("Cells before decontamination:", ncol(obj), "\n")

# ---------------------------------------------------------------------------
# 3. Standard Processing & Clustering
# ---------------------------------------------------------------------------
cat("\n=== Step 2: Standard Processing & Clustering ===\n")
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)
obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)

# ---------------------------------------------------------------------------
# 4. Generate Pre-Decontamination Plots
# ---------------------------------------------------------------------------
cat("\n=== Step 3: Generating pre-decontamination plots ===\n")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
markers_to_check <- c("CD3G", "HBA2", "RPS8")
markers_present <- intersect(markers_to_check, rownames(obj))

if (length(markers_present) > 0) {
  p1 <- FeaturePlot(obj, features = markers_present, ncol = length(markers_present))
  ggsave(file.path(results_dir, "GSE188288_pre_decon_markers.png"), plot = p1, width = 4 * length(markers_present), height = 4)
}

# ---------------------------------------------------------------------------
# 5. Identify and Remove Contaminating Cells
# ---------------------------------------------------------------------------
cat("\n=== Step 4: Identifying Contaminating Cells ===\n")

if (length(markers_present) > 0) {
  # Calculate average expression for the markers across clusters
  avg_exp <- AverageExpression(obj, features = markers_present, slot = "data")$RNA
  
  contaminant_clusters <- c()
  for (cluster in colnames(avg_exp)) {
    # If the average normalized expression of CD3G or HBA2 is > 0.2, flag the cluster
    # RPS8 is highly expressed normally, so we use a higher threshold (e.g., > 4)
    flagged <- FALSE
    if ("CD3G" %in% rownames(avg_exp) && avg_exp["CD3G", cluster] > 0.2) flagged <- TRUE
    if ("HBA2" %in% rownames(avg_exp) && avg_exp["HBA2", cluster] > 0.2) flagged <- TRUE
    if ("RPS8" %in% rownames(avg_exp) && avg_exp["RPS8", cluster] > 4.0) flagged <- TRUE
    
    if (flagged) {
      contaminant_clusters <- c(contaminant_clusters, cluster)
    }
  }
  
  if (length(contaminant_clusters) > 0) {
    cat("Found contaminant clusters based on marker expression:\n")
    print(contaminant_clusters)
  } else {
    cat("No entire clusters flagged as gross contaminants. Proceeding to cell-level filtering...\n")
  }
  
  # Strict cell-level removal (as implied by Wigerblad for ultra-pure sorting)
  cat("\nApplying strict cell-level decontamination...\n")
  cells_to_keep <- rownames(obj@meta.data)
  
  if ("CD3G" %in% markers_present) {
    expr_cd3g <- get_assay_data_robust(obj, assay = "RNA", layer_name = "data")["CD3G", ]
    removed <- sum(expr_cd3g > 0)
    cat("  Removing", removed, "cells with CD3G > 0 (T cells)\n")
    cells_to_keep <- intersect(cells_to_keep, names(expr_cd3g[expr_cd3g == 0]))
  }
  
  if ("HBA2" %in% markers_present) {
    expr_hba2 <- get_assay_data_robust(obj, assay = "RNA", layer_name = "data")["HBA2", ]
    removed <- sum(expr_hba2 > 0)
    cat("  Removing", removed, "cells with HBA2 > 0 (RBCs)\n")
    cells_to_keep <- intersect(cells_to_keep, names(expr_hba2[expr_hba2 == 0]))
  }
  
  if ("RPS8" %in% markers_present) {
    expr_rps8 <- get_assay_data_robust(obj, assay = "RNA", layer_name = "data")["RPS8", ]
    removed <- sum(expr_rps8 > 3.0)
    cat("  Removing", removed, "cells with extremely high RPS8 (> 3.0)\n")
    cells_to_keep <- intersect(cells_to_keep, names(expr_rps8[expr_rps8 <= 3.0]))
  }
  
  obj <- subset(obj, cells = cells_to_keep)
}

# ---------------------------------------------------------------------------
# 6. Generate Post-Decontamination Plots
# ---------------------------------------------------------------------------
cat("\n=== Step 5: Generating post-decontamination plots ===\n")
if (length(markers_present) > 0) {
  p2 <- FeaturePlot(obj, features = markers_present, ncol = length(markers_present))
  ggsave(file.path(results_dir, "GSE188288_post_decon_markers.png"), plot = p2, width = 4 * length(markers_present), height = 4)
}

cat("\nCells after decontamination:", ncol(obj), "\n")

# ---------------------------------------------------------------------------
# 7. Save Decontaminated Object
# ---------------------------------------------------------------------------
cat("\n=== Step 6: Saving decontaminated object ===\n")
cat("Saving to", output_rds, "...\n")
saveRDS(obj, file = output_rds)

cat("Done!\n")
