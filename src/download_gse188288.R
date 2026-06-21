#!/usr/bin/env Rscript

# download_gse188288.R
# Downloads highly-purified neutrophil single-cell RNA-seq data from GSE188288
# (Grieshaber-Bouyer et al. 2021).  All 7 Neut_ captures are included; they
# are stored as 10x HDF5 (.h5) files on GEO.
#
# GSM accessions and filenames were taken directly from the GEO SOFT file.
#
# This script follows the same conventions as:
#   src/download_gse244589.R  – 10x MTX triplet files
#   src/download_healthy_wb.R – RDS files with exon/intron/spanning slots
#
# Steps
#   1. Download .h5 files from NCBI FTP via HTTPS (skip if already present)
#   2. Load each file with Read10X_h5() → CreateSeuratObject()
#   3. Attach Ensembl feature metadata from the HDF5 feature table
#   4. Merge all samples and join layers
#   5. Save to data/01_processed/GSE188288_neutrophils.rds
#   6. Gene-symbol overlap check against GSE244589_backbone.rds

# ---------------------------------------------------------------------------
# 0. Library checks
# ---------------------------------------------------------------------------
for (pkg in c("Seurat", "hdf5r")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf(
      "Package '%s' is required. Please install it or activate the conda environment.", pkg
    ))
}

library(Seurat)

# ---------------------------------------------------------------------------
# 1. Sample manifest  (verified from GSE188288 SOFT file)
#    Keys  = short label used as cell-ID prefix and local filename stem.
#    Values = HTTPS URLs (ftp:// converted to https:// for R compatibility;
#             same pattern as download_healthy_wb.R).
#
#    To add/remove samples: edit this list only.
# ---------------------------------------------------------------------------
neut_files <- list(
  Neut_F1_sc_50K = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5676nnn/GSM5676978/suppl/GSM5676978_Neut_F1_sc_50K.h5",
  Neut_F2_sc_50K = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5676nnn/GSM5676979/suppl/GSM5676979_Neut_F2_sc_50K.h5",
  Neut_F3_sc_50K = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5676nnn/GSM5676980/suppl/GSM5676980_Neut_F3_sc_50K.h5",
  Neut_M0_sc_50K = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5676nnn/GSM5676981/suppl/GSM5676981_Neut_M0_sc_50K.h5",
  Neut_M1_sc_25K = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5676nnn/GSM5676982/suppl/GSM5676982_Neut_M1_sc_25K.h5",
  Neut_M2_sc_50K = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5676nnn/GSM5676983/suppl/GSM5676983_Neut_M2_sc_50K.h5",
  Neut_M3_sc_50K = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5676nnn/GSM5676984/suppl/GSM5676984_Neut_M3_sc_50K.h5"
)

# ---------------------------------------------------------------------------
# 2. Output directories (relative to project root; run from mpn_decon/)
# ---------------------------------------------------------------------------
raw_data_dir       <- file.path("data", "00_raw",       "GSE188288")
processed_data_dir <- file.path("data", "01_processed")

dir.create(raw_data_dir,       recursive = TRUE, showWarnings = FALSE)
dir.create(processed_data_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 3. Download .h5 files (skip if already on disk)
# ---------------------------------------------------------------------------
cat("=== Step 1: Downloading raw HDF5 files ===\n")

for (name in names(neut_files)) {
  dest <- file.path(raw_data_dir, paste0(name, ".h5"))
  if (!file.exists(dest)) {
    cat("Downloading", name, "...\n")
    tryCatch(
      download.file(neut_files[[name]], destfile = dest, mode = "wb", quiet = FALSE),
      error = function(e) cat("ERROR downloading", name, ":", e$message, "\n")
    )
  } else {
    cat("Skipping", name, "- already downloaded.\n")
  }
}

# ---------------------------------------------------------------------------
# 4. Helper: load one .h5 file and return a Seurat object
#    - Read10X_h5() can return a dgCMatrix (single-modality) or a named list
#      (multi-modal).  We always extract the "Gene Expression" assay.
#    - Gene symbols are used as rownames (Seurat convention).
#    - The full HDF5 feature table (Ensembl ID, type, genome) is attached to
#      the RNA assay as @meta.features for downstream reference.
# ---------------------------------------------------------------------------
load_h5_seurat <- function(h5_path, project_name,
                           min_cells = 3, min_features = 100) {

  cat("  Reading:", h5_path, "\n")

  # -- count matrix --------------------------------------------------------
  mat <- Read10X_h5(h5_path)
  if (is.list(mat)) mat <- mat[["Gene Expression"]]

  # -- feature metadata from HDF5 ------------------------------------------
  #    Some GEO .h5 files contain duplicate gene symbols (e.g. genes present
  #    in both "Gene Expression" and "Antibody Capture" feature types, or
  #    pseudogene entries on multiple strands).  We resolve duplicates by:
  #      1. Preferring "Gene Expression" rows over other feature types.
  #      2. For any remaining duplicates, keeping the first occurrence.
  #    This mirrors how Read10X_h5() itself handles such files.
  ens_map <- tryCatch({
    h5     <- hdf5r::H5File$new(h5_path, mode = "r")
    ids    <- h5[["matrix/features/id"]][]
    syms   <- h5[["matrix/features/name"]][]
    types  <- h5[["matrix/features/feature_type"]][]
    genome <- h5[["matrix/features/genome"]][]
    h5$close_all()

    df <- data.frame(
      ensembl      = ids,
      symbol       = syms,
      feature_type = types,
      genome       = genome,
      stringsAsFactors = FALSE
    )

    # Step 1: sort so "Gene Expression" rows come first
    df <- df[order(df$feature_type != "Gene Expression"), ]

    # Step 2: keep only the first occurrence of each symbol
    df <- df[!duplicated(df$symbol), ]

    # Report any symbols that were resolved
    n_dupes <- length(ids) - nrow(df)
    if (n_dupes > 0)
      cat("  [INFO] Resolved", n_dupes, "duplicate feature symbol(s) in HDF5 metadata.\n")

    row.names(df) <- df$symbol
    df
  }, error = function(e) {
    cat("  [WARN] Could not read HDF5 feature metadata:", e$message, "\n")
    NULL
  })

  # -- Seurat object -------------------------------------------------------
  obj <- CreateSeuratObject(
    counts       = mat,
    project      = project_name,
    min.cells    = min_cells,
    min.features = min_features
  )

  # NOTE: We do NOT write ens_map into the Assay slot here.
  #   Seurat v4 (@meta.features) and v5 (@meta.data on Assay5) both fail
  #   during merge() when these slots are overwritten with custom data because
  #   merge tries to rbind assay meta.data across samples and trips on
  #   mismatched dimensions.  Instead, ens_map is returned alongside the
  #   object and attached to the *merged* object's @misc after merging.

  # Diagnostic summary
  genes <- rownames(obj)
  cat("  Genes:         ", length(genes), "\n")
  cat("  Cells:         ", ncol(obj), "\n")
  cat("  First 5 genes: ", paste(head(genes, 5), collapse = ", "), "\n")
  cat("  MT genes:      ", sum(grepl("^MT-", genes)), "\n\n")

  # Return both the Seurat object and the feature map as a named list
  return(list(obj = obj, ens_map = ens_map))
}

# ---------------------------------------------------------------------------
# 5. Load all samples
# ---------------------------------------------------------------------------
cat("\n=== Step 2: Loading and creating Seurat objects ===\n")

seurat_list  <- list()
ens_map_list <- list()   # parallel list; consolidated into @misc after merge

for (name in names(neut_files)) {
  dest <- file.path(raw_data_dir, paste0(name, ".h5"))

  if (!file.exists(dest)) {
    warning(paste("File not found for", name, "- skipping."))
    next
  }

  cat("Processing", name, "...\n")
  result <- load_h5_seurat(
    h5_path      = dest,
    project_name = "Healthy_Neutrophils"
  )
  seurat_list[[name]]  <- result$obj
  ens_map_list[[name]] <- result$ens_map
}

# ---------------------------------------------------------------------------
# 6. Merge into one neutrophil object and join layers
# ---------------------------------------------------------------------------
if (length(seurat_list) == 0) stop("No samples were loaded. Aborting.")

cat("=== Step 3: Merging Seurat objects ===\n")
if (length(seurat_list) > 1) {
  neut_obj <- merge(
    seurat_list[[1]],
    y            = seurat_list[-1],
    add.cell.ids = names(seurat_list)
  )
} else {
  neut_obj <- seurat_list[[1]]
}

cat("Joining layers...\n")
neut_obj <- JoinLayers(neut_obj)

# Consolidate per-sample feature maps into one data frame covering all genes
# in the merged object, then store in @misc (merge-safe; works in v4 & v5).
non_null_maps <- Filter(Negate(is.null), ens_map_list)
if (length(non_null_maps) > 0) {
  combined_map <- do.call(rbind, non_null_maps)
  combined_map <- combined_map[!duplicated(combined_map$ensembl), ]
  merged_genes <- rownames(neut_obj)
  combined_map <- combined_map[
    intersect(merged_genes, rownames(combined_map)), , drop = FALSE
  ]
  neut_obj@misc[["feature_metadata"]] <- combined_map
  cat("Feature metadata stored in @misc$feature_metadata (",
      nrow(combined_map), "genes mapped)\n")
}

cat("\n=== Merged Neutrophil Object ===\n")
print(neut_obj)

# ---------------------------------------------------------------------------
# 7. Save processed object
# ---------------------------------------------------------------------------
output_rds <- file.path(processed_data_dir, "GSE188288_neutrophils.rds")
cat("\nSaving to", output_rds, "...\n")
saveRDS(neut_obj, file = output_rds)

# ---------------------------------------------------------------------------
# 8. Gene-symbol overlap check against GSE244589_backbone.rds
#    Mirrors the check in download_healthy_wb.R
# ---------------------------------------------------------------------------
cat("\n=== Step 4: Gene ID format & overlap check vs. MPN backbone ===\n")

mpn_rds <- file.path(processed_data_dir, "GSE244589_backbone.rds")

if (file.exists(mpn_rds)) {
  cat("Loading MPN backbone for overlap check...\n")
  mpn_backbone <- readRDS(mpn_rds)

  mpn_genes  <- rownames(mpn_backbone)
  neut_genes <- rownames(neut_obj)

  cat("First 5 MPN backbone genes:  ", paste(head(mpn_genes,  5), collapse = ", "), "\n")
  cat("First 5 Neutrophil genes:    ", paste(head(neut_genes, 5), collapse = ", "), "\n")

  common <- intersect(mpn_genes, neut_genes)
  pct    <- round(length(common) / min(length(mpn_genes), length(neut_genes)) * 100, 1)

  cat("\nOverlap:", length(common), "of",
      min(length(mpn_genes), length(neut_genes)), "genes (", pct, "%)\n")

  if (pct < 50) {
    warning("Low gene overlap (<50%). Check whether both datasets use the same gene ID format (HGNC symbols vs Ensembl IDs).")
  }
} else {
  cat("MPN backbone RDS not found at", mpn_rds, "- skipping overlap check.\n")
  cat("Run src/download_gse244589.R first to generate it.\n")
}

cat("\nDone!\n")
