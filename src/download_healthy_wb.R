#!/usr/bin/env Rscript

# download_healthy_wb.R
# Downloads ACK-lysed whole-blood single-cell data from GSE174072 (Wilk lab).
# These RDS files store a list with slots: exon, intron, spanning.
# We extract the exon slot only and merge into a single Seurat object.
# A gene symbol overlap check against mpn_backbone is run at the end.

# Ensure required libraries are loaded
if (!requireNamespace("Seurat",  quietly = TRUE)) stop("Package 'Seurat' is required.")
if (!requireNamespace("R.utils", quietly = TRUE)) stop("Package 'R.utils' is required.")

library(Seurat)
library(R.utils)

# ---------------------------------------------------------------------------
# 1. Explicit per-sample HTTPS URLs
#    (HTTPS required for R download.file compatibility; ftp:// can stall)
# ---------------------------------------------------------------------------
ack_files <- list(
  HIP002_1 = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5285nnn/GSM5285694/suppl/GSM5285694_ACK_cell.counts.matrices.rds.gz",
  HIP002_2 = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5285nnn/GSM5285706/suppl/GSM5285706_HIP002_ACK_cell.counts.matrices.rds.gz",
  HIP015   = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5285nnn/GSM5285708/suppl/GSM5285708_HIP015_ACK_cell.counts.matrices.rds.gz",
  HIP022   = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5285nnn/GSM5285710/suppl/GSM5285710_HIP022_ACK_cell.counts.matrices.rds.gz",
  HIP046   = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5285nnn/GSM5285711/suppl/GSM5285711_HIP046_ACK_cell.counts.matrices.rds.gz"
)

# Define output directories relative to project root
raw_data_dir       <- file.path("data", "00_raw",       "GSE174072")
processed_data_dir <- file.path("data", "01_processed")

dir.create(raw_data_dir,       recursive = TRUE, showWarnings = FALSE)
dir.create(processed_data_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 2. Download to disk first (critical: R cannot stream-decompress from URL)
# ---------------------------------------------------------------------------
cat("=== Step 1: Downloading raw files ===\n")
for (name in names(ack_files)) {
  dest <- file.path(raw_data_dir, paste0(name, "_raw.rds.gz"))
  if (!file.exists(dest)) {
    cat("Downloading", name, "...\n")
    tryCatch(
      download.file(ack_files[[name]], destfile = dest, mode = "wb", quiet = FALSE),
      error = function(e) cat("ERROR downloading", name, ":", e$message, "\n")
    )
  } else {
    cat("Skipping", name, "- already downloaded.\n")
  }
}

# ---------------------------------------------------------------------------
# 3. Helper: gunzip to a temp file, then readRDS
#    readRDS() alone cannot handle double-extension .rds.gz from GEO
# ---------------------------------------------------------------------------
load_rds_gz <- function(filepath) {
  tmp <- tempfile(fileext = ".rds")
  R.utils::gunzip(filepath, destname = tmp, overwrite = TRUE, remove = FALSE)
  obj <- readRDS(tmp)
  file.remove(tmp)
  return(obj)
}

# ---------------------------------------------------------------------------
# 4. Load all 5 samples, extracting the exon slot only
#    Wilk lab Seq-Well format stores: list(exon = dgCMatrix, intron = ..., spanning = ...)
# ---------------------------------------------------------------------------
cat("\n=== Step 2: Loading and inspecting samples ===\n")
ack_names   <- names(ack_files)
seurat_list <- list()

for (name in ack_names) {
  dest <- file.path(raw_data_dir, paste0(name, "_raw.rds.gz"))

  if (!file.exists(dest)) {
    warning(paste("File not found for", name, "- skipping."))
    next
  }

  cat("Processing", name, "...\n")
  raw <- load_rds_gz(dest)

  # -- Inspect on first sample so user can verify structure --
  if (name == ack_names[1]) {
    cat("  Class:", class(raw), "\n")
    if (is.list(raw)) {
      cat("  Slots:", paste(names(raw), collapse = ", "), "\n")
      for (s in names(raw)) cat("  ", s, "dims:", dim(raw[[s]]), "\n")
    }
  }

  # Extract exon counts (the only slot used for gene expression)
  exon_counts <- raw[["exon"]]
  cat("  Exon dims:", dim(exon_counts), "\n")
  cat("  First 3 genes:    ", paste(head(rownames(exon_counts), 3), collapse = ", "), "\n")
  cat("  First 3 barcodes: ", paste(head(colnames(exon_counts), 3), collapse = ", "), "\n\n")

  seurat_list[[name]] <- CreateSeuratObject(
    counts       = exon_counts,
    project      = "Healthy_WB",
    min.cells    = 0,   # Retain all genes; apply filters after merge
    min.features = 0
  )
}

# ---------------------------------------------------------------------------
# 5. Merge into one whole-blood object and join layers
# ---------------------------------------------------------------------------
if (length(seurat_list) == 0) stop("No samples were loaded. Aborting.")

cat("=== Step 3: Merging Seurat objects ===\n")
if (length(seurat_list) > 1) {
  healthy_wb <- merge(
    seurat_list[[1]],
    y           = seurat_list[-1],
    add.cell.ids = names(seurat_list)
  )
} else {
  healthy_wb <- seurat_list[[1]]
}

cat("Joining layers...\n")
healthy_wb <- JoinLayers(healthy_wb)

cat("\n=== Merged Whole-Blood Object ===\n")
print(healthy_wb)

# ---------------------------------------------------------------------------
# 6. Save processed object
# ---------------------------------------------------------------------------
output_rds <- file.path(processed_data_dir, "GSE174072_healthy_wb.rds")
cat("\nSaving to", output_rds, "...\n")
saveRDS(healthy_wb, file = output_rds)

# ---------------------------------------------------------------------------
# 7. Gene symbol overlap check against mpn_backbone
#    Requires mpn_backbone.rds to have been produced by download_gse244589.R
# ---------------------------------------------------------------------------
cat("\n=== Step 4: Gene ID format & overlap check vs. MPN backbone ===\n")

mpn_rds <- file.path(processed_data_dir, "GSE244589_backbone.rds")

if (file.exists(mpn_rds)) {
  cat("Loading MPN backbone for overlap check...\n")
  mpn_backbone <- readRDS(mpn_rds)

  mpn_genes    <- rownames(mpn_backbone)
  neutro_genes <- rownames(healthy_wb)

  cat("First 5 MPN genes:        ", paste(head(mpn_genes,    5), collapse = ", "), "\n")
  cat("First 5 Whole-blood genes:", paste(head(neutro_genes, 5), collapse = ", "), "\n")

  common_genes <- intersect(mpn_genes, neutro_genes)
  pct <- round(length(common_genes) / min(length(mpn_genes), length(neutro_genes)) * 100, 1)

  cat("\nOverlap:", length(common_genes), "of",
      min(length(mpn_genes), length(neutro_genes)), "genes (", pct, "%)\n")

  if (pct < 50) {
    warning("Low gene overlap (<50%). Check whether both datasets use the same gene ID format (HGNC symbols vs Ensembl IDs).")
  }
} else {
  cat("MPN backbone RDS not found at", mpn_rds, "- skipping overlap check.\n")
  cat("Run src/download_gse244589.R first to generate it.\n")
}

cat("\nDone!\n")
