#!/usr/bin/env Rscript

# download_gse244589.R
# This script downloads single-cell RNA-seq data from GSE244589 (GSM7821298, GSM7821299,
# GSM7821300, GSM7821302, GSM7821304) and compiles them into a merged Seurat object.

# Ensure required libraries are loaded
if (!requireNamespace("Seurat", quietly = TRUE)) {
  stop("Package 'Seurat' is required. Please install it or activate the conda environment.")
}
if (!requireNamespace("R.utils", quietly = TRUE)) {
  stop("Package 'R.utils' is required. Please install it or activate the conda environment.")
}

library(Seurat)
library(R.utils)

# 1. Define the samples you need (Aspirin ET + Healthy Controls)
samples <- list(
  HI105 = "GSM7821298",
  HI108 = "GSM7821299",
  HI111 = "GSM7821300",
  PT139 = "GSM7821302",  # Aspirin-only ET
  PT158 = "GSM7821304"   # Aspirin-only ET
)

# Base GEO HTTPS URL for downloading (using HTTPS is more robust than FTP)
base_url <- "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7821nnn/"

# Define output directories relative to project root
raw_data_dir <- file.path("data", "00_raw", "GSE244589")
processed_data_dir <- file.path("data", "01_processed")

# Ensure output directories exist
dir.create(raw_data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_data_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Function to download and format the 10x files
download_10x <- function(sample_name, gsm_id) {
  # Create a directory for this sample inside raw data
  sample_dir <- file.path(raw_data_dir, sample_name)
  dir.create(sample_dir, showWarnings = FALSE, recursive = TRUE)
  
  # File suffixes required by Seurat's Read10X
  files <- c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
  
  for (f in files) {
    # Construct the HTTPS URL (GEO prefixes the file with the GSM ID and Sample Name)
    geo_file <- paste0(gsm_id, "_", sample_name, "_", f)
    url <- paste0(base_url, gsm_id, "/suppl/", geo_file)
    
    # Destination path: Seurat requires specific generic names to load properly
    dest <- file.path(sample_dir, f)
    
    # Download the file if it doesn't exist already to avoid redundant downloads
    if (!file.exists(dest)) {
      cat("Downloading", f, "for", sample_name, "...\n")
      tryCatch({
        download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
      }, error = function(e) {
        cat("Error downloading", url, ":", e$message, "\n")
      })
    } else {
      cat(f, "for", sample_name, "already exists. Skipping download.\n")
    }
  }
}

# 3. Download the data for all 5 samples
cat("Starting download of single-cell datasets...\n")
for (name in names(samples)) {
  download_10x(name, samples[[name]])
}

# 4. Load everything into Seurat objects and merge them programmatically
seurat_list <- list()
for (name in names(samples)) {
  sample_dir <- file.path(raw_data_dir, name)
  
  # Verify if files exist before trying to load
  required_files <- file.path(sample_dir, c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"))
  if (all(file.exists(required_files))) {
    cat("Loading sample", name, "from", sample_dir, "...\n")
    
    # Read the 10x matrix
    counts <- Read10X(data.dir = sample_dir)
    
    # Determine project name based on sample prefix (HI = Healthy, PT = ET_Aspirin)
    project_name <- if (startsWith(name, "HI")) "Healthy" else "ET_Aspirin"
    
    # Create Seurat Object
    seurat_list[[name]] <- CreateSeuratObject(counts = counts, project = project_name)
  } else {
    warning(paste("Missing files for sample", name, ". Skipping loading."))
  }
}

# 5. Merge into final Seurat object
if (length(seurat_list) > 0) {
  cat("Merging Seurat objects...\n")
  if (length(seurat_list) > 1) {
    mpn_backbone <- merge(
      x = seurat_list[[1]],
      y = seurat_list[-1],
      add.cell.ids = names(seurat_list)
    )
  } else {
    mpn_backbone <- seurat_list[[1]]
  }
  
  # Join layers back into a single unified matrix (required for exports like CIBERSORTx)
  cat("Joining layers...\n")
  mpn_backbone <- JoinLayers(mpn_backbone)

  # Print the final merged object
  print(mpn_backbone)
  
  # Save the merged Seurat object as an RDS file in processed data
  output_rds <- file.path(processed_data_dir, "GSE244589_backbone.rds")
  cat("Saving merged Seurat object to", output_rds, "...\n")
  saveRDS(mpn_backbone, file = output_rds)

  cat("Done!\n")
} else {
  stop("No samples were loaded. Merging aborted.")
}
