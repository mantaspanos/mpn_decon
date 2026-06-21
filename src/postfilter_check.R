#!/usr/bin/env Rscript

# postfilter_check.R
# Two post-filtering checks to run on the final filtered/decontaminated objects
# BEFORE merging, following the same conventions as qc_gse188288.R and qc_gse244589.R.
#
# Check 1: Per-sample cell count balance in the filtered GSE244589 backbone.
#   Verifies the nFeature_RNA >= 700 floor did not disproportionately hollow
#   out any one donor or condition.
#
# Check 2: Gene overlap between the two FINAL objects:
#   - data/01_processed/GSE244589_backbone_filtered.rds
#   - data/01_processed/GSE188288_neutrophils_decontaminated.rds
#   ...with explicit flagging of exhaustion and lineage marker genes that fall
#   outside the shared gene set (annotation-vintage mismatch risk).
#
# Outputs (all under results/):
#   results/tables/GSE244589_postfilter_sample_counts.csv  – per-donor pre/post counts
#   results/tables/postfilter_gene_overlap_summary.csv     – overlap counts summary
#   results/tables/postfilter_marker_audit.csv             – per-marker shared/absent status
#
# Run from project root:
#   Rscript src/postfilter_check.R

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

# ---------------------------------------------------------------------------
# 1. Paths
# ---------------------------------------------------------------------------
processed_data_dir <- file.path("data", "01_processed")
figures_dir        <- file.path("results", "figures")
tables_dir         <- file.path("results", "tables")

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir,  recursive = TRUE, showWarnings = FALSE)

backbone_raw_rds  <- file.path(processed_data_dir, "GSE244589_backbone.rds")
backbone_filt_rds <- file.path(processed_data_dir, "GSE244589_backbone_filtered.rds")
neut_decon_rds    <- file.path(processed_data_dir, "GSE188288_neutrophils_decontaminated.rds")

for (f in c(backbone_filt_rds, neut_decon_rds)) {
  if (!file.exists(f)) stop("Required RDS not found: ", f)
}

# ===========================================================================
# CHECK 1: Per-sample cell count balance (GSE244589 backbone)
# ===========================================================================
cat("=== Check 1: Per-sample cell count balance (GSE244589 backbone) ===\n")

backbone_filt <- readRDS(backbone_filt_rds)
cat("Loaded filtered backbone:", ncol(backbone_filt), "cells x", nrow(backbone_filt), "genes\n")
cat("Samples (orig.ident):", paste(unique(backbone_filt$orig.ident), collapse = ", "), "\n\n")

# Extract sample IDs from barcode prefix (mirrors qc_gse244589.R logic)
meta_filt            <- backbone_filt@meta.data
meta_filt$sample_id  <- sapply(strsplit(rownames(meta_filt), "_"), `[`, 1)
if (length(unique(meta_filt$sample_id)) == 1 &&
    unique(meta_filt$sample_id)[1] == rownames(meta_filt)[1]) {
  meta_filt$sample_id <- meta_filt$orig.ident
}

post_counts <- as.data.frame(table(Sample = meta_filt$sample_id))
colnames(post_counts)[2] <- "Cells_post_filter"

# If raw object exists, compare pre vs post
if (file.exists(backbone_raw_rds)) {
  backbone_raw    <- readRDS(backbone_raw_rds)
  meta_raw        <- backbone_raw@meta.data
  meta_raw$sample_id <- sapply(strsplit(rownames(meta_raw), "_"), `[`, 1)
  if (length(unique(meta_raw$sample_id)) == 1 &&
      unique(meta_raw$sample_id)[1] == rownames(meta_raw)[1]) {
    meta_raw$sample_id <- meta_raw$orig.ident
  }
  pre_counts <- as.data.frame(table(Sample = meta_raw$sample_id))
  colnames(pre_counts)[2] <- "Cells_pre_filter"

  sample_counts             <- merge(pre_counts, post_counts, by = "Sample")
  sample_counts$Removed     <- sample_counts$Cells_pre_filter - sample_counts$Cells_post_filter
  sample_counts$Pct_removed <- round(sample_counts$Removed / sample_counts$Cells_pre_filter * 100, 1)
} else {
  sample_counts <- post_counts
  cat("[WARN] Raw backbone RDS not found — showing post-filter counts only.\n")
}

cat("--- Per-sample cell counts (pre vs post filter) ---\n")
print(sample_counts, row.names = FALSE)

sample_csv <- file.path(tables_dir, "GSE244589_postfilter_sample_counts.csv")
write.csv(sample_counts, sample_csv, row.names = FALSE)
cat("\nSaved to", sample_csv, "\n")

# Flag imbalance: warn if any sample lost cells at > 1.5x the median removal rate
if ("Pct_removed" %in% colnames(sample_counts)) {
  med_pct <- median(sample_counts$Pct_removed)
  flagged  <- sample_counts[sample_counts$Pct_removed > med_pct * 1.5, ]
  if (nrow(flagged) > 0) {
    cat("\n[WARN] Samples with removal rate > 1.5x median (", med_pct, "%):\n")
    print(flagged, row.names = FALSE)
  } else {
    cat("\n[OK] Cell loss is balanced across all samples (median removal:", med_pct, "%)\n")
  }
}

# ===========================================================================
# CHECK 2: Gene overlap between the two FINAL objects
# ===========================================================================
cat("\n\n=== Check 2: Gene overlap between final filtered objects ===\n")

neutrophils   <- readRDS(neut_decon_rds)
cat("Loaded decontaminated neutrophils:", ncol(neutrophils), "cells x", nrow(neutrophils), "genes\n\n")

backbone_genes <- rownames(backbone_filt)
neut_genes     <- rownames(neutrophils)

shared   <- intersect(backbone_genes, neut_genes)
only_bb  <- setdiff(backbone_genes, neut_genes)
only_nt  <- setdiff(neut_genes, backbone_genes)

cat("--- Gene set sizes ---\n")
cat("Backbone genes:     ", length(backbone_genes), "\n")
cat("Neutrophil genes:   ", length(neut_genes), "\n")
cat("Shared genes:       ", length(shared),
    sprintf("(%.1f%% of backbone, %.1f%% of neutrophil)",
            length(shared) / length(backbone_genes) * 100,
            length(shared) / length(neut_genes) * 100), "\n")
cat("Only in backbone:   ", length(only_bb), "\n")
cat("Only in neutrophil: ", length(only_nt), "\n")

overlap_summary <- data.frame(
  metric = c("backbone_genes", "neutrophil_genes", "shared_genes",
             "only_in_backbone", "only_in_neutrophil",
             "pct_shared_of_backbone", "pct_shared_of_neutrophil"),
  value  = c(length(backbone_genes), length(neut_genes), length(shared),
             length(only_bb), length(only_nt),
             round(length(shared) / length(backbone_genes) * 100, 2),
             round(length(shared) / length(neut_genes) * 100, 2))
)
overlap_csv <- file.path(tables_dir, "postfilter_gene_overlap_summary.csv")
write.csv(overlap_summary, overlap_csv, row.names = FALSE)
cat("\nSaved overlap summary to", overlap_csv, "\n")

# ---------------------------------------------------------------------------
# Marker audit: exhaustion, lineage, and control genes
# ---------------------------------------------------------------------------
cat("\n--- Exhaustion & key lineage marker audit ---\n")

markers_of_interest <- list(
  CD8_exhaustion  = c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "TOX2",
                      "ENTPD1", "CTLA4", "CD244", "PRDM1"),
  CD8_effector    = c("TBX21", "EOMES", "GZMB", "GZMK", "PRF1", "IFNG"),
  CD8_memory      = c("TCF7", "CCR7", "SELL"),
  Neutrophil_id   = c("ELANE", "MPO", "CXCR2", "S100A8", "S100A9", "LCN2"),
  Monocyte        = c("CD14", "FCGR3A", "CSF1R"),
  T_cell          = c("CD3G", "CD3E", "CD8A", "CD4"),
  RBC             = c("HBA2", "HBB"),
  Ribosomal_flag  = c("RPS8", "RPL13")
)

all_markers <- unlist(markers_of_interest)
marker_group <- rep(names(markers_of_interest), lengths(markers_of_interest))

audit <- data.frame(
  Gene         = all_markers,
  Group        = marker_group,
  In_backbone  = all_markers %in% backbone_genes,
  In_neutrophil = all_markers %in% neut_genes,
  row.names    = NULL
)
audit$Status <- ifelse(
  audit$In_backbone & audit$In_neutrophil, "SHARED",
  ifelse(audit$In_backbone & !audit$In_neutrophil, "BACKBONE ONLY",
  ifelse(!audit$In_backbone & audit$In_neutrophil, "NEUTROPHIL ONLY", "ABSENT IN BOTH"))
)

cat("\n")
print(audit[, c("Group", "Gene", "Status")], row.names = FALSE)

audit_csv <- file.path(tables_dir, "postfilter_marker_audit.csv")
write.csv(audit, audit_csv, row.names = FALSE)
cat("\nSaved marker audit to", audit_csv, "\n")

# Specifically flag any exhaustion markers not shared
missing_tex <- audit[audit$Group == "CD8_exhaustion" & audit$Status != "SHARED", ]
if (nrow(missing_tex) > 0) {
  cat("\n[WARN] Exhaustion markers NOT shared between both datasets:\n")
  print(missing_tex[, c("Gene", "Status")], row.names = FALSE)
  cat("  --> These will be lost after intersection-based merging.\n")
  cat("  --> Investigate annotation vintage (Cell Ranger 2.1.0 vs 4.0.0 GTF mismatch).\n")
} else {
  cat("\n[OK] All core CD8 exhaustion markers are present in both datasets.\n")
}

cat("\nDone!\n")
