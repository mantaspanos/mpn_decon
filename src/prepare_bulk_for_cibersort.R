################################################################################
# prepare_bulk_for_cibersort.R
#
# Purpose : Prepare the combined MPN legacy microarray cohorts (GSE26049,
#            GSE61629, GSE57793) for CIBERSORTx High-Resolution deconvolution.
#
# Key design decisions (updated from prepare_MPN_data.Rmd):
#   1. Joint RMA normalisation across all three cohorts simultaneously.
#      Because all three datasets come from the same Danish clinical group,
#      use the same PaxGene RNA protocol, and run on the identical Affymetrix
#      HG-U133 Plus 2.0 platform, a single joint RMA adequately harmonises the
#      technical variation between studies.  No ComBat is applied.
#
#   2. NO ComBat / batch correction before deconvolution.
#      ComBat shifts gene expression means/variances across batches, which
#      destroys the linear ratios between genes that CIBERSORTx relies on to
#      solve its deconvolution equations.  CIBERSORTx's own internal S-Mode
#      batch correction handles the residual batch effect between the
#      microarray mixture and the scRNA-seq reference.
#
#   3. Back-transform from log2 to linear space (2^x).
#      RMA outputs are strictly log2-transformed.  CIBERSORTx requires non-log,
#      linear-space data.  Failing to back-transform causes massive under-
#      estimation of cell-type fractions.
#
#   4. Treated samples are excluded BEFORE any downstream analysis (defined
#      explicitly below), exactly as in the original Rmd.
#
#   5. NO age regression before deconvolution.
#      Age and T-cell exhaustion/inflammaging are biologically correlated.
#      Regressing out age at the expression level would erase the very signal
#      we are looking for.  Age is included as a covariate in the final
#      statistical models AFTER CIBERSORTx and GSVA are complete.
#
# Output : results/tables/MPN_bulk_linear_CIBERSORTx_input.txt
#          - First column  : GeneSymbol (HGNC)
#          - Remaining cols: one column per sample (CEL filename stub)
#          - Values        : linear (non-log) RMA-normalised intensities
#
# Author : Panagiotis Mantas
# Updated: 2026-06-28
################################################################################


# ── 0. Libraries ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(affy)            # ReadAffy, rma, exprs
  library(hgu133plus2.db)  # Affymetrix HG-U133 Plus 2.0 annotation
  library(AnnotationDbi)   # select(), keys()
  library(genefilter)      # findLargest()
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
})


# ── 1. Paths ──────────────────────────────────────────────────────────────────

# All three GSE cohorts' CEL files must be placed in this single directory.
# Download instructions:
#   GSE26049  → https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26049
#   GSE61629  → https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61629
#   GSE57793  → https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57793
#
# All .CEL.gz files from all three accessions go into the same folder.
# affy::ReadAffy() will decompress .gz files automatically if needed.

CEL_DIR    <- "data/00_raw/MPN_microarray_CEL"
OUTPUT_DIR <- "results/tables"
OUTPUT_FILE <- file.path(OUTPUT_DIR, "MPN_bulk_linear_CIBERSORTx_input.txt")

# Create output dir if absent
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)


# ── 2. Treated-sample exclusion lists (from original Rmd) ────────────────────
#
# These samples received cytoreductive therapy and must be excluded to keep
# the analysis restricted to treatment-naïve or aspirin-only patients.

treated_dt1 <- c(
  "PV_a_16", "PV_a_19", "PV_a_34", "PV_a_38",
  "ET_a_70", "PV_a_98", "ET_a_181", "ET_a_196"
)

treated_dt2 <- c(
  "ET_b_246_E2_57",  "ET_b_252_A2_29",  "ET_b_255_C2",     "ET_b_267_H2",
  "ET_b_273_G2_10",  "ET_b_347_N2_3",   "ET_b_414_AB2_15", "ET_b_470_AF2_1",
  "PMF_b_295_J2_69", "PMF_b_369_AA2_23","PMF_b_450_V2_64", "PMF_b_496_AE2_12",
  "PV_b_250_D2_88",  "PV_b_275_K2_21",  "PV_b_314_O2_93",  "PV_b_316_B2_17",
  "PV_b_319_P2_91",  "PV_b_328_F2_14",  "PV_b_330_R2_1",   "PV_b_338_L2_27",
  "PV_b_356_Q2_64",  "PV_b_357_U2_18",  "PV_b_373_M2_88",  "PV_b_385_S2_22",
  "PV_b_405_Z2_17",  "PV_b_417_X2_18",  "PV_b_467_T2_12",  "PV_b_482_I2_74",
  "PV_b_490_AD2_85", "PV_b_497_Y2_7",   "PV_b_504_AG2_7",  "PV_b_507_AC2_19",
  "PV_b_510_AH2_23"
)

treated_dt3 <- c(
  "ET_c_220",  "ET_c_244",  "ET_c_432",  "ET_c_603",  "ET_c_769",
  "ET_c_774",  "ET_c_776",  "ET_c_784",  "ET_c_797",  "ET_c_810",
  "ET_c_831",  "ET_c_839",  "ET_c_847",  "ET_c_850",  "ET_c_858",
  "ET_c_875",  "ET_c_877",  "ET_c_886",  "ET_c_899",
  "PMF_c_703", "PMF_c_708", "PMF_c_714", "PMF_c_722", "PMF_c_745",
  "PMF_c_892", "PMF_c_904", "PMF_c_936", "PMF_c_938", "PMF_c_940",
  "PMF_c_951",
  "PV_c_221",  "PV_c_247",  "PV_c_248",  "PV_c_254",  "PV_c_299",
  "PV_c_400",  "PV_c_754",  "PV_c_757",  "PV_c_759",  "PV_c_764",
  "PV_c_765",  "PV_c_781",  "PV_c_793",  "PV_c_801",  "PV_c_805",
  "PV_c_818",  "PV_c_820",  "PV_c_824",  "PV_c_835",  "PV_c_844",
  "PV_c_848",  "PV_c_849",  "PV_c_853",  "PV_c_860",  "PV_c_861",
  "PV_c_881",  "PV_c_885"
)

# Build the full .CEL name list to drop
treated_samples <- paste0(c(treated_dt1, treated_dt2, treated_dt3), ".CEL")
cat(sprintf("Total treated samples to exclude: %d\n", length(treated_samples)))


# ── 3. Joint RMA normalisation (all three cohorts in one run) ─────────────────
#
# IMPORTANT: All CEL files from GSE26049, GSE61629, and GSE57793 must be in
# CEL_DIR together.  ReadAffy() reads them all at once so that RMA's
# quantile-normalisation step uses the combined empirical distribution,
# effectively harmonising the three studies without any batch correction step.
# This is the correct and principled approach when:
#   (a) the same platform is used across all studies, and
#   (b) you have raw CEL files (not already-processed data).

cat("Reading CEL files from:", CEL_DIR, "\n")
raw_data <- ReadAffy(celfile.path = CEL_DIR, cdfname = "hgu133plus2")

cat("Running joint RMA normalization across all", ncol(raw_data), "arrays...\n")
rma_eset  <- rma(raw_data)               # Output is log2-scale
exprs_log2 <- exprs(rma_eset)            # probes × samples, log2 values
cat(sprintf("RMA matrix dimensions: %d probes × %d samples\n",
            nrow(exprs_log2), ncol(exprs_log2)))


# ── 4. Remove treated samples ─────────────────────────────────────────────────

# Sample names in the RMA matrix are the CEL filenames
in_matrix   <- colnames(exprs_log2)
to_drop     <- treated_samples[treated_samples %in% in_matrix]
not_found   <- treated_samples[!treated_samples %in% in_matrix]

if (length(not_found) > 0) {
  warning("The following treated samples were NOT found in the RMA matrix ",
          "(possibly already absent from CEL_DIR):\n",
          paste(not_found, collapse = ", "))
}

exprs_log2 <- exprs_log2[ , !in_matrix %in% to_drop]
cat(sprintf("After removing %d treated samples: %d samples remain\n",
            length(to_drop), ncol(exprs_log2)))


# ── 5. Probeset → gene symbol annotation ─────────────────────────────────────
#
# Map Affymetrix probe IDs to HGNC gene symbols using hgu133plus2.db.
# For probes without a mapped symbol (or NA symbol), we discard them.
# This is equivalent to the Fastbio approach of dropping ENSG with no HGNC.

all_probe_ids <- rownames(exprs_log2)

symb <- AnnotationDbi::select(
  hgu133plus2.db,
  keys    = all_probe_ids,
  columns = c("SYMBOL", "PROBEID", "ENTREZID"),
  keytype = "PROBEID"
)

# Keep only rows with a valid, non-empty symbol
symb <- symb[!is.na(symb$SYMBOL) & symb$SYMBOL != "", ]
symb <- symb[!duplicated(symb$PROBEID), ]

probes_with_symbol <- symb$PROBEID
probes_without     <- all_probe_ids[!all_probe_ids %in% probes_with_symbol]
cat(sprintf("Probes with HGNC symbol: %d  |  Without: %d (removed)\n",
            length(probes_with_symbol), length(probes_without)))


# ── 6. One probeset per gene (keep the probe with the highest median signal) ──
#
# Strategy (from Fastbio): when multiple probes map to the same gene, keep the
# one with the highest median expression across all samples.
# This is biologically preferable to summing (which would inflate expression)
# and equivalent to findLargest() from genefilter but works robustly with the
# full multi-GSE matrix.

exprs_annotated <- exprs_log2[probes_with_symbol, ] %>%
  as.data.frame() %>%
  rownames_to_column("PROBEID") %>%
  left_join(symb[, c("PROBEID", "SYMBOL")], by = "PROBEID") %>%
  # Compute per-probe median across all samples (used for dedup selection)
  mutate(probe_median = apply(dplyr::select(., -PROBEID, -SYMBOL), 1, median)) %>%
  # For each gene, keep the probe with the highest median (Fastbio slice_max approach)
  group_by(SYMBOL) %>%
  slice_max(probe_median, with_ties = FALSE) %>%
  ungroup() %>%
  # Clean up: drop the helper columns, make SYMBOL the first column
  dplyr::select(-PROBEID, -probe_median) %>%
  rename(GeneSymbol = SYMBOL) %>%
  relocate(GeneSymbol)

cat(sprintf("Unique genes after deduplication: %d\n", nrow(exprs_annotated)))


# ── 7. CRITICAL: Back-transform from log2 to linear space (2^x) ───────────────
#
# CIBERSORTx solves a linear system of equations.  Giving it log2-transformed
# values violates the linear additivity assumption (a mixture of two cell types
# at equal proportions should have expression = (A + B) / 2, not
# (log2(A) + log2(B)) / 2).  The result is massive under-estimation of cell
# fractions.
#
# We apply 2^x ONLY to the numeric expression columns, leaving GeneSymbol alone.
# DO NOT apply any further normalisation, scaling, or transformation after this.

expr_cols   <- setdiff(colnames(exprs_annotated), "GeneSymbol")
exprs_linear <- exprs_annotated
exprs_linear[, expr_cols] <- 2^exprs_annotated[, expr_cols]

cat("Back-transformation complete. Expression values are now in linear space.\n")
cat(sprintf("Expression range: [%.2f, %.2f]\n",
            min(as.matrix(exprs_linear[, expr_cols])),
            max(as.matrix(exprs_linear[, expr_cols]))))


# ── 8. Clean up column names (strip .CEL suffix) ──────────────────────────────
#
# CIBERSORTx will use the column headers as sample IDs.
# Strip the trailing ".CEL" so names are readable (e.g., "ET_a_1" not "ET_a_1.CEL").

colnames(exprs_linear) <- c("GeneSymbol",
                             gsub("\\.CEL$", "", colnames(exprs_linear)[-1]))


# ── 9. Quality-control checks ─────────────────────────────────────────────────

# 9a. Check for zero-sum rows (no expression across all samples)
zero_sum_rows <- rowSums(exprs_linear[, -1] == 0) == ncol(exprs_linear) - 1
if (any(zero_sum_rows)) {
  cat(sprintf("WARNING: %d genes have all-zero expression. Removing.\n",
              sum(zero_sum_rows)))
  exprs_linear <- exprs_linear[!zero_sum_rows, ]
} else {
  cat("No all-zero rows detected.\n")
}

# 9b. Check for remaining duplicate GeneSymbols (should be none after step 6)
dup_symbols <- exprs_linear$GeneSymbol[duplicated(exprs_linear$GeneSymbol)]
if (length(dup_symbols) > 0) {
  warning(sprintf("%d duplicate GeneSymbols remain: %s",
                  length(dup_symbols), paste(dup_symbols[1:min(5, length(dup_symbols))], collapse = ", ")))
} else {
  cat("No duplicate GeneSymbols detected.\n")
}

# 9c. Final dimensions
cat(sprintf("\nFinal CIBERSORTx input matrix: %d genes × %d samples\n",
            nrow(exprs_linear), ncol(exprs_linear) - 1))

# 9d. Print sample-group breakdown
sample_ids <- colnames(exprs_linear)[-1]
batch_tag  <- dplyr::case_when(
  grepl("_a_",  sample_ids) | grepl("^Ctrl", sample_ids) & !grepl("_b_|_c_", sample_ids) ~ "GSE26049 (dt1)",
  grepl("_b_",  sample_ids) ~ "GSE61629 (dt2)",
  grepl("_c_",  sample_ids) ~ "GSE57793 (dt3)",
  TRUE ~ "Unknown"
)
disease_tag <- dplyr::case_when(
  grepl("^Ctrl", sample_ids) ~ "Control",
  grepl("^ET",   sample_ids) ~ "ET",
  grepl("^PV",   sample_ids) ~ "PV",
  grepl("^PMF",  sample_ids) ~ "PMF",
  TRUE ~ "Unknown"
)

sample_summary <- data.frame(SampleID = sample_ids, Cohort = batch_tag, Disease = disease_tag)
print(table(sample_summary$Cohort, sample_summary$Disease))


# ── 10. Export for CIBERSORTx ─────────────────────────────────────────────────
#
# CIBERSORTx mixture file format requirements:
#   • Tab-delimited text file
#   • First column header: "GeneSymbol"
#   • Values: non-log, linear-space expression
#   • No row names (the GeneSymbol column IS the row identifier)
#   • No quotation marks around values

write.table(
  x         = exprs_linear,
  file      = OUTPUT_FILE,
  sep       = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote     = FALSE
)

cat(sprintf("\nCIBERSORTx input file written to:\n  %s\n", OUTPUT_FILE))
cat("\n── Upload instructions ──────────────────────────────────────────────────\n")
cat("1. Go to https://cibersortx.stanford.edu/\n")
cat("2. 'Impute Cell Fractions' → Mixture file: ", basename(OUTPUT_FILE), "\n")
cat("3. scRNA-Seq reference: CIBERSORTx_scRNA_reference.txt (from Phase 1)\n")
cat("4. Enable S-Mode batch correction (handles microarray vs scRNA mismatch)\n")
cat("5. DISABLE quantile normalisation (data is already RMA-normalised)\n")
cat("6. For High-Resolution mode: select 'Impute Cell Expression'\n")


# ── 11. Also save the metadata table for downstream use ──────────────────────
#
# This will be used AFTER CIBERSORTx to join with cell fraction scores and
# run statistical models including age as covariate.
# NOTE: Age regression must NOT be applied to the expression matrix above.
#       It is applied here only to enable downstream model.matrix() usage.

metadata_out <- sample_summary %>%
  mutate(
    Batch = Cohort,
    # Extract numeric sample ID where possible for matching to clinical data
    NumericID = str_extract(SampleID, "\\d+(?:_\\d+)?$")
  )

meta_file <- file.path(OUTPUT_DIR, "MPN_bulk_sample_metadata.txt")
write.table(metadata_out, file = meta_file,
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
cat(sprintf("Sample metadata written to:\n  %s\n", meta_file))


# ── 12. REMINDER: Post-deconvolution age adjustment ──────────────────────────
#
# After running CIBERSORTx and GSVA, age correction goes into the STATISTICAL
# MODEL, NOT into the expression matrix.  Example:
#
#   library(lme4)
#   # Model: exhaustion score ~ MPN subtype + age + sex + (1 | cohort)
#   fit <- lm(Exhaustion_GSVA ~ Disease + Age + Sex + Cohort,
#             data = cibersort_gsva_combined)
#   summary(fit)
#
# This preserves the biological signal of inflammaging within the expression
# data while correctly adjusting for it in the final statistical inference.

cat("\n── REMINDER ─────────────────────────────────────────────────────────────\n")
cat("Age regression must be done AFTER CIBERSORTx + GSVA.\n")
cat("Include Age, Sex, and Cohort as covariates in lm() / lmer().\n")
cat("Do NOT apply any expression-level age correction before deconvolution.\n")
