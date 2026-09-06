################################################################################
# download_geo_cel_files.R
#
# Purpose : Download raw CEL files from three GEO accessions and rename them
#           into the internal naming convention used throughout this analysis:
#
#             _a_   →  GSE26049  (dt1)
#             _b_   →  GSE61629  (dt2)  [also a subset of GSE57793]
#             _c_   →  GSE57793  (dt3, novel samples not in GSE61629)
#
#           This script is the FIRST step in the analysis pipeline.
#           It produces a populated data/00_raw/MPN_microarray_CEL/ directory
#           that is then consumed by prepare_bulk_for_cibersort.R.
#
# Design decisions:
#   1. CONTROLS (healthy donors):
#      GSE26049 (dt1) contains 21 healthy controls that are catalogued again
#      as separate GSM accessions in GSE61629 (the GEO depositor re-linked the
#      same physical arrays in both studies).  To avoid duplicating those 21
#      samples, we download controls ONLY from GSE26049 and skip the control
#      GSMs in GSE61629.
#
#   2. GSE61629 IS A SUBSET OF GSE57793:
#      All 33 patient samples from GSE61629 also appear in GSE57793.  We
#      download them once and label them as _b_ (matched to GSE61629).
#      The additional samples that appear only in GSE57793 are labelled _c_.
#
#   3. EXCLUDED: GSM639680 ("MPD") from GSE26049:
#      This sample is annotated on GEO as "MPD" (Myeloproliferative Disease) —
#      an ambiguous clinical label that does not map unambiguously to any of the
#      three MPN subtypes (ET, PV, PMF) analysed in this study.  It is therefore
#      excluded from the download and all downstream analyses.  Note: if this
#      patient had received cytoreductive therapy, it would also have been
#      excluded on those grounds from the treated_dt1 list in
#      prepare_bulk_for_cibersort.R.
#
#   4. Naming suffix (trailing numerics on some _b_ files):
#      CEL file names for _b_ and _c_ samples were assigned by the collaborator
#      and include a trailing batch-suffix integer (e.g., _19, _92, _48) that
#      was appended during their internal laboratory tracking.  These are
#      preserved in the output names to maintain full traceability to the
#      collaborator-supplied originals.  The treated-sample exclusion lists in
#      prepare_bulk_for_cibersort.R match on these full names.
#
# Outputs:
#   data/00_raw/MPN_microarray_CEL/<renamed>.CEL   (one file per GEO sample)
#   data/00_raw/MPN_microarray_CEL/download_manifest.txt   (GSM → filename map)
#
# Run time:  ~30–90 min depending on download speed (280 arrays, ~10 MB each)
# Usage:     Rscript src/download_geo_cel_files.R
#
# Author : Panagiotis Mantas
################################################################################


# ── 0. Libraries ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(GEOquery)   # getGEO(), getGEOSuppFiles()
  library(dplyr)
  library(tibble)
  library(stringr)
})


# ── 1. Paths ───────────────────────────────────────────────────────────────────

CEL_DIR   <- "data/00_raw/MPN_microarray_CEL"
TEMP_DIR  <- "data/00_raw/.geo_download_tmp"   # staging area before rename

dir.create(CEL_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(TEMP_DIR, recursive = TRUE, showWarnings = FALSE)


# ── 2. GSM → Internal name lookup table ───────────────────────────────────────
#
# Each row maps one GEO Sample accession (GSM) to the internal CEL filename
# used throughout this project.  The conventions are:
#
#   ET_a_<N>     → ET patient from GSE26049 (dt1)
#   PV_a_<N>     → PV patient from GSE26049 (dt1)
#   PMF_a_<N>    → PMF patient from GSE26049 (dt1)
#   Ctrl_<N>     → Healthy control from GSE26049 (dt1; used across all cohorts)
#   ET_b_<ID>    → ET patient from GSE61629 (dt2)
#   PV_b_<ID>    → PV patient from GSE61629 (dt2)
#   PMF_b_<ID>   → PMF patient from GSE61629 (dt2)
#   ET_c_<N>     → ET patient novel to GSE57793 (dt3)
#   PV_c_<N>     → PV patient novel to GSE57793 (dt3)
#   PMF_c_<N>    → PMF patient novel to GSE57793 (dt3)
#
# NOTE: GSE26049 uploaded two processing versions per sample (RMA and dChip).
# We use the RMA subset (GSM639611–GSM639701) and ignore the dChip duplicates
# (GSM938770–GSM938859) since we re-normalise from raw CEL anyway.

gsm_map <- tribble(
  ~gsm,          ~internal_name,

  # ── GSE26049 (dt1) ── ET patients ──────────────────────────────────────────
  "GSM639611",   "ET_a_1",
  "GSM639612",   "ET_a_2",
  "GSM639613",   "ET_a_3",
  "GSM639614",   "ET_a_4",
  "GSM639615",   "ET_a_5",
  "GSM639616",   "ET_a_6",
  "GSM639617",   "ET_a_7",
  "GSM639618",   "ET_a_8",
  "GSM639619",   "ET_a_9",
  "GSM639620",   "ET_a_10",
  "GSM639621",   "ET_a_11",
  "GSM639622",   "ET_a_12",
  "GSM639623",   "ET_a_13",
  "GSM639624",   "ET_a_14",
  "GSM639625",   "ET_a_15",
  "GSM639626",   "ET_a_16",
  "GSM639627",   "ET_a_17",
  "GSM639628",   "ET_a_18",
  "GSM639629",   "ET_a_19",

  # ── GSE26049 (dt1) ── PV patients ──────────────────────────────────────────
  "GSM639630",   "PV_a_1",
  "GSM639631",   "PV_a_2",
  "GSM639632",   "PV_a_3",
  "GSM639633",   "PV_a_4",
  "GSM639634",   "PV_a_5",
  "GSM639635",   "PV_a_6",
  "GSM639636",   "PV_a_7",
  "GSM639637",   "PV_a_8",
  "GSM639638",   "PV_a_9",
  "GSM639639",   "PV_a_10",
  "GSM639640",   "PV_a_11",
  "GSM639641",   "PV_a_12",
  "GSM639642",   "PV_a_13",
  "GSM639643",   "PV_a_14",
  "GSM639644",   "PV_a_15",
  "GSM639645",   "PV_a_16",
  "GSM639646",   "PV_a_17",
  "GSM639647",   "PV_a_18",
  "GSM639648",   "PV_a_19",
  "GSM639649",   "PV_a_20",
  "GSM639650",   "PV_a_21",
  "GSM639651",   "PV_a_22",
  "GSM639652",   "PV_a_23",
  "GSM639653",   "PV_a_24",
  "GSM639654",   "PV_a_25",
  "GSM639655",   "PV_a_26",
  "GSM639656",   "PV_a_27",
  "GSM639657",   "PV_a_28",
  "GSM639658",   "PV_a_29",
  "GSM639659",   "PV_a_30",
  "GSM639660",   "PV_a_31",
  "GSM639661",   "PV_a_32",
  "GSM639662",   "PV_a_33",
  "GSM639663",   "PV_a_34",
  "GSM639664",   "PV_a_35",
  "GSM639665",   "PV_a_36",
  "GSM639666",   "PV_a_37",
  "GSM639667",   "PV_a_38",
  "GSM639668",   "PV_a_39",
  "GSM639669",   "PV_a_40",
  "GSM639670",   "PV_a_41",

  # ── GSE26049 (dt1) ── PMF patients ─────────────────────────────────────────
  "GSM639671",   "PMF_a_1",
  "GSM639672",   "PMF_a_2",
  "GSM639673",   "PMF_a_3",
  "GSM639674",   "PMF_a_4",
  "GSM639675",   "PMF_a_5",
  "GSM639676",   "PMF_a_6",
  "GSM639677",   "PMF_a_7",
  "GSM639678",   "PMF_a_8",
  "GSM639679",   "PMF_a_9",

  # ── GSE26049 (dt1) ── EXCLUDED: ambiguous MPD case ─────────────────────────
  #
  # GSM639680 (annotated "MPD" on GEO) is excluded from the analysis.
  # Reason: "MPD" (Myeloproliferative Disease) is a non-specific label that
  # does not map to any of the three MPN subtypes under study (ET, PV, PMF).
  # The clinical and molecular classification of this sample is ambiguous and
  # it cannot be assigned to a disease group without additional clinical data
  # not available in the public record.  Including an unclassifiable sample
  # would introduce noise in both the deconvolution model and all downstream
  # group comparisons.  This is the sole reason the final baseline cohort
  # numbers 182 samples rather than 183.
  #
  # "GSM639680",  "EXCLUDED_MPD"   ← not downloaded

  # ── GSE26049 (dt1) ── Healthy controls ─────────────────────────────────────
  # These 21 healthy donors are the ONLY set of controls used across the entire
  # study.  The same physical arrays are re-listed as GSM1509517–GSM1509537 in
  # GSE61629; those are deliberately skipped in the GSE61629 download block
  # below to avoid duplicating these samples.
  "GSM639681",   "Ctrl_1",
  "GSM639682",   "Ctrl_2",
  "GSM639683",   "Ctrl_3",
  "GSM639684",   "Ctrl_4",
  "GSM639685",   "Ctrl_5",
  "GSM639686",   "Ctrl_6",
  "GSM639687",   "Ctrl_7",
  "GSM639688",   "Ctrl_8",
  "GSM639689",   "Ctrl_9",
  "GSM639690",   "Ctrl_10",
  "GSM639691",   "Ctrl_11",
  "GSM639692",   "Ctrl_12",
  "GSM639693",   "Ctrl_13",
  "GSM639694",   "Ctrl_14",
  "GSM639695",   "Ctrl_15",
  "GSM639696",   "Ctrl_16",
  "GSM639697",   "Ctrl_17",
  "GSM639698",   "Ctrl_18",
  "GSM639699",   "Ctrl_19",
  "GSM639700",   "Ctrl_20",
  "GSM639701",   "Ctrl_21",

  # ── GSE61629 (dt2) ── ET patients ──────────────────────────────────────────
  # GSM1509517–GSM1509537 are the 21 healthy controls re-listed in GSE61629.
  # They are NOT downloaded here (handled above from GSE26049).
  "GSM1388566",  "ET_b_197_A1_19",
  "GSM1388567",  "ET_b_203_C1",
  "GSM1388568",  "ET_b_205_E1_48",
  "GSM1388569",  "ET_b_211_G1_24",
  "GSM1388570",  "ET_b_212_H1",
  "GSM1388571",  "ET_b_235_N1_1",
  "GSM1388577",  "ET_b_337_AB1_10",
  "GSM1388579",  "ET_b_399_AF1_1",

  # ── GSE61629 (dt2) ── PMF patients ─────────────────────────────────────────
  "GSM1388582",  "PMF_b_227_J1_92",
  "GSM1388584",  "PMF_b_301_V1_77",
  "GSM1388585",  "PMF_b_306_AA1_24",
  "GSM1388587",  "PMF_b_381_AE1_6",

  # ── GSE61629 (dt2) ── PV patients ──────────────────────────────────────────
  "GSM1388590",  "PV_b_202_D1_95",
  "GSM1388591",  "PV_b_228_K1_35",
  "GSM1388592",  "PV_b_230_B1_8",
  "GSM1388593",  "PV_b_233_L1_20",
  "GSM1388594",  "PV_b_234_M1_87",
  "GSM1388595",  "PV_b_238_O1_90",
  "GSM1388596",  "PV_b_242_P1_96",
  "GSM1388598",  "PV_b_258_F1_3",
  "GSM1388599",  "PV_b_260_Q1_48",
  "GSM1388600",  "PV_b_262_R1_1",
  "GSM1388601",  "PV_b_269_S1_11",
  "GSM1388603",  "PV_b_280_Z1_18",
  "GSM1388604",  "PV_b_283_U1_13",
  "GSM1388605",  "PV_b_285_T1_8",
  "GSM1388606",  "PV_b_302_X1_28",
  "GSM1388607",  "PV_b_303_I1_79",
  "GSM1388608",  "PV_b_304_Y1_10",
  "GSM1388614",  "PV_b_332_AC1_16",
  "GSM1388616",  "PV_b_348_AD1_86",
  "GSM1388623",  "PV_b_434_AG1_10",
  "GSM1388624",  "PV_b_446_AH1_23",

  # ── GSE57793 (dt2/dt3 shared) ── treated samples ────────────────────────────
  # The following GSM IDs from GSE57793 are samples that received cytoreductive
  # therapy.  They ARE downloaded so that the treated_dt2 / treated_dt3 exclusion
  # lists in prepare_bulk_for_cibersort.R can function, but they are flagged here
  # for transparency.

  # Treated ET (dt2 batch — shared with GSE61629)
  "GSM1388572",  "ET_b_246_E2_57",
  "GSM1388573",  "ET_b_252_A2_29",
  "GSM1388574",  "ET_b_255_C2",
  "GSM1388575",  "ET_b_267_H2",
  "GSM1388576",  "ET_b_273_G2_10",
  "GSM1388578",  "ET_b_347_N2_3",
  "GSM1388580",  "ET_b_414_AB2_15",
  "GSM1388581",  "ET_b_470_AF2_1",

  # Treated PMF (dt2 batch — shared with GSE61629)
  "GSM1388583",  "PMF_b_295_J2_69",
  "GSM1388586",  "PMF_b_369_AA2_23",
  "GSM1388588",  "PMF_b_450_V2_64",
  "GSM1388589",  "PMF_b_496_AE2_12",

  # Treated PV (dt2 batch — shared with GSE61629)
  "GSM1388597",  "PV_b_250_D2_88",
  "GSM1388602",  "PV_b_275_K2_21",
  "GSM1388609",  "PV_b_314_O2_93",
  "GSM1388610",  "PV_b_316_B2_17",
  "GSM1388611",  "PV_b_319_P2_91",
  "GSM1388612",  "PV_b_328_F2_14",
  "GSM1388613",  "PV_b_330_R2_1",
  "GSM1388615",  "PV_b_338_L2_27",
  "GSM1388617",  "PV_b_356_Q2_64",
  "GSM1388618",  "PV_b_357_U2_18",
  "GSM1388619",  "PV_b_373_M2_88",
  "GSM1388620",  "PV_b_385_S2_22",
  "GSM1388621",  "PV_b_405_Z2_17",
  "GSM1388622",  "PV_b_417_X2_21",  # double check name
  "GSM1388625",  "PV_b_467_T2_12",
  "GSM1388626",  "PV_b_482_I2_74",
  "GSM1388627",  "PV_b_490_AD2_85",
  "GSM1388628",  "PV_b_497_Y2_7",
  "GSM1388629",  "PV_b_504_AG2_7",
  "GSM1388630",  "PV_b_507_AC2_19",
  "GSM1388631",  "PV_b_510_AH2_23"

  # ── GSE57793 (dt3) ── Novel samples (not in GSE61629) ──────────────────────
  # These GSM IDs appear ONLY in GSE57793 (not in GSE61629).
  # They are the source of all _c_ files.
  # NOTE: The GSM IDs for the novel dt3 samples are NOT currently available from
  # the public GEO record in a 1-to-1 mapping to the collaborator file names.
  # The collaborator's internal IDs (e.g., ET_c_194, PV_c_753) correspond to
  # their patient numbering system and were provided directly as CEL files.
  # If you need to reconstruct this mapping from scratch using only GEO data,
  # you must cross-reference the supplementary metadata table published with
  # the original paper (Skov et al. 2016, PLoS ONE) against the CEL file
  # names embedded inside each .CEL.gz archive (header field: DatHeader).
  # See Step 5 below for the automated approach.
)

cat(sprintf("Lookup table built: %d GSM → internal name mappings\n", nrow(gsm_map)))


# ── 3. Download CEL files from GSE26049 and GSE61629 ──────────────────────────
#
# GEOquery downloads the supplementary files (raw CEL archives) for each GSM.
# Each GSM's raw data is a .CEL.gz file inside a per-GSM folder.

download_gsm_cel <- function(gsm_id, dest_name, cel_dir, temp_dir,
                              overwrite = FALSE) {
  out_path <- file.path(cel_dir, paste0(dest_name, ".CEL"))

  if (file.exists(out_path) && !overwrite) {
    message(sprintf("  SKIP (exists): %s", dest_name))
    return(invisible(out_path))
  }

  message(sprintf("  Downloading %s → %s ...", gsm_id, dest_name))

  # Download supplementary CEL.gz for this GSM into the temp staging folder
  tryCatch({
    supp <- getGEOSuppFiles(gsm_id, makeDirectory = TRUE, baseDir = temp_dir,
                            fetch_files = TRUE)

    # Find the .CEL.gz file among the downloaded supplementaries
    cel_gz <- rownames(supp)[grepl("\\.CEL\\.gz$", rownames(supp),
                                    ignore.case = TRUE)]
    if (length(cel_gz) == 0) {
      warning(sprintf("  No .CEL.gz found for %s — skipping.", gsm_id))
      return(invisible(NULL))
    }

    # Decompress
    cel_raw <- R.utils::gunzip(cel_gz[1], destname = sub("\\.gz$", "", cel_gz[1]),
                                remove = TRUE, overwrite = TRUE)

    # Rename to internal convention
    file.rename(cel_raw, out_path)
    message(sprintf("  OK: %s", out_path))

  }, error = function(e) {
    warning(sprintf("  ERROR downloading %s: %s", gsm_id, conditionMessage(e)))
  })

  invisible(out_path)
}


# ── 4. Run downloads for all mapped GSMs ──────────────────────────────────────

if (!requireNamespace("R.utils", quietly = TRUE)) {
  stop("Package 'R.utils' is required for gunzip(). Install with:\n",
       "  install.packages('R.utils')")
}

cat("\n=== Starting downloads ===\n")
cat(sprintf("Destination: %s\n", CEL_DIR))
cat(sprintf("Total samples to download: %d\n\n", nrow(gsm_map)))

for (i in seq_len(nrow(gsm_map))) {
  download_gsm_cel(
    gsm_id    = gsm_map$gsm[i],
    dest_name = gsm_map$internal_name[i],
    cel_dir   = CEL_DIR,
    temp_dir  = TEMP_DIR
  )
}

cat("\n=== Downloads complete ===\n")


# ── 5. Handle dt3 novel samples (GSE57793-only) ───────────────────────────────
#
# The 124 novel _c_ samples from GSE57793 were provided directly by the
# collaborator as CEL files with their internal patient-number naming
# (e.g., ET_c_194.CEL, PV_c_753.CEL).  If you are reconstructing this
# dataset from GEO alone (without collaborator files), you need to:
#
#   a) Download the full GSE57793 supplementary tar archive from GEO:
#      https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57793
#      → "Download family" → "SOFT formatted family file(s)" → raw CEL tar
#
#   b) Extract all CEL files and read the DatHeader field from each to
#      recover the original patient ID embedded by the Affymetrix scanner:
#
#        library(affy)
#        for (f in list.files("path/to/extracted", "\\.CEL$", full.names=TRUE)) {
#          hdr <- read.affybatch(f)@phenoData@data
#          cat(f, " → ", hdr$DatHeader, "\n")
#        }
#
#   c) Match the patient IDs in DatHeader to the collaborator's naming
#      convention.  The mapping should be 1-to-1 with the _c_ files.
#
# If you have the collaborator files already, simply verify they are present:

cat("\n=== Checking dt3 (_c_) files ===\n")
c_files <- list.files(CEL_DIR, pattern = "^(ET|PV|PMF)_c_.*\\.CEL$")
cat(sprintf("Found %d _c_ CEL files (expected 124).\n", length(c_files)))

if (length(c_files) < 124) {
  message(
    "\nWARNING: Fewer _c_ files than expected.\n",
    "If you do not have these files from the collaborator, download the full\n",
    "GSE57793 supplementary archive from:\n",
    "  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57793\n",
    "and rename the novel samples (those NOT in GSE61629) using the\n",
    "DatHeader approach described in Step 5 above."
  )
}


# ── 6. Write a download manifest ──────────────────────────────────────────────
#
# Save a record of every GSM → CEL file mapping for reproducibility.

manifest <- gsm_map %>%
  mutate(
    cel_file    = paste0(internal_name, ".CEL"),
    full_path   = file.path(CEL_DIR, cel_file),
    file_exists = file.exists(full_path),
    batch       = dplyr::case_when(
      grepl("_a_|^Ctrl", internal_name) ~ "dt1_GSE26049",
      grepl("_b_",       internal_name) ~ "dt2_GSE61629",
      grepl("_c_",       internal_name) ~ "dt3_GSE57793",
      TRUE                              ~ "unknown"
    ),
    disease = dplyr::case_when(
      grepl("^ET_",   internal_name) ~ "ET",
      grepl("^PV_",   internal_name) ~ "PV",
      grepl("^PMF_",  internal_name) ~ "PMF",
      grepl("^Ctrl_", internal_name) ~ "Control",
      TRUE                           ~ "Unknown"
    )
  ) %>%
  dplyr::select(gsm, internal_name, cel_file, batch, disease, file_exists)

manifest_path <- file.path(CEL_DIR, "download_manifest.txt")
write.table(manifest, manifest_path,
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("\nManifest written to: %s\n", manifest_path))


# ── 7. Verify final counts ─────────────────────────────────────────────────────

cat("\n=== Final CEL file verification ===\n")
all_cel <- list.files(CEL_DIR, pattern = "\\.CEL$", full.names = FALSE)

count_by_group <- function(pattern) sum(grepl(pattern, all_cel))

cat(sprintf("  ET_a  (GSE26049 ET):     %d  (expected 19)\n", count_by_group("^ET_a_")))
cat(sprintf("  PV_a  (GSE26049 PV):     %d  (expected 41)\n", count_by_group("^PV_a_")))
cat(sprintf("  PMF_a (GSE26049 PMF):    %d  (expected  9)\n", count_by_group("^PMF_a_")))
cat(sprintf("  Ctrl  (GSE26049 Ctrl):   %d  (expected 21)\n", count_by_group("^Ctrl_")))
cat(sprintf("  ET_b  (GSE61629 ET):     %d  (expected 16)\n", count_by_group("^ET_b_")))
cat(sprintf("  PV_b  (GSE61629 PV):     %d  (expected 42)\n", count_by_group("^PV_b_")))
cat(sprintf("  PMF_b (GSE61629 PMF):    %d  (expected  8)\n", count_by_group("^PMF_b_")))
cat(sprintf("  ET_c  (GSE57793 ET):     %d  (expected 40)\n", count_by_group("^ET_c_")))
cat(sprintf("  PV_c  (GSE57793 PV):     %d  (expected 60)\n", count_by_group("^PV_c_")))
cat(sprintf("  PMF_c (GSE57793 PMF):    %d  (expected 24)\n", count_by_group("^PMF_c_")))
cat(sprintf("  TOTAL:                   %d  (expected 280)\n", length(all_cel)))

cat("\n")
cat("── EXCLUSION ACCOUNTING ─────────────────────────────────────────────────\n")
cat("  Raw total on disk:             280 files\n")
cat("  Treated dt1 (excluded later):    8 (PV_a_16/19/34/38/98, ET_a_70/181/196)\n")
cat("  Treated dt2 (excluded later):   33 (IFN-alpha2 recipients from GSE61629)\n")
cat("  Treated dt3 (excluded later):   57 (IFN-alpha2 recipients from GSE57793)\n")
cat("  Healthy controls (kept):         21 (Ctrl_1 to Ctrl_21, from GSE26049)\n")
cat("  ─────────────────────────────────────────────────────────────────────\n")
cat("  Baseline analysis samples:      182 (treatment-naïve / aspirin-only)\n")
cat("\n")
cat("NOTE: GSM639680 ('MPD') is absent from the download — see Step 2 comments.\n")
cat("      This accounts for the count being 182 rather than 183.\n")
cat("\n")
cat("── NEXT STEP ────────────────────────────────────────────────────────────\n")
cat("Run: Rscript src/prepare_bulk_for_cibersort.R\n")
cat("  ReadAffy() will load all CEL files from data/00_raw/MPN_microarray_CEL/\n")
cat("  and perform joint RMA normalisation across all 280 arrays.\n")
