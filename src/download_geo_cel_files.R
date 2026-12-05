################################################################################
# download_geo_cel_files.R
#
# Purpose : Download raw Affymetrix HG-U133 Plus 2.0 (GPL570) CEL files from
#           public NCBI GEO accessions GSE26049 and GSE57793, extract the
#           mapped arrays, and rename them to the internal naming convention
#           used throughout this project:
#
#             data/00_raw/GSE26049/  (_a_ and Ctrl_ arrays; dt1, n = 90)
#             data/00_raw/GSE57793/  (_b_ arrays; dt2 / paired IFN-a2, n = 66)
#
# Design decisions:
#   1. CONTROLS (healthy donors):
#      GSE26049 (dt1) contains 21 healthy controls that are re-listed under
#      separate GSM accessions in GSE61629 (GSM1509517–GSM1509537). To avoid
#      duplicating those 21 physical arrays, controls are downloaded ONLY from
#      GSE26049.
#
#   2. GSE61629 BASELINE IS A SUBSET OF GSE57793:
#      All 33 untreated baseline MPN arrays in GSE61629 are also deposited in
#      GSE57793 alongside their 33 matched on-treatment IFN-alpha2 arrays
#      (66 arrays total, GSM1388566–GSM1388631). Downloading GSE57793_RAW.tar
#      provides all 66 arrays in one public archive.
#
#   3. EXCLUDED: GSM639680 ("MPD") from GSE26049:
#      Annotated on GEO as ambiguous "MPD" (Myeloproliferative Disease), which
#      does not map to ET, PV, or PMF; excluded from extraction and all
#      downstream analyses.
#
#   4. GSE26049 RMA vs dChip DUPLICATES:
#      GSE26049 deposited two processing series per physical array (RMA:
#      GSM639611–GSM639701; dChip: GSM938770–GSM938859). Only the RMA GSMs
#      (excluding GSM639680) are extracted because we re-normalize from raw
#      CEL files.
#
# Outputs:
#   data/00_raw/GSE26049/<internal_name>.CEL  (90 arrays)
#   data/00_raw/GSE57793/<internal_name>.CEL  (66 arrays)
#   data/00_raw/download_manifest.txt         (GSM -> filename + MD5 manifest)
#   logs/download_geo_cel_files_sessionInfo.txt
#
# Usage:
#   /home/ubuntu/miniforge3/envs/mpn_decon/bin/Rscript src/download_geo_cel_files.R
#
# Author : Panagiotis Mantas
################################################################################


# ── 0. Libraries ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(tools)      # md5sum()
})


# ── 1. Paths ───────────────────────────────────────────────────────────────────

GSE26049_DIR <- "data/00_raw/GSE26049"
GSE57793_DIR <- "data/00_raw/GSE57793"
TEMP_DIR     <- "data/00_raw/.geo_download_tmp"
LOG_DIR      <- "logs"

dir.create(GSE26049_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(GSE57793_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TEMP_DIR,     recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR,      recursive = TRUE, showWarnings = FALSE)


# ── 2. GSM -> Internal name lookup table (156 public GEO arrays) ──────────────
#
# Every row maps one public GEO Sample accession (GSM) 1-to-1 to its internal
# CEL filename:
#   GSE26049 (90 arrays): 19 ET_a, 41 PV_a, 9 PMF_a, 21 Ctrl (GSM639680 excluded)
#   GSE57793 (66 arrays): 16 ET_b, 42 PV_b, 8 PMF_b (33 baseline + 33 IFN-a2)

gsm_map <- tribble(
  ~gse,        ~gsm,          ~internal_name,

  # ── GSE26049 (dt1) ── ET patients (n = 19) ─────────────────────────────────
  "GSE26049",  "GSM639611",   "ET_a_100",
  "GSE26049",  "GSM639612",   "ET_a_112",
  "GSE26049",  "GSM639613",   "ET_a_113",
  "GSE26049",  "GSM639614",   "ET_a_114",
  "GSE26049",  "GSM639615",   "ET_a_132",
  "GSE26049",  "GSM639616",   "ET_a_18",
  "GSE26049",  "GSM639617",   "ET_a_181",
  "GSE26049",  "GSM639618",   "ET_a_196",
  "GSE26049",  "GSM639619",   "ET_a_25",
  "GSE26049",  "GSM639620",   "ET_a_29",
  "GSE26049",  "GSM639621",   "ET_a_51",
  "GSE26049",  "GSM639622",   "ET_a_52",
  "GSE26049",  "GSM639623",   "ET_a_57",
  "GSE26049",  "GSM639624",   "ET_a_61",
  "GSE26049",  "GSM639625",   "ET_a_70",
  "GSE26049",  "GSM639626",   "ET_a_81",
  "GSE26049",  "GSM639627",   "ET_a_82",
  "GSE26049",  "GSM639628",   "ET_a_90",
  "GSE26049",  "GSM639629",   "ET_a_97",

  # ── GSE26049 (dt1) ── PV patients (n = 41) ─────────────────────────────────
  "GSE26049",  "GSM639630",   "PV_a_103",
  "GSE26049",  "GSM639631",   "PV_a_106",
  "GSE26049",  "GSM639632",   "PV_a_107",
  "GSE26049",  "GSM639633",   "PV_a_109",
  "GSE26049",  "GSM639634",   "PV_a_110",
  "GSE26049",  "GSM639635",   "PV_a_118",
  "GSE26049",  "GSM639636",   "PV_a_12",
  "GSE26049",  "GSM639637",   "PV_a_14",
  "GSE26049",  "GSM639638",   "PV_a_16",
  "GSE26049",  "GSM639639",   "PV_a_17",
  "GSE26049",  "GSM639640",   "PV_a_19",
  "GSE26049",  "GSM639641",   "PV_a_200",
  "GSE26049",  "GSM639642",   "PV_a_210",
  "GSE26049",  "GSM639643",   "PV_a_215",
  "GSE26049",  "GSM639644",   "PV_a_217",
  "GSE26049",  "GSM639645",   "PV_a_22",
  "GSE26049",  "GSM639646",   "PV_a_27",
  "GSE26049",  "GSM639647",   "PV_a_28",
  "GSE26049",  "GSM639648",   "PV_a_30",
  "GSE26049",  "GSM639649",   "PV_a_31",
  "GSE26049",  "GSM639650",   "PV_a_33",
  "GSE26049",  "GSM639651",   "PV_a_34",
  "GSE26049",  "GSM639652",   "PV_a_36",
  "GSE26049",  "GSM639653",   "PV_a_38",
  "GSE26049",  "GSM639654",   "PV_a_4",
  "GSE26049",  "GSM639655",   "PV_a_44",
  "GSE26049",  "GSM639656",   "PV_a_46",
  "GSE26049",  "GSM639657",   "PV_a_48",
  "GSE26049",  "GSM639658",   "PV_a_5",
  "GSE26049",  "GSM639659",   "PV_a_50",
  "GSE26049",  "GSM639660",   "PV_a_53",
  "GSE26049",  "GSM639661",   "PV_a_66",
  "GSE26049",  "GSM639662",   "PV_a_68",
  "GSE26049",  "GSM639663",   "PV_a_71",
  "GSE26049",  "GSM639664",   "PV_a_74",
  "GSE26049",  "GSM639665",   "PV_a_76",
  "GSE26049",  "GSM639666",   "PV_a_8",
  "GSE26049",  "GSM639667",   "PV_a_85",
  "GSE26049",  "GSM639668",   "PV_a_92",
  "GSE26049",  "GSM639669",   "PV_a_95",
  "GSE26049",  "GSM639670",   "PV_a_98",

  # ── GSE26049 (dt1) ── PMF patients (n = 9) ─────────────────────────────────
  "GSE26049",  "GSM639671",   "PMF_a_26",
  "GSE26049",  "GSM639672",   "PMF_a_40",
  "GSE26049",  "GSM639673",   "PMF_a_43",
  "GSE26049",  "GSM639674",   "PMF_a_45",
  "GSE26049",  "GSM639675",   "PMF_a_47",
  "GSE26049",  "GSM639676",   "PMF_a_59",
  "GSE26049",  "GSM639677",   "PMF_a_64",
  "GSE26049",  "GSM639678",   "PMF_a_69",
  "GSE26049",  "GSM639679",   "PMF_a_88",

  # GSM639680 ("MPD") intentionally omitted (ambiguous clinical subtype)

  # ── GSE26049 (dt1) ── Healthy controls (n = 21) ────────────────────────────
  "GSE26049",  "GSM639681",   "Ctrl_89",
  "GSE26049",  "GSM639682",   "Ctrl_104",
  "GSE26049",  "GSM639683",   "Ctrl_112",
  "GSE26049",  "GSM639684",   "Ctrl_118",
  "GSE26049",  "GSM639685",   "Ctrl_136",
  "GSE26049",  "GSM639686",   "Ctrl_139",
  "GSE26049",  "GSM639687",   "Ctrl_155",
  "GSE26049",  "GSM639688",   "Ctrl_161",
  "GSE26049",  "GSM639689",   "Ctrl_174",
  "GSE26049",  "GSM639690",   "Ctrl_187",
  "GSE26049",  "GSM639691",   "Ctrl_1890",
  "GSE26049",  "GSM639692",   "Ctrl_1899",
  "GSE26049",  "GSM639693",   "Ctrl_1912",
  "GSE26049",  "GSM639694",   "Ctrl_1914",
  "GSE26049",  "GSM639695",   "Ctrl_1915",
  "GSE26049",  "GSM639696",   "Ctrl_1922",
  "GSE26049",  "GSM639697",   "Ctrl_1923",
  "GSE26049",  "GSM639698",   "Ctrl_193",
  "GSE26049",  "GSM639699",   "Ctrl_284",
  "GSE26049",  "GSM639700",   "Ctrl_299",
  "GSE26049",  "GSM639701",   "Ctrl_338",

  # ── GSE57793 (dt2) ── Baseline untreated ET patients (shared w/ GSE61629) ──
  "GSE57793",  "GSM1388566",  "ET_b_197_A1_19",
  "GSE57793",  "GSM1388567",  "ET_b_203_C1",
  "GSE57793",  "GSM1388568",  "ET_b_205_E1_48",
  "GSE57793",  "GSM1388569",  "ET_b_211_G1_24",
  "GSE57793",  "GSM1388570",  "ET_b_212_H1",
  "GSE57793",  "GSM1388571",  "ET_b_235_N1_1",
  "GSE57793",  "GSM1388577",  "ET_b_337_AB1_10",
  "GSE57793",  "GSM1388579",  "ET_b_399_AF1_1",

  # ── GSE57793 (dt2) ── Baseline untreated PMF patients (shared w/ GSE61629) ─
  "GSE57793",  "GSM1388582",  "PMF_b_227_J1_92",
  "GSE57793",  "GSM1388584",  "PMF_b_301_V1_77",
  "GSE57793",  "GSM1388585",  "PMF_b_306_AA1_24",
  "GSE57793",  "GSM1388587",  "PMF_b_381_AE1_6",

  # ── GSE57793 (dt2) ── Baseline untreated PV patients (shared w/ GSE61629) ──
  "GSE57793",  "GSM1388590",  "PV_b_202_D1_95",
  "GSE57793",  "GSM1388591",  "PV_b_228_K1_35",
  "GSE57793",  "GSM1388592",  "PV_b_230_B1_8",
  "GSE57793",  "GSM1388593",  "PV_b_233_L1_20",
  "GSE57793",  "GSM1388594",  "PV_b_234_M1_87",
  "GSE57793",  "GSM1388595",  "PV_b_238_O1_90",
  "GSE57793",  "GSM1388596",  "PV_b_242_P1_96",
  "GSE57793",  "GSM1388598",  "PV_b_258_F1_3",
  "GSE57793",  "GSM1388599",  "PV_b_260_Q1_48",
  "GSE57793",  "GSM1388600",  "PV_b_262_R1_1",
  "GSE57793",  "GSM1388601",  "PV_b_269_S1_11",
  "GSE57793",  "GSM1388603",  "PV_b_280_Z1_18",
  "GSE57793",  "GSM1388604",  "PV_b_283_U1_13",
  "GSE57793",  "GSM1388605",  "PV_b_285_T1_8",
  "GSE57793",  "GSM1388606",  "PV_b_302_X1_28",
  "GSE57793",  "GSM1388607",  "PV_b_303_I1_79",
  "GSE57793",  "GSM1388608",  "PV_b_304_Y1_10",
  "GSE57793",  "GSM1388614",  "PV_b_332_AC1_16",
  "GSE57793",  "GSM1388616",  "PV_b_348_AD1_86",
  "GSE57793",  "GSM1388623",  "PV_b_434_AG1_10",
  "GSE57793",  "GSM1388624",  "PV_b_446_AH1_23",

  # ── GSE57793 (dt2) ── On-treatment IFN-alpha2 ET patients ──────────────────
  "GSE57793",  "GSM1388572",  "ET_b_246_E2_57",
  "GSE57793",  "GSM1388573",  "ET_b_252_A2_29",
  "GSE57793",  "GSM1388574",  "ET_b_255_C2",
  "GSE57793",  "GSM1388575",  "ET_b_267_H2",
  "GSE57793",  "GSM1388576",  "ET_b_273_G2_10",
  "GSE57793",  "GSM1388578",  "ET_b_347_N2_3",
  "GSE57793",  "GSM1388580",  "ET_b_414_AB2_15",
  "GSE57793",  "GSM1388581",  "ET_b_470_AF2_1",

  # ── GSE57793 (dt2) ── On-treatment IFN-alpha2 PMF patients ─────────────────
  "GSE57793",  "GSM1388583",  "PMF_b_295_J2_69",
  "GSE57793",  "GSM1388586",  "PMF_b_369_AA2_23",
  "GSE57793",  "GSM1388588",  "PMF_b_450_V2_64",
  "GSE57793",  "GSM1388589",  "PMF_b_496_AE2_12",

  # ── GSE57793 (dt2) ── On-treatment IFN-alpha2 PV patients ──────────────────
  "GSE57793",  "GSM1388597",  "PV_b_250_D2_88",
  "GSE57793",  "GSM1388602",  "PV_b_275_K2_21",
  "GSE57793",  "GSM1388609",  "PV_b_314_O2_93",
  "GSE57793",  "GSM1388610",  "PV_b_316_B2_17",
  "GSE57793",  "GSM1388611",  "PV_b_319_P2_91",
  "GSE57793",  "GSM1388612",  "PV_b_328_F2_14",
  "GSE57793",  "GSM1388613",  "PV_b_330_R2_1",
  "GSE57793",  "GSM1388615",  "PV_b_338_L2_27",
  "GSE57793",  "GSM1388617",  "PV_b_356_Q2_64",
  "GSE57793",  "GSM1388618",  "PV_b_357_U2_18",
  "GSE57793",  "GSM1388619",  "PV_b_373_M2_88",
  "GSE57793",  "GSM1388620",  "PV_b_385_S2_22",
  "GSE57793",  "GSM1388621",  "PV_b_405_Z2_17",
  "GSE57793",  "GSM1388622",  "PV_b_417_X2_21",
  "GSE57793",  "GSM1388625",  "PV_b_467_T2_12",
  "GSE57793",  "GSM1388626",  "PV_b_482_I2_74",
  "GSE57793",  "GSM1388627",  "PV_b_490_AD2_85",
  "GSE57793",  "GSM1388628",  "PV_b_497_Y2_7",
  "GSE57793",  "GSM1388629",  "PV_b_504_AG2_7",
  "GSE57793",  "GSM1388630",  "PV_b_507_AC2_19",
  "GSE57793",  "GSM1388631",  "PV_b_510_AH2_23"
)

cat(sprintf("Lookup table built: %d GSM -> internal name mappings (%d GSE26049, %d GSE57793)\n",
            nrow(gsm_map),
            sum(gsm_map$gse == "GSE26049"),
            sum(gsm_map$gse == "GSE57793")))


# ── 3. Download series RAW.tar archives & extract mapped CEL files ────────────

fetch_and_extract_gse <- function(gse_id, dest_dir, sub_map, temp_dir,
                                  overwrite = FALSE) {
  cat(sprintf("\n=== Processing %s (%d mapped arrays) ===\n", gse_id, nrow(sub_map)))

  # Check if all target CEL files are already present
  expected_paths <- file.path(dest_dir, paste0(sub_map$internal_name, ".CEL"))
  if (!overwrite && all(file.exists(expected_paths))) {
    cat(sprintf("  All %d CEL files already present in %s — skipping download.\n",
                nrow(sub_map), dest_dir))
    return(invisible(expected_paths))
  }

  # Download <GSE>_RAW.tar from NCBI GEO if not already present in dest_dir
  tar_path <- file.path(dest_dir, paste0(gse_id, "_RAW.tar"))
  if (!file.exists(tar_path)) {
    geo_url <- sprintf("https://www.ncbi.nlm.nih.gov/geo/download/?acc=%s&format=file",
                       gse_id)
    cat(sprintf("  Downloading %s_RAW.tar from NCBI GEO into %s ...\n",
                gse_id, dest_dir))
    old_timeout <- getOption("timeout")
    options(timeout = max(1800, old_timeout))
    on.exit(options(timeout = old_timeout), add = TRUE)

    status <- download.file(geo_url, destfile = tar_path, mode = "wb", quiet = FALSE)
    if (status != 0 || !file.exists(tar_path) || file.info(tar_path)$size == 0) {
      unlink(tar_path)
      stop(sprintf("Download failed for %s from %s", gse_id, geo_url))
    }
  } else {
    cat(sprintf("  Using existing archive: %s\n", tar_path))
  }

  # Inspect tar archive entries and map each GSM to its member filename
  tar_members <- untar(tar_path, list = TRUE)
  extract_dir <- file.path(temp_dir, gse_id)
  dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)

  members_to_extract <- character(0)
  member_lookup      <- character(nrow(sub_map))

  for (i in seq_len(nrow(sub_map))) {
    gsm_id   <- sub_map$gsm[i]
    out_path <- expected_paths[i]

    matches <- tar_members[grepl(paste0("^", gsm_id, ".*\\.CEL\\.gz$"),
                                 tar_members, ignore.case = TRUE)]
    if (length(matches) == 0) {
      stop(sprintf("No .CEL.gz member matching %s found inside %s", gsm_id, tar_path))
    }
    member_lookup[i] <- matches[1]

    if (overwrite || !file.exists(out_path)) {
      members_to_extract <- c(members_to_extract, matches[1])
    }
  }

  if (length(members_to_extract) > 0) {
    cat(sprintf("  Extracting %d .CEL.gz files from %s ...\n",
                length(members_to_extract), basename(tar_path)))
    untar(tar_path, files = members_to_extract, exdir = extract_dir)

    for (i in seq_len(nrow(sub_map))) {
      out_path <- expected_paths[i]
      if (!overwrite && file.exists(out_path)) next

      gz_path <- file.path(extract_dir, member_lookup[i])
      if (!file.exists(gz_path)) {
        stop(sprintf("Extracted file missing: %s", gz_path))
      }
      con_in  <- gzfile(gz_path, open = "rb")
      con_out <- file(out_path, open = "wb")
      repeat {
        chunk <- readBin(con_in, what = "raw", n = 1048576L)
        if (length(chunk) == 0L) break
        writeBin(chunk, con_out)
      }
      close(con_in)
      close(con_out)
      unlink(gz_path)
    }
  }

  unlink(extract_dir, recursive = TRUE)
  cat(sprintf("  OK: %d / %d CEL files ready in %s\n",
              sum(file.exists(expected_paths)), nrow(sub_map), dest_dir))
  invisible(expected_paths)
}


# ── 4. Run downloads & extraction for GSE26049 and GSE57793 ───────────────────

fetch_and_extract_gse("GSE26049", GSE26049_DIR,
                      dplyr::filter(gsm_map, gse == "GSE26049"), TEMP_DIR)
fetch_and_extract_gse("GSE57793", GSE57793_DIR,
                      dplyr::filter(gsm_map, gse == "GSE57793"), TEMP_DIR)

unlink(TEMP_DIR, recursive = TRUE)


# ── 5. Write download manifest with MD5 checksums ─────────────────────────────

manifest <- gsm_map %>%
  mutate(
    cel_dir     = ifelse(gse == "GSE26049", GSE26049_DIR, GSE57793_DIR),
    cel_file    = paste0(internal_name, ".CEL"),
    full_path   = file.path(cel_dir, cel_file),
    file_exists = file.exists(full_path),
    md5         = ifelse(file_exists, unname(tools::md5sum(full_path)), NA_character_),
    cohort      = dplyr::case_when(
      gse == "GSE26049" ~ "dt1_GSE26049",
      gse == "GSE57793" ~ "dt2_GSE57793",
      TRUE              ~ "unknown"
    ),
    disease     = dplyr::case_when(
      grepl("^ET_",   internal_name) ~ "ET",
      grepl("^PV_",   internal_name) ~ "PV",
      grepl("^PMF_",  internal_name) ~ "PMF",
      grepl("^Ctrl_", internal_name) ~ "Control",
      TRUE                           ~ "Unknown"
    )
  ) %>%
  dplyr::select(gse, gsm, internal_name, cel_file, cohort, disease, file_exists, md5)

manifest_path <- file.path("data/00_raw", "download_manifest.txt")
write.table(manifest, manifest_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("\nManifest written to: %s\n", manifest_path))


# ── 6. Verify final counts dynamically ────────────────────────────────────────

cat("\n=== Final CEL file verification ===\n")
gse26049_cel <- list.files(GSE26049_DIR, pattern = "\\.CEL$", full.names = FALSE)
gse57793_cel <- list.files(GSE57793_DIR, pattern = "\\.CEL$", full.names = FALSE)

cat(sprintf("  GSE26049 (%s):\n", GSE26049_DIR))
cat(sprintf("    ET_a:    %d\n", sum(grepl("^ET_a_",   gse26049_cel))))
cat(sprintf("    PV_a:    %d\n", sum(grepl("^PV_a_",   gse26049_cel))))
cat(sprintf("    PMF_a:   %d\n", sum(grepl("^PMF_a_",  gse26049_cel))))
cat(sprintf("    Ctrl:    %d\n", sum(grepl("^Ctrl_",   gse26049_cel))))
cat(sprintf("    Total:   %d / %d mapped\n",
            length(gse26049_cel), sum(gsm_map$gse == "GSE26049")))

cat(sprintf("  GSE57793 (%s):\n", GSE57793_DIR))
cat(sprintf("    ET_b:    %d\n", sum(grepl("^ET_b_",   gse57793_cel))))
cat(sprintf("    PV_b:    %d\n", sum(grepl("^PV_b_",   gse57793_cel))))
cat(sprintf("    PMF_b:   %d\n", sum(grepl("^PMF_b_",  gse57793_cel))))
cat(sprintf("    Total:   %d / %d mapped\n",
            length(gse57793_cel), sum(gsm_map$gse == "GSE57793")))

cat(sprintf("  GRAND TOTAL: %d / %d mapped CEL files\n",
            length(gse26049_cel) + length(gse57793_cel), nrow(gsm_map)))

if (!all(manifest$file_exists)) {
  stop("Missing CEL files detected! Check download_manifest.txt.")
}


# ── 7. Log sessionInfo() ──────────────────────────────────────────────────────

sink(file.path(LOG_DIR, "download_geo_cel_files_sessionInfo.txt"))
cat("Script: src/download_geo_cel_files.R\n")
cat("Run timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")
print(sessionInfo())
sink()
cat("Session info saved to logs/download_geo_cel_files_sessionInfo.txt\n")
