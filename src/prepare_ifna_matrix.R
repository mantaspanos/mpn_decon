#!/usr/bin/env Rscript
# src/prepare_ifna_matrix.R

suppressPackageStartupMessages({
  library(affy)
  library(hgu133plus2.db)
  library(dplyr)
  library(tibble)
})

cat("=== Step 1: Identifying perfectly matched paired CEL files ===\n")

cel_dir <- "data/00_raw/MPN_microarray_CEL"
all_b_files <- list.files(cel_dir, pattern=".*_b_.*\\.CEL$", full.names=TRUE)
basenames <- basename(all_b_files)

df <- data.frame(File = all_b_files, Basename = basenames, stringsAsFactors = FALSE)
df$PatientCode <- NA
df$Timepoint <- NA

for(i in seq_len(nrow(df))) {
  b <- df$Basename[i]
  m <- regexpr("_([A-Za-z]+)([12])(_|\\.CEL$)", b)
  if(m > 0) {
    matched_str <- regmatches(b, m)
    # Remove leading underscore
    patient <- gsub("^_", "", matched_str)
    # Remove the number + suffix
    patient <- gsub("[12].*", "", patient)
    
    # Extract the 1 or 2
    timepoint <- gsub(".*([12]).*", "\\1", matched_str)
    
    df$PatientCode[i] <- patient
    df$Timepoint[i] <- timepoint
  }
}

df <- df[!is.na(df$PatientCode), ]
counts <- table(df$PatientCode)
paired_codes <- names(counts[counts == 2])

df_paired <- df[df$PatientCode %in% paired_codes, ]
df_paired <- df_paired[order(df_paired$PatientCode, df_paired$Timepoint), ]

cat(sprintf("Found %d matched pairs (%d CEL files total)\n", length(paired_codes), nrow(df_paired)))

cat("\n=== Step 2: Running joint RMA normalization on the 66 paired files ===\n")
affy_batch <- ReadAffy(filenames = df_paired$File)
exprs_log2 <- exprs(rma(affy_batch))

colnames(exprs_log2) <- gsub("\\.CEL$", "", colnames(exprs_log2))

cat("\n=== Step 3: Probeset -> Gene Symbol deduplication ===\n")
symb <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = rownames(exprs_log2),
  columns = c("SYMBOL"),
  keytype = "PROBEID"
)
symb <- symb[!is.na(symb$SYMBOL) & symb$SYMBOL != "", ]
symb <- symb[!duplicated(symb$PROBEID), ]

exprs_annotated <- exprs_log2[symb$PROBEID, ] %>%
  as.data.frame() %>%
  rownames_to_column("PROBEID") %>%
  left_join(symb, by = "PROBEID") %>%
  mutate(probe_median = apply(dplyr::select(., -PROBEID, -SYMBOL), 1, median)) %>%
  group_by(SYMBOL) %>%
  slice_max(probe_median, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(-PROBEID, -probe_median) %>%
  rename(GeneSymbol = SYMBOL) %>%
  relocate(GeneSymbol)

cat(sprintf("Final matrix size: %d genes x %d samples\n", 
            nrow(exprs_annotated), ncol(exprs_annotated) - 1))

out_file <- "results/tables/IFNA_paired_bulk_expression.txt"
write.table(exprs_annotated, out_file, sep="\t", quote=FALSE, row.names=FALSE)
cat("Saved to", out_file, "\n")

df_paired$SampleName <- gsub("\\.CEL$", "", df_paired$Basename)
write.csv(df_paired[, c("SampleName", "PatientCode", "Timepoint")], 
          "results/tables/IFNA_patient_mapping.csv", row.names=FALSE)
cat("Saved patient mapping to results/tables/IFNA_patient_mapping.csv\n")
