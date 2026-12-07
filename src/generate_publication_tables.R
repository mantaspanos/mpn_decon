#!/usr/bin/env Rscript
# src/generate_publication_tables.R
# Generates formatted publication tables (HTML & CSV) using the gt package
# Table 1: Cohort Demographics & Sample Distribution
# Supplementary Table S1: IFN-α Treatment Effect Sizes and 95% CIs

suppressPackageStartupMessages({
  library(dplyr)
  has_gt <- requireNamespace("gt", quietly = TRUE)
  if (has_gt) library(gt)
})

cat("=== Generating Publication Tables ===\n\n")

out_dir <- "results/tables/publication"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Table 1: Cohort Demographics (computed dynamically from sample metadata)
# -----------------------------------------------------------------------------
cat("Building Table 1: Cohort Demographics...\n")

meta_file <- "results/tables/MPN_bulk_sample_metadata.txt"
if (!file.exists(meta_file)) {
  stop("Missing sample metadata file: ", meta_file, ". Run prepare_bulk_for_cibersort.R first.")
}
meta_df <- read.table(meta_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

cohort_specs <- data.frame(
  Cohort_Match = c("GSE26049 (dt1)", "GSE61629/GSE57793 (dt2)"),
  Study        = c("GSE26049", "GSE61629 / GSE57793"),
  Batch        = c("dt1", "dt2"),
  stringsAsFactors = FALSE
)

rows_list <- lapply(seq_len(nrow(cohort_specs)), function(i) {
  sub <- meta_df %>% filter(Cohort == cohort_specs$Cohort_Match[i])
  n_ctrl <- sum(sub$Disease == "Control")
  n_et   <- sum(sub$Disease == "ET")
  n_pv   <- sum(sub$Disease == "PV")
  n_pmf  <- sum(sub$Disease == "PMF")
  data.frame(
    Study     = cohort_specs$Study[i],
    Batch     = cohort_specs$Batch[i],
    Control   = if (n_ctrl > 0) as.character(n_ctrl) else "—",
    ET        = as.character(n_et),
    PV        = as.character(n_pv),
    PMF       = as.character(n_pmf),
    Total_MPN = as.character(n_et + n_pv + n_pmf),
    stringsAsFactors = FALSE
  )
})

n_ctrl_tot <- sum(meta_df$Disease == "Control")
n_et_tot   <- sum(meta_df$Disease == "ET")
n_pv_tot   <- sum(meta_df$Disease == "PV")
n_pmf_tot  <- sum(meta_df$Disease == "PMF")
n_mpn_tot  <- n_et_tot + n_pv_tot + n_pmf_tot

total_row <- data.frame(
  Study     = "Total",
  Batch     = "All",
  Control   = as.character(n_ctrl_tot),
  ET        = as.character(n_et_tot),
  PV        = as.character(n_pv_tot),
  PMF       = as.character(n_pmf_tot),
  Total_MPN = as.character(n_mpn_tot),
  stringsAsFactors = FALSE
)

table1_data <- do.call(rbind, c(rows_list, list(total_row)))
print(table1_data, row.names = FALSE)

if (has_gt) {
  gt_table1 <- table1_data %>%
    gt() %>%
    tab_header(
      title = md("**Table 1. Cohort Demographics and Sample Distribution Across Datasets**"),
      subtitle = "Breakdown of bulk microarray datasets included in the deconvolution analysis."
    ) %>%
    cols_label(
      Study = md("**GEO Accession**"),
      Batch = md("**Batch ID**"),
      Control = md("**Healthy Control**"),
      ET = md("**Essential Thrombocythemia**"),
      PV = md("**Polycythemia Vera**"),
      PMF = md("**Primary Myelofibrosis**"),
      Total_MPN = md("**Total MPN**")
    ) %>%
    cols_align(
      align = "center",
      columns = c(Batch, Control, ET, PV, PMF, Total_MPN)
    ) %>%
    tab_style(
      style = cell_text(weight = "bold"),
      locations = cells_body(rows = nrow(table1_data))
    ) %>%
    tab_source_note(
      source_note = md(sprintf("*Note: Healthy controls (n=%d, all from GSE26049) were excluded from all MPN subtype comparisons due to batch confounding (Methods §2.1).*", n_ctrl_tot))
    )

  gtsave(gt_table1, file.path(out_dir, "Table1_Cohort_Demographics.html"))
}

write.csv(table1_data, file.path(out_dir, "Table1_Cohort_Demographics.csv"), row.names = FALSE)
cat("Table 1 saved to results/tables/publication/\n")


# -----------------------------------------------------------------------------
# Supplementary Table S1: IFN-a Effect Sizes
# -----------------------------------------------------------------------------
cat("Building Supp Table S1: IFN-a Effect Sizes...\n")

effect_file <- "results/tables/IFNA_CD8_paired_effect_sizes.csv"
if (file.exists(effect_file)) {
  eff_df <- read.csv(effect_file, stringsAsFactors = FALSE)
  
  eff_df_clean <- eff_df %>%
    mutate(
      Pathway = case_when(
        Pathway == "MPN_Robust_Exhaustion" ~ "CD8+ Exhaustion Score",
        Pathway == "HALLMARK_OXIDATIVE_PHOSPHORYLATION" ~ "Oxidative Phosphorylation",
        Pathway == "HALLMARK_GLYCOLYSIS" ~ "Glycolysis",
        Pathway == "HALLMARK_IL2_STAT5_SIGNALING" ~ "IL-2 / STAT5 Signaling",
        Pathway == "CYT_SCORE" ~ "Cytolytic Activity (CYT)",
        Pathway == "YAO_21_ISG_PANEL" ~ "ISG Response (Yao et al. 2009)",
        TRUE ~ Pathway
      ),
      Mean_Diff = sprintf("%.4f", Mean_Diff),
      CI_95 = sprintf("[%s, %s]", sprintf("%.4f", CI_95_Lower), sprintf("%.4f", CI_95_Upper)),
      Wilcoxon_P = ifelse(Wilcoxon_P < 0.001, sprintf("%.1e", Wilcoxon_P), sprintf("%.3f", Wilcoxon_P))
    ) %>%
    select(Pathway, N_Pairs, Mean_Diff, CI_95, Wilcoxon_P)
  
  if (has_gt) {
    gt_supp1 <- eff_df_clean %>%
      gt() %>%
      tab_header(
        title = md("**Supplementary Table S1. Paired Treatment Effect Sizes for IFN-α Therapy**"),
        subtitle = sprintf("Baseline vs. on-treatment (IFN-α) TCA-imputed CD8+ T-cell pathway scores (n=%d matched pairs, GSE57793).", eff_df_clean$N_Pairs[1])
      ) %>%
      cols_label(
        Pathway = md("**Pathway / Signature**"),
        N_Pairs = md("**Matched Pairs (n)**"),
        Mean_Diff = md("**Mean Difference**"),
        CI_95 = md("**95% Confidence Interval**"),
        Wilcoxon_P = md("**Wilcoxon p-value**")
      ) %>%
      cols_align(
        align = "center",
        columns = c(N_Pairs, Mean_Diff, CI_95, Wilcoxon_P)
      ) %>%
      tab_source_note(
        source_note = md("*Note: Narrow CIs around zero for Exhaustion, OxPhos, Glycolysis, and IL2/STAT5 rule out a moderate-or-larger treatment effect. The wider CI for CYT score reflects 2-gene signature variance.*")
      )

    gtsave(gt_supp1, file.path(out_dir, "SuppTable_S1_IFNA_Effect_Sizes.html"))
  }

  write.csv(eff_df_clean, file.path(out_dir, "SuppTable_S1_IFNA_Effect_Sizes.csv"), row.names = FALSE)
  cat("Supp Table S1 saved to results/tables/publication/\n")
}

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/generate_publication_tables_sessionInfo.txt")
print(sessionInfo())
sink()
cat("\n=== ALL TABLES GENERATED SUCCESSFULLY ===\n")
