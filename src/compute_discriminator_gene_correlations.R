#!/usr/bin/env Rscript
# src/compute_discriminator_gene_correlations.R
#
# Purpose: Compute and save the three Section 1 placeholder numbers:
#   N              = number of discriminator genes (|logFC| > 2, max logCPM > 1)
#   CD8_disc_R     = Spearman r, TCA CD8 vs real CD8  (discriminator genes only)
#   MONO_disc_R    = Spearman r, TCA CD8 vs real Mono (discriminator genes only)
#
# These are the core validation numbers for Section 1 of the manuscript.

cat("=== Computing Discriminator Gene Correlations for Section 1 ===\n\n")

corr_file <- "results/tables/gold_standard_validation/TCA_vs_scRNA_transcriptome_correlation.csv"
if (!file.exists(corr_file)) stop("File not found: ", corr_file)

df <- read.csv(corr_file, stringsAsFactors = FALSE)
cat(sprintf("Total genes in correlation table: %d\n", nrow(df)))

# Apply discriminator filter: |logFC| > 2.0 AND max scRNA expr > 1.0
disc <- df[abs(df$LogFC_CD8_vs_Mono) > 2.0 & df$Max_scRNA_Expr > 1.0, ]
N_disc <- nrow(disc)
cat(sprintf("Discriminator genes (|logFC|>2, maxExpr>1): %d\n\n", N_disc))

# Spearman correlations on discriminator gene set
r_cd8  <- cor(disc$TCA_Imputed_CD8, disc$scRNA_Real_CD8,  method = "spearman")
r_mono <- cor(disc$TCA_Imputed_CD8, disc$scRNA_Real_Mono, method = "spearman")

p_cd8  <- cor.test(disc$TCA_Imputed_CD8, disc$scRNA_Real_CD8,  method = "spearman", exact = FALSE)$p.value
p_mono <- cor.test(disc$TCA_Imputed_CD8, disc$scRNA_Real_Mono, method = "spearman", exact = FALSE)$p.value

cat("=== SECTION 1 MANUSCRIPT NUMBERS ===\n")
cat(sprintf("  [N]           = %d  (discriminator genes)\n", N_disc))
cat(sprintf("  [CD8_disc_R]  = %.3f (p = %.2e)  TCA CD8 vs real CD8\n", r_cd8, p_cd8))
cat(sprintf("  [MONO_disc_R] = %.3f (p = %.2e)  TCA CD8 vs real Mono (negative control)\n\n", r_mono, p_mono))

# ── Permutation null reference (1,000 gene-label shuffles, fixed seed) ───────
set.seed(42)
obs_gap  <- r_cd8 - r_mono
null_cd8 <- replicate(1000, cor(sample(disc$TCA_Imputed_CD8), disc$scRNA_Real_CD8, method = "spearman"))
null_gap <- replicate(1000, {
  shuf <- sample(disc$TCA_Imputed_CD8)
  cor(shuf, disc$scRNA_Real_CD8, method = "spearman") - cor(shuf, disc$scRNA_Real_Mono, method = "spearman")
})
emp_p_gap <- (sum(null_gap >= obs_gap) + 1) / (length(null_gap) + 1)

cat(sprintf("  [DELTA_R]     = %.3f (1000-perm null mean = %.4f, 95%% CI = [%.3f, %.3f], emp p = %.4f)\n\n",
            obs_gap, mean(null_gap), quantile(null_gap, 0.025), quantile(null_gap, 0.975), emp_p_gap))

# Save to file so numbers are never lost
out_file <- "results/tables/gold_standard_validation/section1_discriminator_stats.csv"
out_df <- data.frame(
  Metric    = c("N_discriminator_genes", "Spearman_r_TCA_vs_CD8", "Spearman_r_TCA_vs_Mono",
                "Delta_R_CD8_minus_Mono", "PermNull_Delta_R_CI_Lower", "PermNull_Delta_R_CI_Upper"),
  Value     = c(N_disc, round(r_cd8, 4), round(r_mono, 4),
                round(obs_gap, 4), round(unname(quantile(null_gap, 0.025)), 4), round(unname(quantile(null_gap, 0.975)), 4)),
  p_value   = c(NA, p_cd8, p_mono, emp_p_gap, NA, NA),
  stringsAsFactors = FALSE
)
write.csv(out_df, out_file, row.names = FALSE)
cat(sprintf("Numbers saved to: %s\n", out_file))
cat("=== DONE ===\n")
