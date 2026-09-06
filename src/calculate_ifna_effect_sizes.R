#!/usr/bin/env Rscript
# src/calculate_ifna_effect_sizes.R
# Calculates paired mean differences and 95% CIs for the IFNA recovery analysis
# to demonstrate that the failure to rescue is a "true null" (narrow CIs around zero)
# rather than merely underpowered.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

cat("=== Calculating IFNA Paired Effect Sizes & 95% CIs ===\n")

plot_data_file <- "results/tables/IFNA_plot_data.csv"
if (!file.exists(plot_data_file)) {
  stop("Missing IFNA_plot_data.csv. Run run_ifna_recovery_analysis.R first.")
}

plot_data <- read.csv(plot_data_file, stringsAsFactors = FALSE)

# Focus strictly on CD8+ compartment for Figure 4
plot_data <- plot_data %>% filter(Compartment == "CD8")

# Get unique genesets
genesets <- unique(plot_data$GeneSet)

results <- list()

for (gs in genesets) {
  # Subset and pivot wide
  wide_df <- plot_data %>% 
    filter(GeneSet == gs) %>%
    select(PatientCode, TimepointLabel, Score) %>%
    pivot_wider(names_from = TimepointLabel, values_from = Score) %>%
    drop_na()
  
  # Calculate paired differences (Post - Pre)
  wide_df$Delta <- wide_df$`IFN-alpha2` - wide_df$Baseline
  
  # Compute mean difference, standard error, and 95% CI using t-distribution
  n <- nrow(wide_df)
  mean_diff <- mean(wide_df$Delta)
  se_diff <- sd(wide_df$Delta) / sqrt(n)
  
  # 95% CI multiplier
  t_crit <- qt(0.975, df = n - 1)
  
  ci_lower <- mean_diff - (t_crit * se_diff)
  ci_upper <- mean_diff + (t_crit * se_diff)
  
  # Also re-run the paired Wilcoxon test to get the exact p-value for context
  wt <- wilcox.test(wide_df$`IFN-alpha2`, wide_df$Baseline, paired = TRUE, exact = FALSE)
  
  results[[gs]] <- data.frame(
    Compartment = "CD8",
    Pathway = gs,
    N_Pairs = n,
    Mean_Diff = mean_diff,
    CI_95_Lower = ci_lower,
    CI_95_Upper = ci_upper,
    Wilcoxon_P = wt$p.value
  )
}

final_df <- do.call(rbind, results)

out_file <- "results/tables/IFNA_CD8_paired_effect_sizes.csv"
write.csv(final_df, out_file, row.names = FALSE)

cat("\nEffect Size Results:\n")
print(final_df)
cat(sprintf("\nSaved to: %s\n", out_file))
cat("=== DONE ===\n")
