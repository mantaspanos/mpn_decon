#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

cat("=== Checking ISG Robustness (Outlier Removal) ===\n")
plot_data <- read.csv("results/tables/IFNA_plot_data.csv", stringsAsFactors = FALSE)

isg_data <- plot_data %>% 
  filter(Compartment == "CD8", GeneSet == "YAO_21_ISG_PANEL")

wide <- pivot_wider(isg_data, id_cols = PatientCode, names_from = TimepointLabel, values_from = Score)
colnames(wide) <- c("PatientCode", "Pre", "Post")

# Identify the outlier (the patient with the highest Post score)
outlier_patient <- wide$PatientCode[which.max(wide$Post)]

cat(sprintf("Identified max outlier patient: %s (Post score: %.3f)\n", 
            outlier_patient, max(wide$Post, na.rm=TRUE)))

wide_no_outlier <- wide %>% filter(PatientCode != outlier_patient)

wt_all <- wilcox.test(wide$Post, wide$Pre, paired=TRUE, exact=FALSE)
wt_no_outlier <- wilcox.test(wide_no_outlier$Post, wide_no_outlier$Pre, paired=TRUE, exact=FALSE)

cat(sprintf("Original Paired Wilcoxon p-value (n=%d): %.3e\n", nrow(wide), wt_all$p.value))
cat(sprintf("Without Outlier Paired Wilcoxon p-value (n=%d): %.3e\n", nrow(wide_no_outlier), wt_no_outlier$p.value))

dir.create("logs", recursive = TRUE, showWarnings = FALSE)
sink("logs/check_isg_outlier_robustness_sessionInfo.txt")
print(sessionInfo())
sink()
cat("==================================================\n")
