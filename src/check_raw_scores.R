#!/usr/bin/env Rscript
# src/check_raw_scores.R

cd8 <- read.csv("results/tables/TCA_CD8_ssGSEA_scores.csv", check.names = FALSE)

# Select target pathways
pathways <- c(
  "MPN_Robust_Exhaustion",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_IL2_STAT5_SIGNALING"
)

cat("=== Raw Mean ssGSEA Scores by Subtype in CD8 ===\n")
for(path in pathways) {
  cat("\nPathway:", path, "\n")
  print(tapply(cd8[[path]], cd8$Subtype, mean, na.rm=TRUE))
}
