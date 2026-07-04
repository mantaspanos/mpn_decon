#!/usr/bin/env Rscript
# diagnose_exhaustion.R – examine distribution of CD8_Exhausted fractions

cust <- read.csv("results/tables/CIBERSORTx_results/custom_scRNAseq_ref.csv", check.names = FALSE)
condition <- ifelse(grepl("^Ctrl", cust$Mixture), "Healthy", "ET/MPN")

exhausted <- cust$CD8_Exhausted
effector  <- cust$CD8_Effector

cat("=== CD8_Exhausted distribution ===\n")
cat(sprintf("Samples with CD8_Exhausted > 0: %d / %d (%.0f%%)\n",
            sum(exhausted > 0), nrow(cust), 100*mean(exhausted > 0)))
cat(sprintf("ET samples with CD8_Exhausted > 0: %d / %d\n",
            sum(exhausted[condition=="ET/MPN"] > 0), sum(condition=="ET/MPN")))
cat(sprintf("Healthy samples with CD8_Exhausted > 0: %d / %d\n",
            sum(exhausted[condition=="Healthy"] > 0), sum(condition=="Healthy")))
cat("\nQuantiles of CD8_Exhausted (all samples):\n")
print(round(quantile(exhausted, c(0, .25, .5, .75, .9, .95, 1)), 5))

cat("\n=== Exhaustion ratio (among CD8+ samples only) ===\n")
ratio <- exhausted / (exhausted + effector + 1e-9)
has_cd8 <- (exhausted + effector) > 0.01
cat(sprintf("Samples with any CD8 detected: %d\n", sum(has_cd8)))
if (sum(has_cd8) > 0) {
  cat("Exhaustion ratio in ET:\n")
  print(summary(ratio[condition=="ET/MPN" & has_cd8]))
  cat("Exhaustion ratio in Healthy:\n")
  print(summary(ratio[condition=="Healthy" & has_cd8]))
}

cat("\n=== P-value among CD8-detectable samples ===\n")
if (sum(has_cd8 & condition=="ET/MPN") > 5 & sum(has_cd8 & condition=="Healthy") > 2) {
  wt2 <- wilcox.test(ratio[has_cd8 & condition=="ET/MPN"],
                      ratio[has_cd8 & condition=="Healthy"])
  cat(sprintf("Wilcoxon p (exhaustion ratio | CD8 detected): %.4f\n", wt2$p.value))
}
