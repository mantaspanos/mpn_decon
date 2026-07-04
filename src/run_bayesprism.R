#!/usr/bin/env Rscript

# run_bayesprism.R
# Runs the BayesPrism deconvolution to extract cell fractions and imputed expression

suppressPackageStartupMessages({
  library(BayesPrism)
})

cat("=== Step 1: Loading Inputs ===\n")
inputs <- readRDS("results/tables/bayesprism_inputs.rds")

sc.dat <- as.matrix(inputs$sc_dat)
bk.dat <- as.matrix(inputs$bk_dat)
cell.type.labels <- as.character(inputs$cell_types)

cat("=== Step 2: Collapsing to GEP (Fast Mode) ===\n")
# To avoid the 4-day runtime, we collapse the 3,000 cells into 10 'pseudo-bulk' profiles (one per cell type).
# This reduces the reference matrix from 13,527x3,000 to 13,527x10.
unique_ct <- unique(cell.type.labels)
sc.gep <- matrix(0, nrow = length(unique_ct), ncol = ncol(sc.dat))
rownames(sc.gep) <- unique_ct
colnames(sc.gep) <- colnames(sc.dat)

for (ct in unique_ct) {
  # Sum raw counts across all cells of this type
  sc.gep[ct, ] <- colSums(sc.dat[cell.type.labels == ct, , drop = FALSE])
}

cat("=== Step 3: Constructing PRISM object ===\n")
# Notice input.type is now "GEP" and we pass the collapsed matrix
# For GEP, the rownames are the cell types, so we use them for the labels
myPrism <- new.prism(
  reference = sc.gep, 
  mixture = bk.dat,
  input.type = "GEP", 
  cell.type.labels = rownames(sc.gep), 
  cell.state.labels = rownames(sc.gep),
  key = NULL,
  outlier.cut = 0.01,
  outlier.fraction = 0.1
)

cat("=== Step 4: Running PRISM (Fast MAP Estimation) ===\n")
# Using update.gibbs = FALSE completely skips the heavy Gibbs sampling
# and instead uses the initial Maximum A Posteriori (MAP) estimation.
# This forces BayesPrism to finish in seconds/minutes instead of days.
res <- run.prism(prism = myPrism, n.cores = 4, update.gibbs = FALSE)

cat("=== Step 5: Extracting Fractions ===\n")
# Extract cell fractions (theta)
theta <- get.fraction(bp = res,
                      which.theta = "final",
                      state.or.type = "type")

write.csv(theta, "results/tables/BayesPrism_fractions.csv", row.names = TRUE)
cat("Fractions saved to results/tables/BayesPrism_fractions.csv\n")

cat("=== Step 6: Extracting Imputed Expression (CD8 Compartments) ===\n")
# Extract High-Resolution expression (Z) for our cell types of interest
# get.exp returns a 3D array or a list of matrices.
# According to BayesPrism 2.0 docs, get.exp with cell.name returns a matrix (samples x genes)
Z_exhausted <- get.exp(bp = res,
                       state.or.type = "type",
                       cell.name = "CD8_Exhausted")
write.csv(Z_exhausted, "results/tables/BayesPrism_CD8_Exhausted_expression.csv", row.names = TRUE)

Z_effector <- get.exp(bp = res,
                      state.or.type = "type",
                      cell.name = "CD8_Effector")
write.csv(Z_effector, "results/tables/BayesPrism_CD8_Effector_expression.csv", row.names = TRUE)

cat("Imputed expressions saved.\n")
cat("ALL DONE!\n")
