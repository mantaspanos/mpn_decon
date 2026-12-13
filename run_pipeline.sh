#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh — MPN Deconvolution Full Execution Pipeline
#
# Usage:
#   bash run_pipeline.sh all         # Run the full pipeline end-to-end
#   bash run_pipeline.sh sc          # Phase 1: single-cell reference only
#   bash run_pipeline.sh bulk        # Phase 2: bulk download + RMA only
#   bash run_pipeline.sh deconv      # Phase 4: bMIND, TCA, GSVA scoring
#   bash run_pipeline.sh stats       # Phase 5: statistical analyses
#   bash run_pipeline.sh figures     # Phase 6: figures and tables
#
# IMPORTANT — Manual step required at Phase 3 (CIBERSORTx):
#   CIBERSORTx is a web service (https://cibersortx.stanford.edu) that
#   cannot be automated locally (waiting time for getting a cibersort container are long).The pipeline will pause and print
#   instructions.  Resume with:  bash run_pipeline.sh deconv
#
# Prerequisites:
#   - R >= 4.4 with all packages in config/environment.yml installed
#   - conda activate mpn_decon   (or equivalent R library path)
#   - Internet access for GEO downloads (Phases 1 and 2)
# =============================================================================

set -euo pipefail

MODE="${1:-all}"
RSCRIPT="${RSCRIPT:-Rscript}"
LOG_DIR="logs"
mkdir -p "$LOG_DIR"

ts() { date '+%Y-%m-%d %H:%M:%S'; }

log_phase() {
    echo ""
    echo "======================================================================"
    echo " $(ts)  $1"
    echo "======================================================================"
}

run_r() {
    local script="$1"
    local label="$2"
    echo "  [$(ts)] Running: $label"
    "$RSCRIPT" "$script" 2>&1 | tee -a "$LOG_DIR/$(basename "$script" .R).log"
    echo "  [$(ts)] ✓ Done: $label"
}


# ==============================================================================
# Phase 1 — Single-Cell Reference Generation
# ==============================================================================
run_sc() {
    log_phase "Phase 1: Single-Cell Reference Generation"

    echo "[1/9] Download GSE244589 (MPN scRNA backbone)..."
    run_r src/download_gse244589.R "download_gse244589"

    echo "[2/9] QC GSE244589..."
    run_r src/qc_gse244589.R "qc_gse244589"

    echo "[3/10] Filter GSE244589 & post-filter audit..."
    run_r src/filter_gse244589.R "filter_gse244589"
    run_r src/postfilter_check.R "postfilter_check"

    echo "[4/9] Annotate GSE244589 cell types (Seurat + SingleR)..."
    run_r src/annotate_gse244589.R "annotate_gse244589"

    echo "[5/9] Download GSE188288 (Neutrophil backbone)..."
    run_r src/download_gse188288.R "download_gse188288"

    echo "[6/9] QC GSE188288..."
    run_r src/qc_gse188288.R "qc_gse188288"

    echo "[7/9] Filter GSE188288..."
    run_r src/filter_gse188288.R "filter_gse188288"

    echo "[8/9] Decontaminate GSE188288 (remove T-cell / RBC contamination)..."
    run_r src/decontaminate_gse188288.R "decontaminate_gse188288"

    echo "[9/9] Build CIBERSORTx single-cell signature matrix..."
    run_r src/build_signature_matrix.R "build_signature_matrix"

    echo ""
    echo "✓ Phase 1 complete."
    echo "  Output: results/tables/CIBERSORTx_scRNA_reference.txt"
}


# ==============================================================================
# Phase 2 — Bulk Data Download & RMA Preprocessing
# ==============================================================================
run_bulk() {
    log_phase "Phase 2: Bulk Microarray Download & RMA Preprocessing"

    echo "[1/3] Download GEO CEL files (GSE26049, GSE57793)..."
    run_r src/download_geo_cel_files.R "download_geo_cel_files"

    echo "[2/3] Joint RMA normalisation + treated-sample exclusion..."
    run_r src/prepare_bulk_for_cibersort.R "prepare_bulk_for_cibersort"

    echo "[3/3] Prepare IFN-alpha paired bulk expression matrix..."
    run_r src/prepare_ifna_matrix.R "prepare_ifna_matrix"

    echo ""
    echo "✓ Phase 2 complete."
    echo "  Outputs:"
    echo "    results/tables/MPN_bulk_log2_RMA.txt            (for bMIND / GSVA)"
    echo "    results/tables/MPN_bulk_linear_CIBERSORTx_input.txt  (for CIBERSORTx)"
    echo "    results/tables/IFNA_paired_bulk_expression_log2.txt   (for IFN-a paired analysis)"
    echo "    results/tables/MPN_bulk_sample_metadata.txt"
}


# ==============================================================================
# Phase 3 — CIBERSORTx (MANUAL WEB STEP — cannot be automated)
# ==============================================================================
check_cibersortx() {
    log_phase "Phase 3: CIBERSORTx Cell-Fraction Estimation (MANUAL STEP)"

    RESULTS_FILE_1="results/tables/CIBERSORTx_results/LM22_ref.csv"
    RESULTS_FILE_2="results/tables/CIBERSORTx_results/custom_scRNAseq_ref.csv"
    RESULTS_FILE_3="results/tables/CIBERSORTx_IFNA_paired_bulk_expression_linear.csv"

    if [ -f "$RESULTS_FILE_1" ] && [ -f "$RESULTS_FILE_2" ] && [ -f "$RESULTS_FILE_3" ]; then
        echo "✓ CIBERSORTx results files detected (baseline LM22, custom scRNA, & paired IFN-a2) — proceeding."
    else
        echo ""
        echo "  ┌────────────────────────────────────────────────────────────────┐"
        echo "  │  ACTION REQUIRED — CIBERSORTx web upload (THREE RUNS)          │"
        echo "  │                                                                │"
        echo "  │  Go to:  https://cibersortx.stanford.edu / Impute Cell Fractions"
        echo "  │                                                                │"
        echo "  │  RUN 1: Baseline LM22 Proportions (bMIND/TCA Imputation)       │"
        echo "  │  - Mixture file: results/tables/MPN_bulk_linear_CIBERSORTx_input.txt"
        echo "  │  - Signature matrix file: LM22 (built-in 22 immune cell types) │"
        echo "  │  - Batch correction: Enable B-Mode                             │"
        echo "  │  - Quantile normalization: Disable (data is pre-RMA'd)         │"
        echo "  │  - Save results to: results/tables/CIBERSORTx_results/LM22_ref.csv"
        echo "  │                                                                │"
        echo "  │  RUN 2: Custom scRNA-seq reference (Concordance Validation)    │"
        echo "  │  - Mixture file: results/tables/MPN_bulk_linear_CIBERSORTx_input.txt"
        echo "  │  - Signature matrix: built from results/tables/CIBERSORTx_scRNA_reference.txt"
        echo "  │  - Batch correction: Enable B-Mode                             │"
        echo "  │  - Quantile normalization: Disable                             │"
        echo "  │  - Save results to: results/tables/CIBERSORTx_results/custom_scRNAseq_ref.csv"
        echo "  │                                                                │"
        echo "  │  RUN 3: Paired IFN-a2 (GSE57793) LM22 Proportions              │"
        echo "  │  - Mixture file: results/tables/IFNA_paired_bulk_expression_linear.txt"
        echo "  │  - Signature matrix file: LM22 (built-in 22 immune cell types) │"
        echo "  │  - Batch correction: Enable B-Mode                             │"
        echo "  │  - Quantile normalization: Disable                             │"
        echo "  │  - Save results to: results/tables/CIBERSORTx_IFNA_paired_bulk_expression_linear.csv"
        echo "  │                                                                │"
        echo "  │  Then resume with:  bash run_pipeline.sh deconv               │"
        echo "  └────────────────────────────────────────────────────────────────┘"
        echo ""
        if [ "${MODE}" = "all" ]; then
            echo "  Pipeline paused at Phase 3. Re-run 'bash run_pipeline.sh deconv'"
            echo "  once BOTH CIBERSORTx results are downloaded."
            exit 0
        fi
    fi
}


# ==============================================================================
# Phase 4 — Cell-Type Imputation & Scoring (bMIND, TCA, GSVA)
# ==============================================================================
run_deconv() {
    log_phase "Phase 4: Cell-Type Imputation & Pathway Scoring"

    echo "[1/4] Fetch exhaustion gene signatures from MSigDB..."
    run_r src/derive_exhaustion_signature.R "derive_exhaustion_signature"

    echo "[2/4] Bulk enrichment scoring (GSVA, ssGSEA, singscore)..."
    run_r src/run_enrichment_scoring.R "run_enrichment_scoring"

    echo "[3/4] bMIND Bayesian cell-type-specific expression imputation (target signatures)..."
    echo "      Requires MIND package (devtools::install_github('randel/MIND'))"
    run_r src/run_bmind_subset.R "run_bmind_subset"

    echo "[4/4] TCA (Tensor Composition Analysis) CTS imputation & multi-compartment scoring..."
    run_r src/run_tca.R "run_tca"
    run_r src/run_tca_dual_compartment.R "run_tca_dual_compartment"

    echo ""
    echo "✓ Phase 4 complete."
    echo "  Outputs:"
    echo "    results/tables/bmind_subset/bMIND_subset_expression.rds"
    echo "    results/tables/TCA_CTS_expression.rds"
    echo "    results/tables/bulk_GSVA_scores.txt"
}


# ==============================================================================
# Phase 5 — Statistical Analyses
# ==============================================================================
run_stats() {
    log_phase "Phase 5: Statistical & Functional Analyses"

    echo "[1/9] CD8 T-cell bMIND compartment analysis (exhaustion + metabolism)..."
    run_r src/analyze_bmind_cd8.R "analyze_bmind_cd8"

    echo "[2/9] CD4 specificity control analysis..."
    run_r src/analyze_bmind_cd4_specificity.R "analyze_bmind_cd4_specificity"

    echo "[3/9] Batch-stratified correlation check across public cohorts (GSE26049, GSE61629/GSE57793)..."
    run_r src/check_batch_stratified_correlation.R "check_batch_stratified_correlation"

    echo "[4/9] Microenvironment ROS & Parainflammation vs CD8 OxPhos/CYT..."
    run_r src/run_bmind_microenvironment_correlation.R "run_bmind_microenvironment_correlation"

    echo "[5/9] Benchmark TCA vs scRNA-seq lineage specificity & proportions..."
    run_r src/benchmark_tca_and_proportions.R "benchmark_tca_and_proportions"

    echo "[6/9] Compute Section 1 discriminator gene correlations..."
    run_r src/compute_discriminator_gene_correlations.R "compute_discriminator_gene_correlations"

    echo "[7/9] IFN-alpha2 recovery & ISG positive-control analysis (GSE57793)..."
    run_r src/run_ifna_recovery_analysis.R "run_ifna_recovery_analysis"

    echo "[8/9] IFN-alpha2 paired effect sizes & 95% CIs (GSE57793)..."
    run_r src/calculate_ifna_effect_sizes.R "calculate_ifna_effect_sizes"

    echo "[9/12] ISG robustness & outlier sensitivity checks..."
    run_r src/check_isg_outlier_robustness.R "check_isg_outlier_robustness"
    run_r src/check_bulk_isg.R "check_bulk_isg"

    echo "[10/12] CIBERSORTx LM22 vs custom scRNA-seq reference concordance..."
    run_r src/compare_cibersortx_results.R "compare_cibersortx_results"

    echo "[11/12] High vs Low CD8+ exhaustion differential expression..."
    run_r src/high_vs_low_exhaustion_DE.R "high_vs_low_exhaustion_DE"

    echo "[12/12] Cross-algorithm TCA vs bMIND concordance on paired IFN-alpha2 cohort..."
    run_r src/compare_tca_bmind_ifna.R "compare_tca_bmind_ifna"

    echo ""
    echo "✓ Phase 5 complete."
}


# ==============================================================================
# Phase 6 — Figures & Manuscript Tables
# ==============================================================================
run_figures() {
    log_phase "Phase 6: Publication Figures & Tables"

    echo "[1/7] Figure 1 — Deconvolution framework validation..."
    run_r src/generate_fig1_validation.R "generate_fig1_validation"

    echo "[2/7] Figure 2 — Core finding (CD8 exhaustion in MPN)..."
    run_r src/generate_fig2_core_finding.R "generate_fig2_core_finding"

    echo "[3/7] Figure 3 — MPN subtype stratification..."
    run_r src/generate_fig3_subtypes.R "generate_fig3_subtypes"

    echo "[4/7] Figure 4 — IFN-alpha2 treatment recovery..."
    run_r src/generate_fig4_ifna_recovery.R "generate_fig4_ifna_recovery"

    echo "[5/7] Supplementary figures (S2 CD4, S3 Heatmap, S4 Parainflammation)..."
    run_r src/generate_suppfig_s2_cd4.R         "generate_suppfig_s2_cd4"
    run_r src/generate_suppfig_s3_heatmap.R      "generate_suppfig_s3_heatmap"
    run_r src/generate_suppfig_s4_parainflammation.R "generate_suppfig_s4_parainflammation"

    echo "[6/7] Master heatmap (all compartments × all gene sets)..."
    run_r src/generate_master_heatmap.R "generate_master_heatmap"

    echo "[7/7] Manuscript supplementary tables..."
    run_r src/generate_publication_tables.R "generate_publication_tables"

    echo ""
    echo "✓ Phase 6 complete."
    echo "  All figures saved to: results/figures/manuscript/"
    echo "  All tables saved to:  results/tables/"
}


# ==============================================================================
# Entry point
# ==============================================================================
case "$MODE" in
    sc)
        run_sc ;;
    bulk)
        run_bulk ;;
    cibersortx)
        check_cibersortx ;;
    deconv)
        run_deconv ;;
    stats)
        run_stats ;;
    figures)
        run_figures ;;
    all)
        run_sc
        run_bulk
        check_cibersortx     # will pause here if results not present
        run_deconv
        run_stats
        run_figures
        log_phase "Pipeline complete — all phases finished."
        echo "  Figures:  results/figures/manuscript/"
        echo "  Tables:   results/tables/"
        echo "  Logs:     logs/"
        ;;
    *)
        echo "Usage: bash run_pipeline.sh [all|sc|bulk|cibersortx|deconv|stats|figures]"
        exit 1 ;;
esac
