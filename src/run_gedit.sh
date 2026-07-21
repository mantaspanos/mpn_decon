#!/usr/bin/env bash
# run_gedit.sh
# Runs GEDIT v3.0 (Python3) for cell-type proportion estimation on MPN bulk microarray data.
#
# Strategy:
#   - GEDIT uses a reference matrix to deconvolve bulk expression into cell type proportions.
#   - We use our custom CIBERSORTx scRNA reference (MPN_neutrophil_reference) so the
#     cell types in the proportions matrix will match our single-cell annotations exactly.
#   - For comparison purposes, a run with the built-in LM22-style reference is also available
#     (see the commented block below).
#
# Inputs:
#   src/tools/GEDIT/GEDITv3.0/GEDIT.py                     - GEDIT executable
#   results/tables/MPN_bulk_linear_CIBERSORTx_input.txt    - Linear-scale bulk (genes x samples)
#   results/tables/CIBERSORTx_scRNA_reference.txt          - Custom scRNA reference matrix
#
# Outputs:
#   results/tables/GEDIT_results/                           - Proportion estimates
#
# Prerequisites:
#   1. Clone GEDIT repo:
#      git clone https://github.com/BNadel/GEDIT.git src/tools/GEDIT
#   2. Python packages (in mpn_decon conda env):
#      pip install numpy pandas scipy scikit-learn
#
# Run from project root:
#   bash src/run_gedit.sh

set -euo pipefail

# ── Config ──────────────────────────────────────────────────────────────────
CONDA_ENV="mpn_decon"
PYTHON="${HOME}/miniforge3/envs/${CONDA_ENV}/bin/python3"
GEDIT_SCRIPT="src/tools/GEDIT/GEDITv3.0/GEDIT3.py"

ROOT_DIR="$(pwd)"
BULK_FILE="${ROOT_DIR}/results/tables/MPN_bulk_linear_CIBERSORTx_input.txt"
REF_FILE="${ROOT_DIR}/results/tables/CIBERSORTx_scRNA_reference.txt"
OUT_DIR="${ROOT_DIR}/results/tables/GEDIT_results"

# ── Sanity Checks ────────────────────────────────────────────────────────────
echo ""
echo "=== Checking Prerequisites ==="
if [[ ! -f "${PYTHON}" ]]; then
  echo "[ERROR] Python not found at: ${PYTHON}"
  echo "  Activate the correct conda environment and re-run."
  exit 1
fi

if [[ ! -f "${GEDIT_SCRIPT}" ]]; then
  echo "[ERROR] GEDIT script not found at: ${GEDIT_SCRIPT}"
  echo "  Clone it first:"
  echo "    git clone https://github.com/BNadel/GEDIT.git src/tools/GEDIT"
  exit 1
fi

if [[ ! -f "${BULK_FILE}" ]]; then
  echo "[ERROR] Bulk expression file not found: ${BULK_FILE}"
  echo "  Run: Rscript src/prepare_bulk_for_cibersort.R"
  exit 1
fi

if [[ ! -f "${REF_FILE}" ]]; then
  echo "[ERROR] Reference matrix not found: ${REF_FILE}"
  echo "  Run: Rscript src/build_signature_matrix.R"
  exit 1
fi

echo "  Python:   ${PYTHON}"
echo "  GEDIT:    ${GEDIT_SCRIPT}"
echo "  Bulk:     ${BULK_FILE}"
echo "  Ref:      ${REF_FILE}"

# ── Check Python deps ────────────────────────────────────────────────────────
echo ""
echo "=== Checking Python Dependencies ==="
${PYTHON} -c "import numpy, pandas, scipy, sklearn; print('  All required packages found.')" || {
  echo "[ERROR] Missing Python packages. Install with:"
  echo "  ${HOME}/miniforge3/envs/${CONDA_ENV}/bin/pip install numpy pandas scipy scikit-learn"
  exit 1
}

# ── Inspect GEDIT arguments ──────────────────────────────────────────────────
echo ""
echo "=== GEDIT Help / Argument Check ==="
${PYTHON} "${GEDIT_SCRIPT}" --help 2>&1 | head -40 || {
  echo "[WARN] --help flag not supported; proceeding with positional args."
}

# ── Create Output Directory ──────────────────────────────────────────────────
mkdir -p "${OUT_DIR}"
echo ""
echo "Output directory: ${OUT_DIR}"

# ── Run GEDIT ───────────────────────────────────────────────────────────────
echo ""
echo "=== Step 1: Running GEDIT with Custom scRNA Reference ==="
echo "  (This may take a few minutes...)"
echo ""

# GEDIT v3.0 CLI: python GEDIT.py <mixture_file> <reference_file> <output_file>
# The mixture file: tab-separated, genes as rows, samples as columns (with header)
# The reference file: tab-separated, genes as rows, cell types as columns (with header)
# Note: GEDIT automatically appends "_CTPredictions.tsv" to the output prefix
OUTPUT_PREFIX="${OUT_DIR}/GEDIT_MPN_scRNA_proportions"
EXPECTED_OUTPUT="${OUTPUT_PREFIX}_CTPredictions.tsv"

cd "src/tools/GEDIT/GEDITv3.0"

${PYTHON} "GEDIT3.py" \
    -mix "${BULK_FILE}" \
    -ref "${REF_FILE}"  \
    -outFile "${OUTPUT_PREFIX}"

cd "${ROOT_DIR}"

# ── Inspect Output ───────────────────────────────────────────────────────────
echo ""
echo "=== Step 2: Inspecting GEDIT Output ==="
if [[ -f "${EXPECTED_OUTPUT}" ]]; then
  echo "Output file: ${EXPECTED_OUTPUT}"
  echo "Lines: $(wc -l < "${EXPECTED_OUTPUT}")"
  echo "First 5 lines:"
  head -5 "${EXPECTED_OUTPUT}"
  
  echo ""
  echo "=== Step 3: Summary ==="
  echo "GEDIT proportions are ready."
  echo "You can now use ${EXPECTED_OUTPUT} as input fractions for TCA or bMIND"
  echo "in place of the CIBERSORTx LM22 fractions."
  echo ""
  echo "To switch TCA/bMIND to use GEDIT fractions instead of LM22:"
  echo "  Edit FRAC_FILE in src/run_tca.R or src/run_bmind.R to:"
  echo "  FRAC_FILE <- \"results/tables/GEDIT_results/GEDIT_MPN_scRNA_proportions_CTPredictions.tsv\""
else
  echo "[ERROR] Output file not created: ${EXPECTED_OUTPUT}"
  echo "  Check GEDIT error messages above."
  exit 1
fi
