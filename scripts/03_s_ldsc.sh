#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 03 (Partitioned heritability): Stratified LDSC with the 97 BaselineLD v2.2 annotations
# Manuscript: Sec 2.2, 3.2; Table S5
# Run on: Local (Windows; Git Bash)
# Main outputs: results/s_ldsc/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 03_s_ldsc.sh
# Stratified LDSC: annotation-partitioned heritability for AD and SCZ
set -euo pipefail

source /c/AD_Schizo/config.sh
export PYTHONIOENCODING=utf-8

LOG="${LOGS_DIR}/03_s_ldsc.log"
mkdir -p "${LOGS_DIR}" "${RESULTS_DIR}/s_ldsc"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [03] S-LDSC start: $(date) ==="

AD_M="$(win "${AD_SUMSTATS_MUNGED}.sumstats.gz")"
SCZ_M="$(win "${SCZ_SUMSTATS_MUNGED}.sumstats.gz")"
BASELINE="$(win "${BASELINE_ANNOT_PREFIX}")"
WEIGHTS="$(win "${SLDSC_WEIGHTS_PREFIX}")"
FRQ="$(win "${SLDSC_FRQ_PREFIX}")"
LDSC_PY="$(win "${LDSC_DIR}/ldsc.py")"

run_sldsc() {
    local sumstats="$1"
    local out="$2"
    local samp_prev="$3"
    local pop_prev="$4"
    "${LDSC_PYTHON}" "${LDSC_PY}" \
        --h2 "${sumstats}" \
        --ref-ld-chr "${BASELINE}" \
        --w-ld-chr "${WEIGHTS}" \
        --frqfile-chr "${FRQ}" \
        --overlap-annot \
        --print-coefficients \
        --samp-prev "${samp_prev}" \
        --pop-prev  "${pop_prev}" \
        --out "${out}"
}

# ── 1. AD ─────────────────────────────────────────────────────────────────────
echo "[1/2] S-LDSC partitioned h2: AD..."
if [[ -f "${RESULTS_DIR}/s_ldsc/AD_baseline.results" ]]; then
    echo "  already exists, skipping (delete to rerun with liability-scale flags)"
else
    run_sldsc "${AD_M}" "$(win "${RESULTS_DIR}/s_ldsc/AD_baseline")" "${K_S_AD}" "${K_AD}"
fi

# ── 2. SCZ ────────────────────────────────────────────────────────────────────
echo "[2/2] S-LDSC partitioned h2: SCZ..."
if [[ -f "${RESULTS_DIR}/s_ldsc/SCZ_baseline.results" ]]; then
    echo "  already exists, skipping (delete to rerun with liability-scale flags)"
else
    run_sldsc "${SCZ_M}" "$(win "${RESULTS_DIR}/s_ldsc/SCZ_baseline")" "${K_S_SCZ}" "${K_SCZ}"
fi

echo "=== [03] S-LDSC done: $(date) ==="
