#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 02 (Genome-wide genetic correlation): LDSC SNP-heritability and AD-SCZ genetic correlation
# Manuscript: Sec 2.2, 3.1; Table S4
# Run on: Local (Windows; Git Bash)
# Main outputs: results/ldsc/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 02_ldsc_rg.sh
# LDSC genetic correlation (rg) + heritability (h2) between AD and SCZ
set -euo pipefail

source /c/AD_Schizo/config.sh
export PYTHONIOENCODING=utf-8

LOG="${LOGS_DIR}/02_ldsc_rg.log"
mkdir -p "${LOGS_DIR}" "${RESULTS_DIR}/ldsc"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [02] LDSC rg start: $(date) ==="

AD_M="$(win "${AD_SUMSTATS_MUNGED}.sumstats.gz")"
SCZ_M="$(win "${SCZ_SUMSTATS_MUNGED}.sumstats.gz")"
LD="$(win "${LD_SCORE_DIR}/")"
OUT_RG="$(win "${RESULTS_DIR}/ldsc/AD_SCZ_rg")"
OUT_H2_AD="$(win "${RESULTS_DIR}/ldsc/AD_h2")"
OUT_H2_SCZ="$(win "${RESULTS_DIR}/ldsc/SCZ_h2")"

OUT_RG_FREE="$(win "${RESULTS_DIR}/ldsc/AD_SCZ_rg_free_intercept")"

# ── 1a. rg with --no-intercept (power-maximizing estimate) ────────────────────
echo "[1/4] LDSC rg: AD vs SCZ (no-intercept)..."
if [[ -f "${RESULTS_DIR}/ldsc/AD_SCZ_rg.log" ]]; then
    echo "  → cache exists, skipping (delete ${RESULTS_DIR}/ldsc/AD_SCZ_rg.log to rerun)"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "${AD_M},${SCZ_M}" \
        --ref-ld-chr "${LD}" \
        --w-ld-chr "${LD}" \
        --out "${OUT_RG}" \
        --no-intercept
fi

# ── 1b. rg without --no-intercept (estimates cross-trait intercept) ───────────
# NOTE: The cross-trait intercept (gcov_int) from this run reflects BOTH sample
# overlap AND residual population stratification between the two studies.
# AD (Bellenguez 2022) and SCZ (PGC3 EUR) are independent cohorts, so any
# non-zero gcov_int is likely driven by shared ancestry structure.
# Downstream: 05_lava_local_rg.R uses gcov_int as a sample-overlap proxy —
# this is an approximation and may slightly over-correct local rg estimates.
echo "[2/4] LDSC rg: AD vs SCZ (free intercept -- cross-trait intercept estimated)..."
if [[ -f "${RESULTS_DIR}/ldsc/AD_SCZ_rg_free_intercept.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "${AD_M},${SCZ_M}" \
        --ref-ld-chr "${LD}" \
        --w-ld-chr "${LD}" \
        --samp-prev "${K_S_AD},${K_S_SCZ}" \
        --pop-prev  "${K_AD},${K_SCZ}" \
        --out "${OUT_RG_FREE}"
fi

# ── 2. h2 AD (log includes the liability-scale estimate) ─────────────────────────
echo "[3/4] LDSC h2: AD..."
if [[ -f "${RESULTS_DIR}/ldsc/AD_h2.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --h2 "${AD_M}" \
        --ref-ld-chr "${LD}" \
        --w-ld-chr "${LD}" \
        --samp-prev "${K_S_AD}" \
        --pop-prev  "${K_AD}" \
        --out "${OUT_H2_AD}"
fi

# ── 3. h2 SCZ (log includes the liability-scale estimate) ────────────────────────
echo "[4/4] LDSC h2: SCZ..."
if [[ -f "${RESULTS_DIR}/ldsc/SCZ_h2.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --h2 "${SCZ_M}" \
        --ref-ld-chr "${LD}" \
        --w-ld-chr "${LD}" \
        --samp-prev "${K_S_SCZ}" \
        --pop-prev  "${K_SCZ}" \
        --out "${OUT_H2_SCZ}"
fi

echo "=== [02] LDSC rg done: $(date) ==="
echo "Results: ${RESULTS_DIR}/ldsc/"
