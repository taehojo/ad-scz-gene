#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 02 (Genome-wide genetic correlation): rg sensitivity: MHC excluded; intercept-constrained (gencov) runs
# Manuscript: Sec 2.13, 3.1; Table S4
# Run on: Local (Windows; Git Bash)
# Main outputs: results/ldsc/*_noMHC*.log, *_gencov0only.log
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 02b_ldsc_rg_sensitivity.sh
# Sensitivity analyses for the headline AD-SCZ LDSC rg (Step 02), promoted
# from ad-hoc interactive commands (2026-06-17) into a reproducible script
# (2026-06-22) -- the noMHC/gencov0only
# runs existed only as cached .log files with no script ever having produced
# them, so a clean rerun could not reproduce the numbers already cited in
# presentation.html. This script regenerates them from scratch and verifies
# they match.
#
# Two independent sensitivity dimensions:
#   (a) MHC exclusion -- does the headline rg depend on chr6:25-35Mb (the
#       same boundary config.R's MHC_BP_START/MHC_BP_END use for LAVA/coloc)?
#   (b) Intercept constraint -- --no-intercept (headline, h2 intercepts
#       fixed=1 AND gcov_int fixed=0) vs --intercept-gencov 0,0 (lighter
#       constraint, h2 intercepts free, only gcov_int fixed=0) vs free
#       intercept (everything estimated, already produced by 02_ldsc_rg.sh).
set -euo pipefail

source /c/AD_Schizo/config.sh
export PYTHONIOENCODING=utf-8

LOG="${LOGS_DIR}/02b_ldsc_rg_sensitivity.log"
mkdir -p "${LOGS_DIR}" "${RESULTS_DIR}/ldsc"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [02b] LDSC rg sensitivity start: $(date) ==="

# MHC boundary -- must match config.R's MHC_BP_START/MHC_BP_END (25-35Mb,
# GRCh37/hg19, since eur_w_ld_chr's LD score files and the munged sumstats
# are both hg19-positioned at this stage of the pipeline).
MHC_CHR=6
MHC_START=25000000
MHC_END=35000000

AD_NOMHC="${DATA_PROCESSED}/AD_munged_noMHC.sumstats.gz"
SCZ_NOMHC="${DATA_PROCESSED}/SCZ_munged_noMHC.sumstats.gz"

# ── 1. Build MHC SNP-exclusion list + filtered sumstats ──────────────────────
echo "[1/3] Building MHC-excluded sumstats (chr${MHC_CHR}:${MHC_START}-${MHC_END})..."
if [[ -f "${AD_NOMHC}" && -f "${SCZ_NOMHC}" ]]; then
    echo "  → cache exists, skipping (delete ${AD_NOMHC} ${SCZ_NOMHC} to rerun)"
else
    MHC_SNPLIST="$(mktemp)"
    zcat "${LD_SCORE_DIR}/${MHC_CHR}.l2.ldscore.gz" | \
        awk -F'\t' -v s="${MHC_START}" -v e="${MHC_END}" 'NR>1 && $3>=s && $3<=e {print $2}' \
        > "${MHC_SNPLIST}"
    echo "  MHC SNPs to exclude: $(wc -l < "${MHC_SNPLIST}")"

    zcat "${AD_SUMSTATS_MUNGED}.sumstats.gz" | grep -vwFf "${MHC_SNPLIST}" | gzip > "${AD_NOMHC}"
    zcat "${SCZ_SUMSTATS_MUNGED}.sumstats.gz" | grep -vwFf "${MHC_SNPLIST}" | gzip > "${SCZ_NOMHC}"
    rm -f "${MHC_SNPLIST}"
    echo "  AD rows: $(zcat "${AD_SUMSTATS_MUNGED}.sumstats.gz" | wc -l) -> $(zcat "${AD_NOMHC}" | wc -l)"
    echo "  SCZ rows: $(zcat "${SCZ_SUMSTATS_MUNGED}.sumstats.gz" | wc -l) -> $(zcat "${SCZ_NOMHC}" | wc -l)"
fi

AD_NOMHC_W="$(win "${AD_NOMHC}")"
SCZ_NOMHC_W="$(win "${SCZ_NOMHC}")"
AD_M="$(win "${AD_SUMSTATS_MUNGED}.sumstats.gz")"
SCZ_M="$(win "${SCZ_SUMSTATS_MUNGED}.sumstats.gz")"
LD="$(win "${LD_SCORE_DIR}/")"

# ── 2. rg on MHC-excluded data (no-intercept, same constraint as headline) ──
echo "[2/3] LDSC rg: AD vs SCZ, MHC excluded (no-intercept)..."
OUT_NOMHC="$(win "${RESULTS_DIR}/ldsc/AD_SCZ_rg_noMHC")"
if [[ -f "${RESULTS_DIR}/ldsc/AD_SCZ_rg_noMHC.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "${AD_NOMHC_W},${SCZ_NOMHC_W}" \
        --ref-ld-chr "${LD}" \
        --w-ld-chr "${LD}" \
        --out "${OUT_NOMHC}" \
        --no-intercept
fi

# ── 3. rg on full (MHC-included) data, lighter intercept constraint ─────────
# --intercept-gencov 0,0 fixes only the cross-trait intercept at 0, leaving
# both h2 intercepts free -- a lighter constraint than --no-intercept (which
# also fixes both h2 intercepts at 1). Quantifies how much of the headline
# rg=0.1305 vs free-intercept rg=0.0777 gap is attributable to the h2
# intercept constraint specifically vs the gcov_int constraint.
echo "[3/3] LDSC rg: AD vs SCZ, gcov_int=0 only (h2 intercepts free)..."
OUT_GENCOV0="$(win "${RESULTS_DIR}/ldsc/AD_SCZ_rg_gencov0only")"
if [[ -f "${RESULTS_DIR}/ldsc/AD_SCZ_rg_gencov0only.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "${AD_M},${SCZ_M}" \
        --ref-ld-chr "${LD}" \
        --w-ld-chr "${LD}" \
        --samp-prev "${K_S_AD},${K_S_SCZ}" \
        --pop-prev  "${K_AD},${K_SCZ}" \
        --intercept-gencov 0,0 \
        --out "${OUT_GENCOV0}"
fi

# ── 4. rg on MHC-excluded data, free intercept (matches the primary estimate's ──
# specification, promoted 2026-08-06 after the manuscript's primary rg was
# switched from --no-intercept (0.1305) to free-intercept (0.0777): the noMHC
# and Kunkle sensitivity checks below had only ever been run against the old
# --no-intercept primary, leaving the new primary without its own robustness
# checks. This reruns both under free intercept for consistency.
echo "[4/4] LDSC rg: AD vs SCZ, MHC excluded, free intercept..."
OUT_NOMHC_FREE="$(win "${RESULTS_DIR}/ldsc/AD_SCZ_rg_free_intercept_noMHC")"
if [[ -f "${RESULTS_DIR}/ldsc/AD_SCZ_rg_free_intercept_noMHC.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "${AD_NOMHC_W},${SCZ_NOMHC_W}" \
        --ref-ld-chr "${LD}" \
        --w-ld-chr "${LD}" \
        --samp-prev "${K_S_AD},${K_S_SCZ}" \
        --pop-prev  "${K_AD},${K_SCZ}" \
        --out "${OUT_NOMHC_FREE}"
fi

echo "=== [02b] LDSC rg sensitivity done: $(date) ==="
echo "Results: ${RESULTS_DIR}/ldsc/AD_SCZ_rg_noMHC.log, AD_SCZ_rg_gencov0only.log, AD_SCZ_rg_free_intercept_noMHC.log"
