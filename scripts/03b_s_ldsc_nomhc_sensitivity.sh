#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 03 (Partitioned heritability): S-LDSC with the MHC region excluded
# Manuscript: additional check, not reported in the manuscript
# Run on: Local (Windows; Git Bash)
# Main outputs: results/s_ldsc/*_noMHC.results
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 03b_s_ldsc_nomhc_sensitivity.sh
# Sensitivity check for Step 03's headline S-LDSC functional-annotation
# enrichment claims (AD -> SuperEnhancer/H3K27ac/microglia; SCZ -> FetalDHS/
# H3K4me1/fetal neuron) -- 2026-06-22: the
# existing MHC sensitivity (02b) only showed the bivariate rg is robust to
# MHC exclusion. That does NOT generalize to S-LDSC's functional enrichment
# conclusions, which are a different statistic and specifically target
# immune-related annotations -- exactly the kind of signal the MHC region
# (chr6:25-35Mb) is famous for. AD's MHC association is large and well known,
# so it's plausible the "AD enriched for immune annotations" finding is
# substantially or entirely driven by MHC alone, which would be a materially
# different (more circumscribed) claim than "diffuse genome-wide immune
# enrichment."
#
# Reuses the MHC-excluded sumstats already built by 02b_ldsc_rg_sensitivity.sh
# (AD_munged_noMHC.sumstats.gz / SCZ_munged_noMHC.sumstats.gz) for methodological
# consistency -- same MHC boundary (chr6:25-35Mb, GRCh37/hg19), same exclusion
# method. Everything else (baseline annotations, regression weights, frq files)
# is identical to 03_s_ldsc.sh -- only the GWAS sumstats fed via --h2 changes.
# Note: SLDSC_WEIGHTS_PREFIX already points at the standard "weights_hm3_no_MHC"
# distribution (MHC excluded from regression weights by default, per LDSC's own
# recommended usage) -- that alone is NOT the same check as this script, since
# the GWAS sumstats themselves (and thus MHC's actual per-SNP effect sizes)
# still flow into baseline.results without this script's sumstats swap.
set -euo pipefail

source /c/AD_Schizo/config.sh
export PYTHONIOENCODING=utf-8

LOG="${LOGS_DIR}/03b_s_ldsc_nomhc_sensitivity.log"
mkdir -p "${LOGS_DIR}" "${RESULTS_DIR}/s_ldsc"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [03b] S-LDSC MHC-exclusion sensitivity start: $(date) ==="

AD_NOMHC="${DATA_PROCESSED}/AD_munged_noMHC.sumstats.gz"
SCZ_NOMHC="${DATA_PROCESSED}/SCZ_munged_noMHC.sumstats.gz"

if [[ ! -f "${AD_NOMHC}" || ! -f "${SCZ_NOMHC}" ]]; then
    echo "ERROR: ${AD_NOMHC} / ${SCZ_NOMHC} not found."
    echo "  Run scripts/02b_ldsc_rg_sensitivity.sh first (Step 1 builds these)."
    exit 1
fi

AD_NOMHC_W="$(win "${AD_NOMHC}")"
SCZ_NOMHC_W="$(win "${SCZ_NOMHC}")"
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

echo "[1/2] S-LDSC partitioned h2: AD (MHC excluded)..."
if [[ -f "${RESULTS_DIR}/s_ldsc/AD_baseline_noMHC.results" ]]; then
    echo "  already exists, skipping (delete to rerun)"
else
    run_sldsc "${AD_NOMHC_W}" "$(win "${RESULTS_DIR}/s_ldsc/AD_baseline_noMHC")" "${K_S_AD}" "${K_AD}"
fi

echo "[2/2] S-LDSC partitioned h2: SCZ (MHC excluded)..."
if [[ -f "${RESULTS_DIR}/s_ldsc/SCZ_baseline_noMHC.results" ]]; then
    echo "  already exists, skipping (delete to rerun)"
else
    run_sldsc "${SCZ_NOMHC_W}" "$(win "${RESULTS_DIR}/s_ldsc/SCZ_baseline_noMHC")" "${K_S_SCZ}" "${K_SCZ}"
fi

echo ""
echo "=== [03b] Comparison: headline (MHC included) vs MHC-excluded ==="
for cat in SuperEnhancer_HniszL2_0 H3K27ac_HniszL2_0 FetalDHS_TrynkaL2_0 H3K4me1_TrynkaL2_0; do
    for trait in AD SCZ; do
        full="${RESULTS_DIR}/s_ldsc/${trait}_baseline.results"
        nomhc="${RESULTS_DIR}/s_ldsc/${trait}_baseline_noMHC.results"
        e_full=$(awk -F'\t' -v c="${cat}" '$1==c {print $5, $7}' "${full}")
        e_nomhc=$(awk -F'\t' -v c="${cat}" '$1==c {print $5, $7}' "${nomhc}")
        echo "  ${trait} ${cat}: full (Enrichment, p)=[${e_full}]  MHC-excluded=[${e_nomhc}]"
    done
done

echo ""
echo "=== [03b] done: $(date) ==="
echo "Results: ${RESULTS_DIR}/s_ldsc/{AD,SCZ}_baseline_noMHC.results"
