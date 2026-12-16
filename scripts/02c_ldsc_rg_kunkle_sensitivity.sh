#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 02 (Genome-wide genetic correlation): rg with an AD GWAS without by-proxy cases (Kunkle 2019)
# Manuscript: Sec 2.13; Table S4
# Run on: Local (Windows; Git Bash)
# Main outputs: results/ldsc/AD_kunkle2019_SCZ_rg*.log
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 02c_ldsc_rg_kunkle_sensitivity.sh
# Sensitivity analysis for the headline AD-SCZ LDSC rg (Step 02), addressing
# the by-proxy concern: Bellenguez 2022's AD GWAS includes ~half its cases as
# UK Biobank "by-proxy" (informant-reported parental history) cases, which a
# 2024 Nature Genetics paper (Pedersen et al., "A cautionary tale for
# Alzheimer's disease GWAS by proxy") shows can introduce survival/
# participation/measurement-error biases not present in clinically-diagnosed
# case-control GWAS. Bellenguez 2022 itself never released a proxy-excluded
# sensitivity sumstats (confirmed 2026-06-22 -- the cautionary-tale paper
# states this explicitly). This script instead reruns the headline AD-SCZ rg
# using Kunkle et al. 2019 (Nat Genet) -- the standard purely
# clinically/autopsy-diagnosed AD GWAS (IGAP, no UK Biobank, no proxy cases
# at all), publicly downloadable with no application (EBI GWAS Catalog FTP,
# GCST007511) -- as an independent check on whether rg=0.131 depends on
# proxy-case inclusion.
#
# Tradeoff to disclose: Kunkle 2019 (21,982 cases / 41,944 controls) has far
# less power than Bellenguez 2022 Stage I (85,934 cases / 401,577 controls), so a
# smaller/non-significant rg here would be ambiguous between "proxy bias"
# and "underpowered" -- only a similar-magnitude, still-significant rg would
# cleanly support "not a proxy-case artifact."
set -euo pipefail

source /c/AD_Schizo/config.sh
export PYTHONIOENCODING=utf-8

LOG="${LOGS_DIR}/02c_ldsc_rg_kunkle_sensitivity.log"
mkdir -p "${LOGS_DIR}" "${DATA_PROCESSED}" "${RESULTS_DIR}/ldsc"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [02c] Kunkle 2019 AD GWAS sensitivity rg start: $(date) ==="

KUNKLE_RAW="${DATA_RAW}/kunkle2019_AD_stage1.txt.gz"
KUNKLE_PREP="${DATA_PROCESSED}/AD_kunkle2019_prep.tsv.gz"
KUNKLE_MUNGED="${DATA_PROCESSED}/AD_kunkle2019_munged"

# Stage 1 fixed N (no per-SNP N column in the source file -- this is a
# meta-analysis of genotyped+imputed data with a fixed nominal case/control
# count; see Kunkle_etal_2019_IGAP_summary_statistics_README, confirmed
# 2026-06-22 against the actual downloaded file).
KUNKLE_NCASE=21982
KUNKLE_NCON=41944

check_output() {
    local f="$1"
    if [[ ! -f "${f}" ]] || [[ ! -s "${f}" ]]; then
        echo "ERROR: output file missing or empty: ${f}" >&2; exit 1
    fi
    echo "  -> output OK: ${f}"
}

# ── 1. Preprocess to standard SNP/A1/A2/BETA/SE/P/N format ──────────────────
echo "[1/3] Preprocessing Kunkle 2019..."
if [[ -f "${KUNKLE_PREP}" ]]; then
    echo "  -> already exists, skipping"
else
    if [[ ! -f "${KUNKLE_RAW}" ]]; then
        echo "ERROR: ${KUNKLE_RAW} not found -- download it from the EBI GWAS Catalog FTP first" >&2
        echo "  http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST007001-GCST008000/GCST007511/Kunkle_etal_Stage1_results.txt" >&2
        exit 1
    fi
    "${LDSC_PYTHON}" - \
        "$(win "${KUNKLE_RAW}")" \
        "$(win "${KUNKLE_PREP}")" \
        "${KUNKLE_NCASE}" "${KUNKLE_NCON}" \
        "${MIN_N_FILTER}" \
        <<'PYEOF'
import gzip, sys

in_file, out_file = sys.argv[1], sys.argv[2]
n_case, n_con = int(sys.argv[3]), int(sys.argv[4])
min_n = int(sys.argv[5])
n_total = n_case + n_con

kept = skipped = 0
with gzip.open(in_file, 'rt', encoding='utf-8') as fin, gzip.open(out_file, 'wt', encoding='utf-8') as fout:
    header = fin.readline().rstrip('\n').split(' ')
    idx = {col: i for i, col in enumerate(header)}
    for c in ['MarkerName', 'Effect_allele', 'Non_Effect_allele', 'Beta', 'SE', 'Pvalue']:
        if c not in idx:
            sys.exit(f"ERROR: column '{c}' not found. Header: {header}")
    fout.write('SNP\tA1\tA2\tBETA\tSE\tP\tN\n')
    for line in fin:
        row = line.rstrip('\n').split(' ')
        snp = row[idx['MarkerName']]
        if not snp.startswith('rs'):
            skipped += 1; continue
        try:
            beta = float(row[idx['Beta']])
            se = float(row[idx['SE']])
            pval = float(row[idx['Pvalue']])
        except (ValueError, IndexError):
            skipped += 1; continue
        if se <= 0 or n_total < min_n:
            skipped += 1; continue
        fout.write(f"{snp}\t{row[idx['Effect_allele']]}\t{row[idx['Non_Effect_allele']]}\t{beta}\t{se}\t{pval}\t{n_total}\n")
        kept += 1
        if kept % 1_000_000 == 0:
            print(f"  processed {kept:,} rows", flush=True)
print(f"  Kunkle 2019 preprocess done: kept {kept:,}, skipped {skipped:,}")
PYEOF
    check_output "${KUNKLE_PREP}"
fi

# ── 2. munge_sumstats ────────────────────────────────────────────────────────
echo ""; echo "[2/3] LDSC munge_sumstats: Kunkle 2019 AD..."
if [[ -f "${KUNKLE_MUNGED}.sumstats.gz" ]]; then
    echo "  -> already exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/munge_sumstats.py")" \
        --sumstats "$(win "${KUNKLE_PREP}")" \
        --snp SNP --a1 A1 --a2 A2 \
        --signed-sumstats BETA,0 \
        --p P --N-col N \
        --merge-alleles "$(win "${SNPLIST}")" \
        --out "$(win "${KUNKLE_MUNGED}")" \
        --chunksize "${MUNGE_CHUNKSIZE}"
    check_output "${KUNKLE_MUNGED}.sumstats.gz"
fi

# ── 3. rg: Kunkle-2019-AD vs SCZ (same --no-intercept constraint as headline) ─
echo ""; echo "[3/3] LDSC rg: Kunkle-2019-AD vs SCZ..."
OUT_RG="$(win "${RESULTS_DIR}/ldsc/AD_kunkle2019_SCZ_rg")"
if [[ -f "${RESULTS_DIR}/ldsc/AD_kunkle2019_SCZ_rg.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "$(win "${KUNKLE_MUNGED}.sumstats.gz"),$(win "${SCZ_SUMSTATS_MUNGED}.sumstats.gz")" \
        --ref-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --w-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --out "${OUT_RG}" \
        --no-intercept
fi

# ── 4. rg: Kunkle-2019-AD vs SCZ, free intercept (matches the primary estimate's ──
# specification, promoted 2026-08-06 -- see 02b for the same rationale.
echo ""; echo "[4/4] LDSC rg: Kunkle-2019-AD vs SCZ, free intercept..."
OUT_RG_FREE="$(win "${RESULTS_DIR}/ldsc/AD_kunkle2019_SCZ_rg_free_intercept")"
if [[ -f "${RESULTS_DIR}/ldsc/AD_kunkle2019_SCZ_rg_free_intercept.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "$(win "${KUNKLE_MUNGED}.sumstats.gz"),$(win "${SCZ_SUMSTATS_MUNGED}.sumstats.gz")" \
        --ref-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --w-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --samp-prev "$(python3 -c "print(${KUNKLE_NCASE}/(${KUNKLE_NCASE}+${KUNKLE_NCON}))"),${K_S_SCZ}" \
        --pop-prev  "${K_AD},${K_SCZ}" \
        --out "${OUT_RG_FREE}"
fi

echo ""
echo "=== [02c] Kunkle 2019 AD GWAS sensitivity rg done: $(date) ==="
echo "Results: ${RESULTS_DIR}/ldsc/AD_kunkle2019_SCZ_rg.log, AD_kunkle2019_SCZ_rg_free_intercept.log"
echo "Compare against headline rg (Bellenguez 2022 AD): ${RESULTS_DIR}/ldsc/AD_SCZ_rg.log, AD_SCZ_rg_free_intercept.log"
