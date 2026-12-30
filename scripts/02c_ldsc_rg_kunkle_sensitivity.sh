#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 02 (Genome-wide genetic correlation): rg with an AD GWAS without by-proxy cases (Kunkle 2019)
# Manuscript: Sec 2.12; Table S4
# Run on: Local (Windows; Git Bash)
# Main outputs: results/ldsc/AD_kunkle2019_SCZ_rg*.log
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 02c_ldsc_rg_kunkle_sensitivity.sh
# Sensitivity of the AD-SCZ rg to by-proxy AD cases. About half of the AD cases of Bellenguez
# et al. 2022 are UK Biobank by-proxy cases (informant-reported parental history). Proxy cases
# introduce survival and participation biases that clinically ascertained case-control GWAS do
# not have (Wu et al. 2024, Nat Genet). The public summary statistics of Bellenguez et al.
# include them. This script repeats the analysis with the AD GWAS of Kunkle et al. 2019
# (Nat Genet; IGAP Stage 1; clinically or autopsy-diagnosed cases, no UK Biobank; EBI GWAS
# Catalog GCST007511).
#
# Kunkle et al. (21,982 cases / 41,944 controls) is much smaller than Bellenguez et al. Stage I
# (85,934 cases / 401,577 controls), so a nonsignificant rg can also come from low power.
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

# Stage 1 case and control numbers, used for every variant because the source file has no
# per-SNP N (see Kunkle_etal_2019_IGAP_summary_statistics_README).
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

# ── 3. rg: Kunkle-2019-AD vs SCZ, constrained intercepts (--no-intercept) ─────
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

# ── 4. rg: Kunkle-2019-AD vs SCZ, free intercepts (as in the primary estimate) ──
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
