#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 01 (GWAS preprocessing): Harmonizes the AD (Bellenguez 2022) and SCZ (PGC3, Trubetskoy 2022) summary statistics and runs LDSC munge_sumstats
# Manuscript: Sec 2.1; Table S1
# Run on: Local (Windows; Git Bash)
# Main outputs: data/processed/{AD,SCZ}_prep.tsv.gz, {AD,SCZ}_munged.sumstats.gz
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 01_munge_sumstats.sh
# Converts the GWAS summary statistics to the standard format expected by LDSC munge_sumstats.py
set -euo pipefail

source /c/AD_Schizo/config.sh

LOG="${LOGS_DIR}/01_munge_sumstats.log"
mkdir -p "${LOGS_DIR}" "${DATA_PROCESSED}"
export PYTHONIOENCODING=utf-8
exec > >(tee -a "${LOG}") 2>&1
echo "=== [01] munge_sumstats start: $(date) ==="

# Helper: check that an output file exists
check_output() {
    local f="$1"
    if [[ ! -f "${f}" ]] || [[ ! -s "${f}" ]]; then
        echo "ERROR: output file missing or empty: ${f}" >&2; exit 1
    fi
    echo "  -> output OK: ${f}"
}

# ════════════════════════════════════════════════════════════════════════════════
# Step 1: preprocess the AD file
# ════════════════════════════════════════════════════════════════════════════════
echo ""; echo "[1/4] Preprocessing the AD file..."
AD_PREP="${DATA_PROCESSED}/AD_prep.tsv.gz"

if [[ -f "${AD_PREP}" ]]; then
    echo "  -> already exists, skipping"
else
    "${LDSC_PYTHON}" - \
        "$(win "${AD_SUMSTATS_RAW}")" \
        "$(win "${AD_PREP}")" \
        "${AD_SNP_COL}" "${AD_A1_COL}" "${AD_A2_COL}" \
        "${AD_BETA_COL}" "${AD_SE_COL}" "${AD_P_COL}" \
        "${AD_NCASE_COL}" "${AD_NCON_COL}" \
        "${MIN_N_FILTER}" \
        <<'PYEOF'
import gzip, sys

in_file, out_file = sys.argv[1], sys.argv[2]
snp_col, a1_col, a2_col = sys.argv[3], sys.argv[4], sys.argv[5]
beta_col, se_col, p_col = sys.argv[6], sys.argv[7], sys.argv[8]
nc_col, no_col = sys.argv[9], sys.argv[10]
min_n = int(sys.argv[11])  # from config.sh MIN_N_FILTER

kept = skipped = 0
with gzip.open(in_file, 'rt', encoding='utf-8') as fin, gzip.open(out_file, 'wt', encoding='utf-8') as fout:
    header = fin.readline().rstrip('\n').split('\t')
    idx = {col: i for i, col in enumerate(header)}
    for c in [snp_col, a1_col, a2_col, beta_col, se_col, p_col, nc_col, no_col]:
        if c not in idx:
            sys.exit(f"ERROR: column '{c}' not found. Header: {header}")
    fout.write('SNP\tA1\tA2\tBETA\tSE\tP\tN\n')
    for line in fin:
        row = line.rstrip('\n').split('\t')
        snp = row[idx[snp_col]]
        if not snp.startswith('rs'):
            skipped += 1; continue
        try:
            n = int(float(row[idx[nc_col]]) + float(row[idx[no_col]]))
            beta, se, pval = float(row[idx[beta_col]]), float(row[idx[se_col]]), float(row[idx[p_col]])
        except (ValueError, IndexError):
            skipped += 1; continue
        if se <= 0 or n < min_n:
            skipped += 1; continue
        fout.write(f"{snp}\t{row[idx[a1_col]]}\t{row[idx[a2_col]]}\t{beta}\t{se}\t{pval}\t{n}\n")
        kept += 1
        if kept % 1_000_000 == 0:
            print(f"  processed {kept:,} rows", flush=True)
print(f"  AD preprocess done: kept {kept:,}, skipped {skipped:,}")
PYEOF
    check_output "${AD_PREP}"
fi

# ════════════════════════════════════════════════════════════════════════════════
# Step 2: preprocess the SCZ file
# ════════════════════════════════════════════════════════════════════════════════
echo ""; echo "[2/4] Preprocessing the SCZ file..."
SCZ_PREP="${DATA_PROCESSED}/SCZ_prep.tsv.gz"

if [[ -f "${SCZ_PREP}" ]]; then
    echo "  -> already exists, skipping"
else
    "${LDSC_PYTHON}" - \
        "$(win "${SCZ_SUMSTATS_RAW}")" \
        "$(win "${SCZ_PREP}")" \
        "${SCZ_SNP_COL}" "${SCZ_A1_COL}" "${SCZ_A2_COL}" \
        "${SCZ_BETA_COL}" "${SCZ_SE_COL}" "${SCZ_P_COL}" \
        "${SCZ_NCASE_COL}" "${SCZ_NCON_COL}" \
        "${SCZ_IMPINFO_COL}" \
        "${SCZ_IMPINFO_THRESH}" \
        "${MIN_N_FILTER}" \
        <<'PYEOF'
import gzip, sys

in_file, out_file = sys.argv[1], sys.argv[2]
snp_col, a1_col, a2_col = sys.argv[3], sys.argv[4], sys.argv[5]
beta_col, se_col, p_col = sys.argv[6], sys.argv[7], sys.argv[8]
nc_col, no_col = sys.argv[9], sys.argv[10]
# IMPINFO_COL, IMPINFO_THRESH, MIN_N_FILTER passed from config.sh
IMPINFO_COL    = sys.argv[11]
IMPINFO_THRESH = float(sys.argv[12])
min_n          = int(sys.argv[13])

kept = skipped = impinfo_filtered = 0
with gzip.open(in_file, 'rt', encoding='utf-8') as fin, gzip.open(out_file, 'wt', encoding='utf-8') as fout:
    # skip the ## VCF comment header
    header_line = ''
    for line in fin:
        if not line.startswith('#'):
            header_line = line; break
    header = header_line.rstrip('\n').split('\t')
    idx = {col: i for i, col in enumerate(header)}
    for c in [snp_col, a1_col, a2_col, beta_col, se_col, p_col, nc_col, no_col]:
        if c not in idx:
            sys.exit(f"ERROR: column '{c}' not found. Header: {header}")
    impinfo_idx = idx.get(IMPINFO_COL)
    if impinfo_idx is None:
        print(f"  WARNING: column {IMPINFO_COL} not found -- skipping the imputation-quality filter")
    else:
        print(f"  Applying {IMPINFO_COL} filter: >= {IMPINFO_THRESH}")
    fout.write('SNP\tA1\tA2\tBETA\tSE\tP\tN\n')
    for line in fin:
        row = line.rstrip('\n').split('\t')
        snp = row[idx[snp_col]]
        if not snp.startswith('rs'):
            skipped += 1; continue
        try:
            n = int(float(row[idx[nc_col]]) + float(row[idx[no_col]]))
            beta, se, pval = float(row[idx[beta_col]]), float(row[idx[se_col]]), float(row[idx[p_col]])
        except (ValueError, IndexError):
            skipped += 1; continue
        if se <= 0 or n < min_n:
            skipped += 1; continue
        if impinfo_idx is not None:
            try:
                if float(row[impinfo_idx]) < IMPINFO_THRESH:
                    impinfo_filtered += 1; continue
            except (ValueError, IndexError):
                pass
        fout.write(f"{snp}\t{row[idx[a1_col]]}\t{row[idx[a2_col]]}\t{beta}\t{se}\t{pval}\t{n}\n")
        kept += 1
        if kept % 1_000_000 == 0:
            print(f"  processed {kept:,} rows", flush=True)
print(f"  SCZ preprocess done: kept {kept:,}, impinfo_filtered {impinfo_filtered:,}, skipped {skipped:,}")
PYEOF
    check_output "${SCZ_PREP}"
fi

# ════════════════════════════════════════════════════════════════════════════════
# Step 3: munge_sumstats — AD
# ════════════════════════════════════════════════════════════════════════════════
echo ""; echo "[3/4] LDSC munge_sumstats: AD..."

if [[ -f "${AD_SUMSTATS_MUNGED}.sumstats.gz" ]]; then
    echo "  -> already exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/munge_sumstats.py")" \
        --sumstats "$(win "${AD_PREP}")" \
        --snp SNP --a1 A1 --a2 A2 \
        --signed-sumstats BETA,0 \
        --p P --N-col N \
        --merge-alleles "$(win "${SNPLIST}")" \
        --out "$(win "${AD_SUMSTATS_MUNGED}")" \
        --chunksize "${MUNGE_CHUNKSIZE}"
    check_output "${AD_SUMSTATS_MUNGED}.sumstats.gz"
fi

# ════════════════════════════════════════════════════════════════════════════════
# Step 4: munge_sumstats — SCZ
# ════════════════════════════════════════════════════════════════════════════════
echo ""; echo "[4/4] LDSC munge_sumstats: SCZ..."

if [[ -f "${SCZ_SUMSTATS_MUNGED}.sumstats.gz" ]]; then
    echo "  -> already exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/munge_sumstats.py")" \
        --sumstats "$(win "${SCZ_PREP}")" \
        --snp SNP --a1 A1 --a2 A2 \
        --signed-sumstats BETA,0 \
        --p P --N-col N \
        --merge-alleles "$(win "${SNPLIST}")" \
        --out "$(win "${SCZ_SUMSTATS_MUNGED}")" \
        --chunksize "${MUNGE_CHUNKSIZE}"
    check_output "${SCZ_SUMSTATS_MUNGED}.sumstats.gz"
fi

echo ""
echo "=== [01] munge_sumstats done: $(date) ==="
echo "  AD : ${AD_SUMSTATS_MUNGED}.sumstats.gz"
echo "  SCZ: ${SCZ_SUMSTATS_MUNGED}.sumstats.gz"
echo "Next step: bash ${SCRIPTS_DIR}/02_ldsc_rg.sh"
