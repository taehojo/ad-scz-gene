#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 02 (Genome-wide genetic correlation): rg with an AD GWAS excluding UK Biobank and 23andMe (Wightman 2021); builds the 1000G rsID map used by 09j/13h
# Manuscript: Sec 2.13; Table S4
# Run on: Local (Windows; Git Bash)
# Main outputs: results/ldsc/AD_wightman2021_SCZ_rg*.log, data/processed/AD_wightman2021_prep.tsv.gz
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 02d_ldsc_rg_wightman_sensitivity.sh
#
# Internal pre-submission review: an independent AD GWAS
# re-analysis (rg / MAGMA-29 overlap / 17q21 coloc) to address the concern that
# this study's headline chr17q21.31/MAPT-KANSL1 finding was already reported by
# Kumar et al. 2026 using the *same* underlying Bellenguez 2022 AD + Trubetskoy
# 2022 SCZ GWAS pair -- so this study adds methods, not new data.
#
# This script reruns the headline AD-SCZ rg using Wightman et al. 2021 (Nat
# Genet) AD GWAS, specifically the public release EXCLUDING BOTH UK Biobank
# by-proxy cases AND 23andMe (downloaded via the CNCR/VU SURF share,
# PGCALZ2ExcludingUKBand23andME_METALInverseVariance_MetaAnalysis.txt.gz) --
# a genuinely more independent comparison than Kunkle 2019 (02c) on the UKB-
# overlap axis specifically, since Bellenguez 2022 itself draws ~46,828 of its
# 85,934 AD cases from UK Biobank by-proxy ascertainment (Methods S2.2).
#
# Tradeoff to disclose: this exclusion also removes most of Wightman's power
# (case/control N=74,004 total here vs Bellenguez's 487,511), so a null/
# attenuated result here is expected on power grounds alone and should not be
# over-interpreted as evidence against the rg.
#
# Wightman's release has NO rsID column (only chr:pos:A1_A2 SNPID) -- this
# script builds a chr:pos -> rsID lookup from the project's existing 1000G EUR
# Phase3 GRCh37 .bim files (same build, already used for MAGMA/LD-score
# reference) to recover rsIDs for munge_sumstats' --merge-alleles step.
set -euo pipefail

source /c/AD_Schizo/config.sh
export PYTHONIOENCODING=utf-8

LOG="${LOGS_DIR}/02d_ldsc_rg_wightman_sensitivity.log"
mkdir -p "${LOGS_DIR}" "${DATA_PROCESSED}" "${RESULTS_DIR}/ldsc"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [02d] Wightman 2021 AD GWAS (excl. UKB+23andMe) sensitivity rg start: $(date) ==="

WIGHTMAN_RAW="${DATA_RAW}/wightman2021/PGCALZ2_ExcludingUKB_23andMe.txt.gz"
CHRPOS_RSID_MAP="${DATA_PROCESSED}/1000G_chrpos_to_rsid.tsv.gz"
WIGHTMAN_PREP="${DATA_PROCESSED}/AD_wightman2021_prep.tsv.gz"
WIGHTMAN_MUNGED="${DATA_PROCESSED}/AD_wightman2021_munged"

check_output() {
    local f="$1"
    if [[ ! -f "${f}" ]] || [[ ! -s "${f}" ]]; then
        echo "ERROR: output file missing or empty: ${f}" >&2; exit 1
    fi
    echo "  -> output OK: ${f}"
}

if [[ ! -f "${WIGHTMAN_RAW}" ]]; then
    echo "ERROR: ${WIGHTMAN_RAW} not found" >&2
    exit 1
fi

# ── 1. Build chr:pos -> rsID lookup from 1000G EUR Phase3 GRCh37 .bim files ──
echo "[1/4] Building the 1000G chr:pos -> rsID lookup table..."
if [[ -f "${CHRPOS_RSID_MAP}" ]]; then
    echo "  -> already exists, skipping"
else
    python3 - "$(win "${REF_DIR}/1000G_EUR_Phase3_plink")" "$(win "${CHRPOS_RSID_MAP}")" <<'PYEOF'
import sys, gzip, glob, os

bim_dir, out_file = sys.argv[1], sys.argv[2]
bim_files = glob.glob(os.path.join(bim_dir, "1000G.EUR.QC.*.bim"))
bim_files = [f for f in bim_files if os.path.basename(f).split(".")[-2].isdigit()]
print(f"  found {len(bim_files)} .bim files")

n = 0
with gzip.open(out_file, "wt", encoding="utf-8") as fout:
    fout.write("chr\tpos\trsid\n")
    for bf in bim_files:
        with open(bf, "r", encoding="utf-8") as fin:
            for line in fin:
                parts = line.rstrip("\n").split()
                if len(parts) < 4:
                    continue
                chrom, rsid, _cm, pos = parts[0], parts[1], parts[2], parts[3]
                if not rsid.startswith("rs"):
                    continue
                fout.write(f"{chrom}\t{pos}\t{rsid}\n")
                n += 1
print(f"  wrote {n:,} chr:pos -> rsID rows")
PYEOF
    check_output "${CHRPOS_RSID_MAP}"
fi

# ── 2. Preprocess Wightman: map chr:pos -> rsID, standard SNP/A1/A2/BETA/SE/P/N ──
echo ""; echo "[2/4] Preprocessing Wightman 2021 (including rsID mapping)..."
if [[ -f "${WIGHTMAN_PREP}" ]]; then
    echo "  -> already exists, skipping"
else
    python3 - \
        "$(win "${WIGHTMAN_RAW}")" \
        "$(win "${CHRPOS_RSID_MAP}")" \
        "$(win "${WIGHTMAN_PREP}")" \
        "${MIN_N_FILTER}" \
        <<'PYEOF'
import gzip, sys

in_file, map_file, out_file = sys.argv[1], sys.argv[2], sys.argv[3]
min_n = int(sys.argv[4])

print("  loading chr:pos -> rsID map...", flush=True)
chrpos_map = {}
with gzip.open(map_file, "rt", encoding="utf-8") as fin:
    next(fin)
    for line in fin:
        chrom, pos, rsid = line.rstrip("\n").split("\t")
        chrpos_map[(chrom, pos)] = rsid
print(f"  loaded {len(chrpos_map):,} chr:pos -> rsID entries", flush=True)

kept = skipped_nomap = skipped_other = 0
with gzip.open(in_file, "rt", encoding="utf-8") as fin, gzip.open(out_file, "wt", encoding="utf-8") as fout:
    header = fin.readline().rstrip("\n").split(" ")
    idx = {col: i for i, col in enumerate(header)}
    for c in ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "N"]:
        if c not in idx:
            sys.exit(f"ERROR: column '{c}' not found. Header: {header}")
    fout.write("SNP\tA1\tA2\tBETA\tSE\tP\tN\n")
    for line in fin:
        row = line.rstrip("\n").split(" ")
        chrom, pos = row[idx["chromosome"]], row[idx["base_pair_location"]]
        rsid = chrpos_map.get((chrom, pos))
        if rsid is None:
            skipped_nomap += 1
            continue
        try:
            beta = float(row[idx["beta"]])
            se = float(row[idx["standard_error"]])
            pval = float(row[idx["p_value"]])
            n = float(row[idx["N"]])
        except (ValueError, IndexError):
            skipped_other += 1
            continue
        if se <= 0 or n < min_n:
            skipped_other += 1
            continue
        fout.write(f"{rsid}\t{row[idx['effect_allele']]}\t{row[idx['other_allele']]}\t{beta}\t{se}\t{pval}\t{n:.0f}\n")
        kept += 1
        if kept % 1_000_000 == 0:
            print(f"  processed {kept:,} rows", flush=True)
print(f"  Wightman 2021 preprocess done: kept {kept:,}, skipped(no rsID map)={skipped_nomap:,}, skipped(other)={skipped_other:,}")
PYEOF
    check_output "${WIGHTMAN_PREP}"
fi

# ── 3. munge_sumstats ────────────────────────────────────────────────────────
echo ""; echo "[3/4] LDSC munge_sumstats: Wightman 2021 AD..."
if [[ -f "${WIGHTMAN_MUNGED}.sumstats.gz" ]]; then
    echo "  -> already exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/munge_sumstats.py")" \
        --sumstats "$(win "${WIGHTMAN_PREP}")" \
        --snp SNP --a1 A1 --a2 A2 \
        --signed-sumstats BETA,0 \
        --p P --N-col N \
        --merge-alleles "$(win "${SNPLIST}")" \
        --out "$(win "${WIGHTMAN_MUNGED}")" \
        --chunksize "${MUNGE_CHUNKSIZE}"
    check_output "${WIGHTMAN_MUNGED}.sumstats.gz"
fi

# ── 4. rg: Wightman-2021-AD vs SCZ (no-intercept, matches original headline spec) ──
echo ""; echo "[4a/4] LDSC rg: Wightman-2021-AD vs SCZ (no-intercept)..."
OUT_RG="$(win "${RESULTS_DIR}/ldsc/AD_wightman2021_SCZ_rg")"
if [[ -f "${RESULTS_DIR}/ldsc/AD_wightman2021_SCZ_rg.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "$(win "${WIGHTMAN_MUNGED}.sumstats.gz"),$(win "${SCZ_SUMSTATS_MUNGED}.sumstats.gz")" \
        --ref-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --w-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --out "${OUT_RG}" \
        --no-intercept
fi

# ── free-intercept (matches this study's actual primary rg specification) ────
echo ""; echo "[4b/4] LDSC rg: Wightman-2021-AD vs SCZ, free intercept..."
OUT_RG_FREE="$(win "${RESULTS_DIR}/ldsc/AD_wightman2021_SCZ_rg_free_intercept")"
if [[ -f "${RESULTS_DIR}/ldsc/AD_wightman2021_SCZ_rg_free_intercept.log" ]]; then
    echo "  → cache exists, skipping"
else
    "${LDSC_PYTHON}" "$(win "${LDSC_DIR}/ldsc.py")" \
        --rg "$(win "${WIGHTMAN_MUNGED}.sumstats.gz"),$(win "${SCZ_SUMSTATS_MUNGED}.sumstats.gz")" \
        --ref-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --w-ld-chr "$(win "${LD_SCORE_DIR}/")" \
        --out "${OUT_RG_FREE}"
fi

echo ""
echo "=== [02d] Wightman 2021 AD GWAS sensitivity rg done: $(date) ==="
echo "Results: ${RESULTS_DIR}/ldsc/AD_wightman2021_SCZ_rg.log, AD_wightman2021_SCZ_rg_free_intercept.log"
echo "Compare against headline rg (Bellenguez 2022 AD): ${RESULTS_DIR}/ldsc/AD_SCZ_rg.log, AD_SCZ_rg_free_intercept.log"
