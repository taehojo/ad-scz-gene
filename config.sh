#!/usr/bin/env bash
# AD-SCZ Project Configuration
# Every shell script sources this file first: source /c/AD_Schizo/config.sh

# ── Project base paths ──────────────────────────────────────────────────────────
PROJECT_DIR="/c/AD_Schizo"
DATA_RAW="${PROJECT_DIR}/data/raw"
DATA_PROCESSED="${PROJECT_DIR}/data/processed"
RESULTS_DIR="${PROJECT_DIR}/results"
LOGS_DIR="${PROJECT_DIR}/logs"
TOOLS_DIR="${PROJECT_DIR}/tools"
REF_DIR="${PROJECT_DIR}/reference"
SCRIPTS_DIR="${PROJECT_DIR}/scripts"

# ── Tool paths ──────────────────────────────────────────────────────────────────
CONDA_BASE="${HOME}/miniconda3"
LDSC_ENV_NAME="ldsc_env"
LDSC_DIR="${TOOLS_DIR}/ldsc_py3"
LDSC_PYTHON="${CONDA_BASE}/envs/${LDSC_ENV_NAME}/python.exe"
MAGMA_BIN="${TOOLS_DIR}/magma/magma.exe"
PLINK_BIN="${TOOLS_DIR}/plink/plink.exe"

# R: detected from the system PATH; otherwise the default Windows install location
if command -v Rscript.exe &>/dev/null; then
  RSCRIPT="$(command -v Rscript.exe)"
elif command -v Rscript &>/dev/null; then
  RSCRIPT="$(command -v Rscript)"
else
  # Fallback: pick the newest installed R version
  RSCRIPT=$(ls -1 "C:/Program Files/R"/R-*/bin/Rscript.exe 2>/dev/null | sort -V | tail -1)
  : "${RSCRIPT:=C:/Program Files/R/R-4.5.3/bin/Rscript.exe}"
fi

# Git Bash -> Windows path conversion helper (used when calling Python)
win() { cygpath -w "$1"; }

# ── Raw GWAS files ──────────────────────────────────────────────────────────────
AD_SUMSTATS_RAW="${DATA_RAW}/bellenguez2022_AD.tsv.gz"
SCZ_SUMSTATS_RAW="${DATA_RAW}/pgc3_SCZ.tsv.gz"
AD_SUMSTATS_MUNGED="${DATA_PROCESSED}/AD_munged"
SCZ_SUMSTATS_MUNGED="${DATA_PROCESSED}/SCZ_munged"

# ── Reference files ─────────────────────────────────────────────────────────────
LD_SCORE_DIR="${REF_DIR}/eur_w_ld_chr"
SNPLIST="${REF_DIR}/w_hm3.snplist"
# BaselineLD v2.2 files sit directly under REF_DIR as baselineLD.{CHR}.*
BASELINE_ANNOT_DIR="${REF_DIR}"
BASELINE_ANNOT_PREFIX="${REF_DIR}/baselineLD."   # passed to LDSC as --ref-ld-chr
SLDSC_WEIGHTS_PREFIX="${REF_DIR}/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
SLDSC_FRQ_PREFIX="${REF_DIR}/1000G_Phase3_frq/1000G.EUR.QC."
CELL_TYPE_ANNOT_DIR="${REF_DIR}/single_cell_annotations"
# MAGMA gene.loc: NCBI37 (hg19) preferred -- same assembly as the 1000G Phase3 reference panel
# Size check (> 10KB) guards against empty or HTML-corrupted downloads
MAGMA_GENE_LOC=""
for _candidate in \
    "${REF_DIR}/magma/NCBI37/NCBI37.gene.loc" \
    "${REF_DIR}/magma/NCBI38/NCBI38.gene.loc"; do
  if [[ -f "${_candidate}" ]] && [[ $(wc -c < "${_candidate}") -gt 10000 ]]; then
    MAGMA_GENE_LOC="${_candidate}"; break
  fi
done
unset _candidate
MERGED_PLINK="${REF_DIR}/1000G_EUR_Phase3_plink/1000G.EUR.QC.merged"
MAGMA_BFILE="${MERGED_PLINK}"  # reuse existing genome-wide 1000G EUR Phase3 merged bfile (avoids re-downloading MAGMA's own g1000_eur bundle; same population/build)
LD_BLOCK_FILE="${REF_DIR}/ld_blocks/berisa_pickrell_EUR_hg19.bed"  # GRCh37 LD blocks (LAVA, block permutation); see config.R

# ── AD column names (Bellenguez 2022 -- as in the released file) ────────────────
AD_SNP_COL="variant_id"
AD_CHR_COL="chromosome"
AD_BP_COL="base_pair_location"
AD_A1_COL="effect_allele"
AD_A2_COL="other_allele"
AD_BETA_COL="beta"
AD_SE_COL="standard_error"
AD_P_COL="p_value"
AD_NCASE_COL="n_cases"
AD_NCON_COL="n_controls"
AD_N=487511
AD_NCASE=85934

# ── SCZ column names (PGC3 Trubetskoy 2022 -- as in the released file) ──────────
SCZ_SNP_COL="ID"
SCZ_CHR_COL="CHROM"
SCZ_BP_COL="POS"
SCZ_A1_COL="A1"
SCZ_A2_COL="A2"
SCZ_BETA_COL="BETA"
SCZ_SE_COL="SE"
SCZ_P_COL="PVAL"
SCZ_NCASE_COL="NCAS"
SCZ_NCON_COL="NCON"
SCZ_N=130644        # EUR-only subset (Trubetskoy 2022); full PGC3 = 320,404
SCZ_NCASE=53386     # EUR cases; full PGC3 cases = 76,755
SCZ_NCON=77258      # EUR controls

# ── Prevalence / sample case fraction (for liability-scale h2 conversion) ───────
# AD: Bellenguez 2022 Stage I discovery meta-analysis (N=487,511; cases=85,934 [39,106 clinical + 46,828 UKB-by-proxy]; controls=401,577)
# Corrected 2026-07-26: previously used the abstract-level combined Stage I+II total (788,989/111,326),
# which does not correspond to any genome-wide summary statistics file (Stage II was a targeted
# candidate-locus replication only) — see config.R's N_AD note. This mirror was missed in the
# 2026-07-16 fix to config.R/config_aou.R/config_aou.json; now synced.
K_S_AD="0.1763"    # 85934/487511 sample case fraction
K_AD="0.05"        # population prevalence

# SCZ: PGC3 EUR subset (N=130,644; cases=53,386; controls=77,258)
K_S_SCZ="0.4088"   # 53386/130644 sample case fraction
K_SCZ="0.01"       # population prevalence

# ── Analysis thresholds ─────────────────────────────────────────────────────────
SCZ_IMPINFO_COL="IMPINFO"    # Trubetskoy 2022 PGC3 SCZ: imputation info column name
SCZ_IMPINFO_THRESH="0.8"     # Trubetskoy 2022 PGC3 SCZ imputation quality threshold
MIN_N_FILTER="100"           # minimum per-SNP N (cases+controls) to retain in preprocessing
PVAL_GWAS_THRESH="5e-8"
PVAL_MAGMA_THRESH="2.5e-6"
LD_CLUMP_R2="0.001"
LD_CLUMP_KB="10000"
MUNGE_CHUNKSIZE="500000"          # munge_sumstats.py --chunksize (memory vs speed tradeoff)
PLINK_MEMORY="4096"               # PLINK --memory flag (MB); increase on high-RAM machines
BRYOIS_WINDOW_KB="100"            # sc-LDSC gene-body window (±kb); Bryois 2022 standard = 100
BRYOIS_SPEC_QUANTILE="0.90"       # specificity quantile threshold for top-N% binary annotation
BRYOIS_FDR_ALPHA="0.05"           # FDR significance threshold for sc-LDSC enrichment results
