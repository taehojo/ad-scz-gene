#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): Shared constants for the AoU R scripts (same study parameters as config.R)
# Manuscript: Sec 2.12
# Run on: All of Us Researcher Workbench
# Main outputs: -
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# config_aou.R -- shared constants for the scripts run on the AoU Workbench
# Defines the same study parameters as the local config.R.
# source("config_aou.R")  -- used by 11d, 11e, 11g, 11h, 11i.
#
# Upload this file to the AoU Workbench with gsutil:
#   gsutil cp scripts/config_aou.R    gs://YOUR_BUCKET/scripts/
#   gsutil cp scripts/config_aou.json gs://YOUR_BUCKET/scripts/  <- for the Python scripts

# ── Sample information (same values as config.R) ───────────────────────────────
# Corrected 2026-07-16: N_AD was hardcoded to Bellenguez et al. 2022's abstract-level
# combined Stage I+II total (788,989/111,326/677,663), but this project's actual AD
# sumstats file is Stage I only (no genome-wide summary stats exist for the combined
# total) — see config.R for full provenance note. This duplicate copy had drifted
# out of sync with config.R and must be re-uploaded to AoU (gsutil cp) before rerunning
# 11d/11e/11g/11h.
N_AD       <- 487511L;  N_AD_CASE  <- 85934L;   N_AD_CTRL  <- 401577L
N_SCZ      <- 130644L;  N_SCZ_CASE <- 53386L;   N_SCZ_CTRL <- 77258L

# Population prevalences for the liability-scale R2 conversion
K_AD    <- 0.05      # AD population prevalence
K_SCZ   <- 0.01      # SCZ population prevalence
K_S_AD  <- N_AD_CASE  / N_AD    # ≈ 0.1763 (sample case fraction)
K_S_SCZ <- N_SCZ_CASE / N_SCZ   # ≈ 0.4088

# n_eff = 4 * N_case * N_ctrl / N_total (Lee et al. 2012)
AD_NEFF  <- 4 * N_AD_CASE  * N_AD_CTRL  / N_AD    # ≈ 283,247
SCZ_NEFF <- 4 * N_SCZ_CASE * N_SCZ_CTRL / N_SCZ   # ≈ 126,280

# ── Analysis thresholds ─────────────────────────────────────────────────────────
N_MAIN_MODELS <- 4L          # number of main models (Bonferroni denominator)
P_BONF        <- 0.05 / N_MAIN_MODELS

# ── AoU working paths (fixed) ───────────────────────────────────────────────────
WORK_DIR  <- "/home/jupyter/aou_prs"
QC_DIR    <- file.path(WORK_DIR, "qc")
LDREF_DIR <- file.path(WORK_DIR, "ldref")
OUT_DIR   <- file.path(WORK_DIR, "results")

# ── EUR ancestry definition (cb_search_person column values) ────────────────────
EUR_RACE              <- "White"
EUR_ETHNICITY         <- "Not Hispanic or Latino"
EUR_ANCESTRY_PRED     <- "eur"   # ancestry_pred_other value in ancestry_preds.tsv
ANCESTRY_PREDS_RELPATH <- "wgs/short_read/snpindel/aux/ancestry/echo_v4_r2.ancestry_preds.tsv"
WGS_VDS_RELPATH        <- "wgs/short_read/snpindel/vds/hail.vds"
WGS_PLINK_BED_RELPATH  <- "wgs/short_read/snpindel/acaf_threshold/plink_bed"
MAP_HM3_GCS_RELPATH    <- "ldref/map_hm3.rds"           # HapMap3 SNP map (path relative to the bucket)
LDMAT_HM3_ZIP_RELPATH  <- "ldref/ldref_with_blocks.zip"  # HapMap3 LD matrices zip (path relative to the bucket)

# ── Phenotype-definition parameters (shared by 11b and 11b2) ────────────────────
MIN_DX_AD   <- 2L    # minimum number of AD diagnosis records
MIN_DX_SCZ  <- 2L    # minimum number of SCZ diagnosis records
MIN_AD_AGE  <- 60L   # minimum AD onset age (years)

# ── PPI + drug-target parameters (not used in the reported analyses) ───────────
STRING_VERSION    <- "12.0"  # STRINGdb version
STRING_SCORE_MIN  <- 400L    # minimum combined score (medium confidence)
DGIDB_BATCH_SIZE  <- 50L     # DGIdb API batch size
MIN_CASES_DRUG    <- 10L     # minimum cases for drug-AD analyses (not used in the reported analyses)

# ── Survival-analysis parameters (11g) ──────────────────────────────────────────
MIN_LOGISTIC_CASE <- 10L     # minimum cases for logistic regression
MIN_KM_TOTAL      <- 50L     # minimum total sample for Kaplan-Meier
MIN_KM_CASE       <- 5L      # minimum events (cases) for Kaplan-Meier

# ── PheWAS parameters (11h) ─────────────────────────────────────────────────────
MIN_PHEWAS_CASE  <- 50L      # minimum cases per phenotype
MAX_PHEWAS_CODE  <- 2000L    # maximum number of ICD-10 codes analysed
ALPHA_PHEWAS     <- 0.05     # PheWAS significance level (Bonferroni/FDR)

# ── Genotype / PRS technical parameters ─────────────────────────────────────────
GENOME_BUILD         <- "GRCh38"
MIN_LDREF_MATCH_SNP  <- 50000L   # minimum SNPs matched to the LDpred2 LD reference
N_PCS                <- 10L      # number of PCs included in regressions

# ── Canonical PRS-method tag ────────────────────────────────────────────────────
# 11d_aou_ldpred2.R is the canonical PRS script. Earlier exploratory alternatives
# (weights scored with plink2 or Hail) could write the same prs_scores_aou.tsv, so every
# 11d script writes a 'method' column with its own name, and 11e/11g/11h check that
# column when loading the scores. Only 11d_aou_ldpred2.R is included in this
# repository, as it is the method reported in the paper.
CANONICAL_PRS_METHOD <- "ldpred2_bigsnpr"

# ── Analysis thresholds (additional) ────────────────────────────────────────────
MIN_CROSS_PRED_CASE  <- 20L      # minimum cases/controls for cross-trait prediction
AGE_SENSITIVITY_CUT  <- 75L      # upper age bound for the age-stratum sensitivity analysis (years)

# ── Parallel processing: AoU runs on GCE instances, not Slurm ──────────────────
NCORES <- local({
  # detect the GCE instance core count with nproc; fall back to 4
  n <- tryCatch(as.integer(system("nproc", intern = TRUE)), error = function(e) 4L)
  max(1L, min(n, 16L))   # clamp to 1-16
})
