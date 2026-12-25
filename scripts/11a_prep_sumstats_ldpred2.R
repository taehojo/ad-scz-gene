#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): Converts the processed GWAS to LDpred2 input (local; uploaded to the workspace bucket)
# Manuscript: Sec 2.11
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/prs/ldpred2_input/{AD,SCZ}_ldpred2_input.tsv.gz
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 11a_prep_sumstats_ldpred2.R
# Run locally (Windows): converts the processed GWAS sumstats to the LDpred2 input format
# Reads AD_prep.tsv.gz / SCZ_prep.tsv.gz (LDSC format: SNP A1 A2 BETA SE P N)
# and writes the LDpred2 format (rsid a1 a0 beta beta_se n_eff p)
#
# Note: the processed files carry no chr/pos, so no liftover is done here.
#       LDpred2 on AoU therefore matches by rsID (join_by_pos=FALSE).
#
# Run: Rscript C:/AD_Schizo/scripts/11a_prep_sumstats_ldpred2.R
# Then upload to AoU:
#   gsutil cp results/prs/ldpred2_input/*.tsv.gz gs://YOUR_BUCKET/sumstats/

source("C:/AD_Schizo/config.R")
suppressPackageStartupMessages(library(data.table))

OUT_DIR <- file.path(RES_DIR, "prs", "ldpred2_input")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=== [11a] LDpred2 sumstats preparation start:", format(Sys.time()), "===\n")
cat("Input format: LDSC standard (SNP A1 A2 BETA SE P N)\n")
cat("Output format: LDpred2 (rsid a1 a0 beta beta_se n_eff p)\n\n")

# ── Shared processing function ──────────────────────────────────────────────────
prep_ldpred2 <- function(gz_path, n_eff_fixed, label) {
  cat(sprintf("[%s] reading: %s\n", label, basename(gz_path)))
  dt <- fread(gz_path)
  cat(sprintf("  input: %d SNPs, columns: %s\n", nrow(dt), paste(names(dt), collapse=" ")))

  # LDSC standard columns -> LDpred2 column names
  # PREP_SNP="SNP", PREP_A1="A1", PREP_A2="A2", PREP_BETA="BETA", PREP_SE="SE", PREP_P="P"
  setnames(dt,
    old = c(PREP_SNP, PREP_A1, PREP_A2, PREP_BETA, PREP_SE, PREP_P),
    new = c("rsid",   "a1",    "a0",    "beta",     "beta_se", "p"))

  # keep rs# IDs only
  dt <- dt[grepl("^rs[0-9]+$", rsid)]
  # keep valid effect sizes only
  dt <- dt[!is.na(beta) & !is.na(beta_se) & beta_se > 0 & is.finite(beta)]
  # drop duplicate rsIDs (keep the smallest beta_se, i.e. the most precise estimate)
  dt <- dt[dt[, .I[which.min(beta_se)], by = rsid]$V1]

  # n_eff: effective sample size of a case-control study
  # 4 * N_case * N_ctrl / N_total (Lee et al. 2012 liability-scale formula)
  dt[, n_eff := n_eff_fixed]

  out_cols <- c("rsid", "a1", "a0", "beta", "beta_se", "n_eff", "p")
  cat(sprintf("  after processing: %d SNPs\n", nrow(dt)))
  dt[, ..out_cols]
}

# ── 1. AD (Bellenguez 2022) ──────────────────────────────────────────────────
ad_out   <- file.path(OUT_DIR, "AD_ldpred2_input.tsv.gz")
AD_NEFF  <- 4 * N_AD_CASE * N_AD_CTRL / N_AD   # ≈ 283,247 (corrected 2026-07-16; was ≈382,470 under the old wrong N_AD=788,989)

if (!file.exists(ad_out)) {
  ad <- prep_ldpred2(AD_PREP_GZ, AD_NEFF, "AD")
  fwrite(ad, ad_out, sep = "\t")
  cat(sprintf("  saved: %s (%.1f MB)\n",
              basename(ad_out), file.info(ad_out)$size / 1e6))
} else {
  ad <- fread(ad_out, nrows = 1)
  cat(sprintf("[AD] already exists: %s -- skipping\n", basename(ad_out)))
}

# ── 2. SCZ (PGC3 Trubetskoy 2022 EUR) ───────────────────────────────────────
scz_out  <- file.path(OUT_DIR, "SCZ_ldpred2_input.tsv.gz")
SCZ_NEFF <- 4 * N_SCZ_CASE * N_SCZ_CTRL / N_SCZ  # ≈ 126,280

if (!file.exists(scz_out)) {
  scz <- prep_ldpred2(SCZ_PREP_GZ, SCZ_NEFF, "SCZ")
  fwrite(scz, scz_out, sep = "\t")
  cat(sprintf("  saved: %s (%.1f MB)\n",
              basename(scz_out), file.info(scz_out)$size / 1e6))
} else {
  scz <- fread(scz_out, nrows = 1)
  cat(sprintf("[SCZ] already exists: %s -- skipping\n", basename(scz_out)))
}

# ── 3. Summary ──────────────────────────────────────────────────────────────────
cat("\n=== Summary ===\n")
for (f in c(ad_out, scz_out)) {
  dt_check <- fread(f, nrows = 3)
  n_snp    <- nrow(fread(f, select = 1L))
  cat(sprintf("  %s: %d SNP, n_eff=%.0f\n",
              basename(f), n_snp,
              if ("n_eff" %in% names(dt_check)) dt_check$n_eff[1] else NA))
}

cat("\n=== done:", format(Sys.time()), "===\n")
cat("\nAoU upload commands (run in the AoU Workbench terminal):\n")
cat(sprintf("  gsutil cp %s gs://YOUR_WORKSPACE_BUCKET/sumstats/\n", ad_out))
cat(sprintf("  gsutil cp %s gs://YOUR_WORKSPACE_BUCKET/sumstats/\n", scz_out))
