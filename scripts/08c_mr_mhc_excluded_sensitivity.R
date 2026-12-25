# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 07 (Causal inference): MR with MHC instruments excluded
# Manuscript: Sec 3.6; Table S7
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/mr/MR_results_MHC_excluded_sensitivity.tsv, MR_PRESSO_outlier_test_MHC_excluded.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 08c_mr_mhc_excluded_sensitivity.R
# Sensitivity analysis: rerun 08_mr.R's MR (AD<->SCZ) after excluding MHC-region
# instruments (chr6:25-35Mb, same boundary as config.R's MHC_EXCLUDE constants
# used elsewhere in this project, e.g. coloc.abf). Motivation: 08_mr.R excludes
# no region from instrument selection, despite the manuscript's own text noting
# standard two-sample MR can be biased under sample overlap, and the MHC being
# the most likely single source of unmodeled correlated pleiotropy shared by
# both AD and SCZ GWAS.
# 2026-12-24: fixed seed, 50,000 simulated distributions for MR-PRESSO (MRPRESSO_NBOOT in config.R; 1,000
# before, not seeded), and the outlier-corrected P, 95% CIs, distortion-test P and rsIDs of the outliers
# are saved, as in 08d. MR-PRESSO is run in matrix form (mr_presso_run() in 08_presso_matrix.R; see 08d).
# A second run with seed 20261224 is in results/mr/MR_PRESSO_seed_check.tsv.
set.seed(20261210)

library(MendelianRandomization)
library(data.table)

source("C:/AD_Schizo/config.R")
source(file.path(BASE_DIR, "scripts/08_presso_matrix.R"))   # mr_presso_run()
res_dir <- file.path(RES_DIR, "mr")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== [08c] MR MHC-excluded sensitivity start:", format(Sys.time()), "===\n")

ad  <- fread(AD_PREP_GZ)
scz <- fread(SCZ_PREP_GZ)
cat("  AD:", nrow(ad), "SNPs | SCZ:", nrow(scz), "SNPs\n")

bim <- fread(paste0(MERGED_PLINK, ".bim"),
             col.names = c("CHR","SNP","CM","BP","A1","A2"))[, .(SNP,CHR,BP)]

ad_bp  <- merge(ad,  bim, by="SNP")
scz_bp <- merge(scz, bim, by="SNP")

n_ad_before  <- nrow(ad_bp)
n_scz_before <- nrow(scz_bp)
ad_bp  <- ad_bp[!(CHR == MHC_CHR & BP >= MHC_BP_START & BP <= MHC_BP_END)]
scz_bp <- scz_bp[!(CHR == MHC_CHR & BP >= MHC_BP_START & BP <= MHC_BP_END)]
cat("  MHC exclusion (chr", MHC_CHR, ":", MHC_BP_START, "-", MHC_BP_END, "): removed",
    n_ad_before - nrow(ad_bp), "AD SNPs,", n_scz_before - nrow(scz_bp), "SCZ SNPs\n")

plink_clump <- function(dt, bfile, p_thresh = PVAL_GWAS, r2 = LD_CLUMP_R2, kb = LD_CLUMP_KB) {
  plink_bin <- Sys.which("plink")
  if (plink_bin == "") {
    for (p in c(PLINK_BIN, "plink2")) {
      if (file.exists(p)) { plink_bin <- p; break }
    }
  }
  if (plink_bin == "") {
    cat("  WARNING: plink not found — using distance-based clumping (500kb)\n")
    return(NULL)
  }
  tmp_in  <- tempfile(fileext = ".tsv")
  tmp_out <- tempfile()
  fwrite(dt[, .(SNP, P)], tmp_in, sep = "\t")
  ret <- system2(plink_bin, args = c(
    "--bfile", bfile,
    "--clump", tmp_in,
    "--clump-snp-field", "SNP", "--clump-field", "P",
    "--clump-p1", p_thresh, "--clump-r2", r2, "--clump-kb", kb,
    "--out", tmp_out, "--silent"
  ), stdout = FALSE, stderr = FALSE)
  clump_file <- paste0(tmp_out, ".clumped")
  if (!file.exists(clump_file)) { cat("  plink clump output missing — distance fallback\n"); return(NULL) }
  clumped <- fread(clump_file)
  cat("  plink clumped:", nrow(clumped), "independent loci (r2 <", r2, ")\n")
  clumped$SNP
}

dist_clump <- function(dt, p_thresh = PVAL_GWAS, window_kb = COLOC_WINDOW_KB) {
  sig <- dt[P < p_thresh][order(CHR, P)]
  if (nrow(sig) == 0) return(character(0))
  selected <- c()
  remaining <- copy(sig)
  while (nrow(remaining) > 0) {
    lead <- remaining[1]
    selected <- c(selected, lead$SNP)
    remaining <- remaining[!(CHR == lead$CHR &
                               BP >= lead$BP - window_kb*1000 &
                               BP <= lead$BP + window_kb*1000)]
  }
  cat("  distance clumped:", length(selected), "loci\n")
  selected
}

bfile_ref <- MERGED_PLINK

ad_ivs <- plink_clump(ad_bp, bfile_ref)
if (is.null(ad_ivs))  ad_ivs  <- dist_clump(ad_bp)

scz_ivs <- plink_clump(scz_bp, bfile_ref)
if (is.null(scz_ivs)) scz_ivs <- dist_clump(scz_bp)

cat("  AD instruments (MHC-excluded):", length(ad_ivs), "\n")
cat("  SCZ instruments (MHC-excluded):", length(scz_ivs), "\n")

steiger_filter <- function(exp_sub, out_sub) {
  r2_exp <- (exp_sub$BETA / exp_sub$SE)^2 / exp_sub$N
  r2_out <- (out_sub$BETA / out_sub$SE)^2 / out_sub$N
  keep   <- r2_exp > r2_out
  n_removed <- sum(!keep)
  if (n_removed > 0)
    cat("  Steiger: removed", n_removed, "IVs with r2_outcome >= r2_exposure\n")
  exp_sub$SNP[keep]
}

is_palindromic <- function(a1, a2) {
  toupper(paste0(a1, a2)) %in% c("AT", "TA", "CG", "GC")
}

outlier_tests <- list()   # MR-PRESSO outlier test of every instrument, by direction

run_mr <- function(exposure_snps, exposure_dt, outcome_dt, direction_label) {
  cat("\n--- MR (MHC-excluded):", direction_label, "---\n")
  if (length(exposure_snps) < 3) {
    cat("  Fewer than 3 instruments, skipping\n")
    return(NULL)
  }
  exp_sub <- exposure_dt[SNP %in% exposure_snps]
  out_sub <- outcome_dt[SNP %in% exposure_snps]
  common  <- intersect(exp_sub$SNP, out_sub$SNP)
  cat("  Instruments with outcome data:", length(common), "\n")
  if (length(common) < 3) { cat("  Too few common SNPs\n"); return(NULL) }

  exp_sub <- exp_sub[SNP %in% common][order(SNP)]
  out_sub <- out_sub[SNP %in% common][order(SNP)]

  palin <- is_palindromic(exp_sub$A1, exp_sub$A2)
  if (any(palin)) {
    cat("  Removing", sum(palin), "palindromic SNPs (A/T or C/G)\n")
    exp_sub <- exp_sub[!palin]; out_sub <- out_sub[!palin]
  }

  a1e <- toupper(exp_sub$A1); a2e <- toupper(exp_sub$A2)
  a1o <- toupper(out_sub$A1); a2o <- toupper(out_sub$A2)
  same     <- a1e == a1o & a2e == a2o
  flip     <- a1e == a2o & a2e == a1o
  mismatch <- !same & !flip
  if (any(mismatch)) {
    cat("  Removing", sum(mismatch), "allele-mismatch SNPs (irreconcilable strand)\n")
    keep <- !mismatch
    exp_sub <- exp_sub[keep]; out_sub <- out_sub[keep]; flip <- flip[keep]
  }
  out_sub[flip, BETA := -BETA]

  if (nrow(exp_sub) < 3) { cat("  Too few SNPs after harmonization\n"); return(NULL) }

  exp_sub[, F_stat := (BETA / SE)^2]
  n_weak <- sum(exp_sub$F_stat < F_STAT_THRESH)
  cat("  Mean F-statistic:", round(mean(exp_sub$F_stat), 1),
      "| Weak IVs (F <", F_STAT_THRESH, "):", n_weak, "\n")

  valid_snps <- steiger_filter(exp_sub, out_sub)
  if (length(valid_snps) < 3) {
    cat("  Too few IVs after Steiger filtering\n"); return(NULL)
  }
  cat("  IVs after Steiger:", length(valid_snps), "\n")
  exp_sub <- exp_sub[SNP %in% valid_snps]
  out_sub <- out_sub[SNP %in% valid_snps]

  mr_input_obj <- mr_input(
    bx   = exp_sub$BETA, bxse = exp_sub$SE,
    by   = out_sub$BETA, byse = out_sub$SE,
    snps = exp_sub$SNP
  )

  results <- list()

  ivw <- tryCatch(mr_ivw(mr_input_obj), error = function(e) NULL)
  if (!is.null(ivw)) {
    cat("  IVW: beta=", round(ivw@Estimate, 4), "SE=", round(ivw@StdError, 4),
        "P=", formatC(ivw@Pvalue, format="e", digits=2), "\n")
    cat("  IVW Q=", round(ivw@Heter.Stat[1], 2),
        "P-het=", formatC(ivw@Heter.Stat[2], format="e", digits=2), "\n")
    results$IVW <- data.table(method="IVW", beta=ivw@Estimate,
                               se=ivw@StdError, p=ivw@Pvalue, n_snps=ivw@SNPs,
                               mean_F=round(mean(exp_sub$F_stat), 1),
                               Q=ivw@Heter.Stat[1], Q_pval=ivw@Heter.Stat[2])
  }

  wm <- tryCatch(mr_median(mr_input_obj, weighting = "weighted"), error = function(e) NULL)
  if (!is.null(wm)) {
    cat("  WM:  beta=", round(wm@Estimate, 4), "SE=", round(wm@StdError, 4),
        "P=", formatC(wm@Pvalue, format="e", digits=2), "\n")
    results$WM <- data.table(method="WeightedMedian", beta=wm@Estimate,
                              se=wm@StdError, p=wm@Pvalue, n_snps=wm@SNPs)
  }

  egger <- tryCatch(mr_egger(mr_input_obj), error = function(e) NULL)
  if (!is.null(egger)) {
    cat("  Egger: beta=", round(egger@Estimate, 4), "intercept=",
        round(egger@Intercept, 4), "P=", formatC(egger@Pvalue.Est, format="e", digits=2),
        "| intercept_se=", round(egger@StdError.Int, 5),
        "intercept_P=", formatC(egger@Pvalue.Int, format="e", digits=2), "\n")
    results$Egger <- data.table(method="MR-Egger", beta=egger@Estimate,
                                 se=egger@StdError.Est, p=egger@Pvalue.Est,
                                 intercept=egger@Intercept, intercept_se=egger@StdError.Int,
                                 intercept_p=egger@Pvalue.Int, n_snps=egger@SNPs)
  }

  if (requireNamespace("MRPRESSO", quietly = TRUE)) {
    presso_df <- data.frame(
      BetaExposure = exp_sub$BETA, SdExposure = exp_sub$SE,
      BetaOutcome  = out_sub$BETA, SdOutcome  = out_sub$SE
    )
    presso <- tryCatch(
      mr_presso_run(
        BetaOutcome = "BetaOutcome", BetaExposure = "BetaExposure",
        SdOutcome   = "SdOutcome",   SdExposure   = "SdExposure",
        OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
        data = presso_df, NbDistribution = MRPRESSO_NBOOT, SignifThreshold = 0.05
      ),
      error = function(e) { cat("  MR-PRESSO error:", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(presso)) {
      global_p  <- presso[["MR-PRESSO results"]][["Global Test"]][["Pvalue"]]
      main_rows <- presso[["Main MR results"]]
      cat("  MR-PRESSO global P:", formatC(global_p, format="e", digits=2), "\n")
      raw_beta <- main_rows[1, "Causal Estimate"]
      raw_se   <- main_rows[1, "Sd"]
      results$MRPRESSO_raw <- data.table(method="MRPRESSO-raw", beta=raw_beta,
                                          se=raw_se, p=main_rows[1, "P-value"], n_snps=nrow(exp_sub),
                                          presso_global_p=global_p)
      if (!is.null(presso[["MR-PRESSO results"]][["Outlier Test"]]))
        outlier_tests[[direction_label]] <<- data.table(direction=direction_label, SNP=exp_sub$SNP,
          outlier_p_bonferroni=as.character(presso[["MR-PRESSO results"]][["Outlier Test"]]$Pvalue))
      if (nrow(main_rows) >= 2) {
        corr_beta <- main_rows[2, "Causal Estimate"]
        corr_se   <- main_rows[2, "Sd"]
        corr_p   <- main_rows[2, "P-value"]
        dt_res   <- presso[["MR-PRESSO results"]][["Distortion Test"]]
        outl     <- dt_res[["Outliers Indices"]]
        dist_p   <- dt_res[["Pvalue"]]
        n_out    <- if (is.null(outl) || is.character(outl)) 0L else length(outl)
        out_snps <- if (n_out > 0) paste(exp_sub$SNP[outl], collapse=",") else NA_character_
        cat("  MR-PRESSO corrected P:", corr_p, "| outliers:", n_out, "| distortion P:", dist_p, "\n")
        cat("  MR-PRESSO outliers:", out_snps, "\n")
        cat("  MR-PRESSO outlier-corrected: beta=", round(corr_beta, 4), "\n")
        results$MRPRESSO_corr <- data.table(method="MRPRESSO-corrected", beta=corr_beta,
                                             se=corr_se, p=corr_p, n_snps=nrow(exp_sub) - n_out,
                                             presso_n_outliers=n_out, presso_distortion_p=as.character(dist_p),
                                             presso_outliers=out_snps)
      }
    }
  } else {
    cat("  MR-PRESSO: package not installed, skipping\n")
  }

  if (length(results) == 0) return(NULL)
  dt <- rbindlist(results, fill = TRUE)
  dt[, direction := direction_label]
  dt
}

mr_ad_scz <- run_mr(ad_ivs,  ad,  scz, "AD -> SCZ")
mr_scz_ad <- run_mr(scz_ivs, scz, ad,  "SCZ -> AD")

all_mr <- rbindlist(Filter(Negate(is.null), list(mr_ad_scz, mr_scz_ad)), fill = TRUE)
if (nrow(all_mr) > 0) {
  all_mr[, ci_lo := beta - 1.959964 * se]
  all_mr[, ci_hi := beta + 1.959964 * se]
  all_mr[grepl("^MRPRESSO", method), presso_n_simulations := MRPRESSO_NBOOT]
  new_cols <- c("presso_n_outliers", "presso_distortion_p", "ci_lo", "ci_hi", "presso_outliers", "presso_n_simulations")
  setcolorder(all_mr, c(setdiff(names(all_mr), new_cols), new_cols))
  fwrite(all_mr, file.path(res_dir, "MR_results_MHC_excluded_sensitivity.tsv"), sep = "\t")
  fwrite(rbindlist(outlier_tests), file.path(res_dir, "MR_PRESSO_outlier_test_MHC_excluded.tsv"), sep = "\t")
  cat("\nAll MR results (MHC-excluded):\n")
  print(all_mr[, .(direction, method, beta, se, p, n_snps)])
}

cat("\n=== [08c] MR MHC-excluded sensitivity done:", format(Sys.time()), "===\n")
