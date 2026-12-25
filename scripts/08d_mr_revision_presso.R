# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 07 (Causal inference): R1: MR with 95% CIs and MR-PRESSO outlier-corrected estimates (seeded)
# Manuscript: Table S7
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/mr/MR_results_R1_with_CI.tsv, MR_PRESSO_outlier_test.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 08d_mr_revision_presso.R  (R1 revision, 2026-12-10)
# Identical to 08_mr.R (same instruments, harmonization, Steiger filter) but additionally
# saves 95% CIs, MR-PRESSO outlier-corrected P, n outliers and distortion-test P.
# Output: results/mr/MR_results_R1_with_CI.tsv (does not overwrite MR_results.tsv)
# 2026-12-24: MR-PRESSO uses 50,000 simulated distributions (MRPRESSO_NBOOT in config.R; 1,000 before).
# The P-value of its outlier test is the share of simulations multiplied by the number of instruments.
# With 1,000 simulations and 130 instruments the smallest step is 0.13, so the list of outliers
# depended on the seed. The rsIDs of the outliers and the outlier test of every instrument are saved.
# The package function refits all leave-one-out regressions in every simulation and would run for hours.
# mr_presso_run() (08_presso_matrix.R) does the same calculation in matrix form: same regressions, same random
# draws, and identical files with 1,000 simulations. The package function has not been run to the end with 50,000.
# A second run with seed 20261224 is in results/mr/MR_PRESSO_seed_check.tsv.
set.seed(20261210)
# Mendelian Randomization: AD -> SCZ and SCZ -> AD
# Methods: IVW, Weighted Median, MR-Egger, MR-PRESSO

library(MendelianRandomization)
library(data.table)

source("C:/AD_Schizo/config.R")
source(file.path(BASE_DIR, "scripts/08_presso_matrix.R"))   # mr_presso_run()
ref_dir <- REF_DIR
res_dir <- file.path(RES_DIR, "mr")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== [08] MR start:", format(Sys.time()), "===\n")

# ── 1. Load sumstats ──────────────────────────────────────────────────────────
cat("[1/4] Loading summary statistics...\n")

ad  <- fread(AD_PREP_GZ)
scz <- fread(SCZ_PREP_GZ)
cat("  AD:", nrow(ad), "SNPs | SCZ:", nrow(scz), "SNPs\n")

# ── 2. Select instruments (GWS SNPs from exposure, LD-pruned) ─────────────────
cat("[2/4] Selecting independent GWAS instruments...\n")

bim <- fread(paste0(MERGED_PLINK, ".bim"),
             col.names = c("CHR","SNP","CM","BP","A1","A2"))[, .(SNP,CHR,BP)]

ad_bp  <- merge(ad,  bim, by="SNP")
scz_bp <- merge(scz, bim, by="SNP")

# LD-based clumping via plink (r2 < 0.001, 10Mb window)
# Falls back to distance-based if plink unavailable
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

# Note: dist_clump uses COLOC_WINDOW_KB (500 kb) — standard for LD-free pruning because
# LD in Europeans decays within ~500kb, making distance a reasonable proxy.
# plink_clump uses LD_CLUMP_KB (10 Mb) because LD-based pruning (r2<0.001) works at larger scale.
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

cat("  AD instruments:", length(ad_ivs), "\n")
cat("  SCZ instruments:", length(scz_ivs), "\n")

# ── 3. Build MR input objects ─────────────────────────────────────────────────
cat("[3/4] Running MR...\n")

steiger_filter <- function(exp_sub, out_sub) {
  # Keep IVs where explained variance in exposure > outcome
  # r2 ~ z^2 / N (per-SNP approximation)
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
  cat("\n--- MR:", direction_label, "---\n")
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

  # ── Remove palindromic SNPs (A/T, C/G): strand ambiguity prevents safe harmonization
  palin <- is_palindromic(exp_sub$A1, exp_sub$A2)
  if (any(palin)) {
    cat("  Removing", sum(palin), "palindromic SNPs (A/T or C/G)\n")
    exp_sub <- exp_sub[!palin]; out_sub <- out_sub[!palin]
  }

  # ── Allele harmonization with mismatch detection ──────────────────────────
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

  # F-statistic per IV (strength of instrument)
  exp_sub[, F_stat := (BETA / SE)^2]
  n_weak <- sum(exp_sub$F_stat < F_STAT_THRESH)
  cat("  Mean F-statistic:", round(mean(exp_sub$F_stat), 1),
      "| Weak IVs (F <", F_STAT_THRESH, "):", n_weak, "\n")

  # Steiger filtering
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

  # IVW + Cochran Q heterogeneity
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

  # Weighted Median
  wm <- tryCatch(mr_median(mr_input_obj, weighting = "weighted"), error = function(e) NULL)
  if (!is.null(wm)) {
    cat("  WM:  beta=", round(wm@Estimate, 4), "SE=", round(wm@StdError, 4),
        "P=", formatC(wm@Pvalue, format="e", digits=2), "\n")
    results$WM <- data.table(method="WeightedMedian", beta=wm@Estimate,
                              se=wm@StdError, p=wm@Pvalue, n_snps=wm@SNPs)
  }

  # MR-Egger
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

  # MR-PRESSO (outlier-robust; detects and removes pleiotropic outlier IVs)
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
      if (nrow(main_rows) >= 2) {   # outlier-corrected estimate available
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

# ── 4. Save results ───────────────────────────────────────────────────────────
cat("\n[4/4] Saving MR results...\n")

all_mr <- rbindlist(Filter(Negate(is.null), list(mr_ad_scz, mr_scz_ad)), fill = TRUE)
if (nrow(all_mr) > 0) {
  all_mr[, ci_lo := beta - 1.959964 * se]
  all_mr[, ci_hi := beta + 1.959964 * se]
  all_mr[grepl("^MRPRESSO", method), presso_n_simulations := MRPRESSO_NBOOT]
  setcolorder(all_mr, c(setdiff(names(all_mr), c("presso_outliers", "presso_n_simulations")),
                        "presso_outliers", "presso_n_simulations"))
  fwrite(all_mr, file.path(res_dir, "MR_results_R1_with_CI.tsv"), sep = "\t")
  fwrite(rbindlist(outlier_tests), file.path(res_dir, "MR_PRESSO_outlier_test.tsv"), sep = "\t")
  cat("\nAll MR results:\n")
  print(all_mr[, .(direction, method, beta, se, p, n_snps)])

  sig <- all_mr[p < 0.05]
  cat("\nNominally significant MR results (P < 0.05):", nrow(sig), "\n")
  if (nrow(sig) > 0) print(sig[, .(direction, method, beta, se, p)])
}

cat("\n=== [08] MR done:", format(Sys.time()), "===\n")