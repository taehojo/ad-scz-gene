# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 07 (Causal inference): CAUSE (AD->SCZ, SCZ->AD)
# Manuscript: Sec 2.5, 3.6; Table S7
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/lcm/CAUSE_summary.tsv, cause_*.rds
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 07_lcm_cause.R
# Latent Causal Model (CAUSE): distinguish causation from genetic confounding
# Tests: AD -> SCZ, SCZ -> AD
#
# R1 correction (2026-12-22): LD pruning
# --------------------------------------
# CAUSE assumes that the variants used for the posteriors are independent. Earlier versions of
# this script passed every variant with an exposure P below CAUSE_PVAL_THRESH to cause(), without
# pruning, so one association signal was counted many times (143,127 variants for SCZ -> AD, of
# which 3,073 are independent at r2 < 0.01). The model comparison was then far too certain
# and the interval of gamma far too narrow. The variants are now clumped with plink against the
# 1000 Genomes EUR panel (r2 < CAUSE_CLUMP_R2 within CAUSE_CLUMP_KB, smallest exposure P kept
# first), as in the CAUSE documentation. The nuisance parameters are estimated as before from a
# random sample of genome-wide variants, for which pruning is not needed.
#
# Usage: Rscript 07_lcm_cause.R            both directions, r2 < CAUSE_CLUMP_R2 (reported)
#        Rscript 07_lcm_cause.R 0.1        the same with another r2 threshold (sensitivity check;
#                                          the output goes to CAUSE_summary_r2_0.1.tsv)

library(cause)
library(data.table)

source("C:/AD_Schizo/config.R")
r2_arg   <- commandArgs(trailingOnly = TRUE)
CLUMP_R2 <- if (length(r2_arg)) as.numeric(r2_arg[1]) else CAUSE_CLUMP_R2
TAG      <- if (CLUMP_R2 == CAUSE_CLUMP_R2) "" else paste0("_r2_", CLUMP_R2)
res_dir <- file.path(RES_DIR, "lcm")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== [07] CAUSE/LCM start:", format(Sys.time()), "===\n")

# ── 1. Load sumstats ──────────────────────────────────────────────────────────
cat("[1/5] Loading summary statistics...\n")

cols <- c("SNP", "A1", "A2", "BETA", "SE")
ad  <- fread(AD_PREP_GZ,  select = cols)
scz <- fread(SCZ_PREP_GZ, select = cols)
cat("  AD:", nrow(ad), "| SCZ:", nrow(scz), "SNPs\n")

# ── 2. Merge datasets ─────────────────────────────────────────────────────────
cat("[2/5] Merging datasets (AD=trait1, SCZ=trait2)...\n")

# gwas_merge expects: dat1, dat2, and column mapping
# A1 = effect allele (same as our A1)
X_ad_scz <- gwas_merge(ad, scz,
  snp_name_cols  = c("SNP",  "SNP"),
  beta_hat_cols  = c("BETA", "BETA"),
  se_cols        = c("SE",   "SE"),
  A1_cols        = c("A1",   "A1"),
  A2_cols        = c("A2",   "A2"))
cat("  Common SNPs:", nrow(X_ad_scz), "\n")

# Reverse merge for SCZ -> AD direction
X_scz_ad <- gwas_merge(scz, ad,
  snp_name_cols  = c("SNP",  "SNP"),
  beta_hat_cols  = c("BETA", "BETA"),
  se_cols        = c("SE",   "SE"),
  A1_cols        = c("A1",   "A1"),
  A2_cols        = c("A2",   "A2"))
cat("  Common SNPs (SCZ->AD):", nrow(X_scz_ad), "\n")
rm(ad, scz); invisible(gc())

# ── 3. Estimate nuisance parameters ──────────────────────────────────────────
cat("[3/5] Estimating nuisance parameters...\n")

params_file <- file.path(res_dir, "cause_params.rds")
if (file.exists(params_file)) {
  params_ad_scz <- readRDS(params_file)
  cat("  Loaded params from cache\n")
} else {
  cat("  Fitting mixture model (sample 1M SNPs for speed)...\n")
  set.seed(CAUSE_SEED)
  snp_sample <- sample(X_ad_scz$snp, min(CAUSE_SAMPLE_SIZE, nrow(X_ad_scz)))
  params_ad_scz <- est_cause_params(X_ad_scz, variants = snp_sample)
  saveRDS(params_ad_scz, params_file)
  cat("  Params estimated and cached\n")
}

# Params for SCZ->AD (re-estimate with SCZ as trait1)
params_file2 <- file.path(res_dir, "cause_params_scz_ad.rds")
if (file.exists(params_file2)) {
  params_scz_ad <- readRDS(params_file2)
  cat("  Loaded SCZ->AD params from cache\n")
} else {
  cat("  Fitting SCZ->AD mixture model...\n")
  set.seed(CAUSE_SEED)
  snp_sample2 <- sample(X_scz_ad$snp, min(CAUSE_SAMPLE_SIZE, nrow(X_scz_ad)))
  params_scz_ad <- est_cause_params(X_scz_ad, variants = snp_sample2)
  saveRDS(params_scz_ad, params_file2)
  cat("  Params estimated and cached\n")
}

# ── 4. Run CAUSE ──────────────────────────────────────────────────────────────
cat("[4/5] Running CAUSE...\n")

# Independent variants among those with exposure P < pval_thresh (plink --clump, 1000G EUR).
prune_variants <- function(X, pval_thresh, r2, kb) {
  cand <- data.table(SNP = X$snp, P = X$p1)[P < pval_thresh]
  f <- tempfile("cause_clump_")
  fwrite(cand, paste0(f, ".txt"), sep = "\t")
  system2(PLINK_BIN, c("--bfile", MERGED_PLINK, "--clump", paste0(f, ".txt"),
          "--clump-snp-field", "SNP", "--clump-field", "P",
          "--clump-p1", pval_thresh, "--clump-p2", pval_thresh,
          "--clump-r2", r2, "--clump-kb", kb, "--memory", "2000", "--out", f),
          stdout = FALSE, stderr = FALSE)
  keep <- fread(paste0(f, ".clumped"))$SNP
  cat("  Variants with p1 <", pval_thresh, ":", nrow(cand), "| independent at r2 <", r2,
      "within", kb, "kb:", length(keep), "\n")
  list(n_candidates = nrow(cand), snps = keep)
}

run_cause_cached <- function(X, params, direction, out_file, pval_thresh = CAUSE_PVAL_THRESH) {
  if (file.exists(out_file)) {
    cat("  Loaded from cache:", direction, "\n")
    return(readRDS(out_file))
  }
  cat("  Fitting:", direction, "...\n")
  pr <- prune_variants(X, pval_thresh, CLUMP_R2, CAUSE_CLUMP_KB)
  res <- cause(X = X, param_ests = params, variants = pr$snps, pval_thresh = pval_thresh)
  res$n_candidates <- pr$n_candidates
  res$n_pruned     <- nrow(res$data)
  saveRDS(res, out_file)
  res
}

cause_ad_scz <- run_cause_cached(X_ad_scz, params_ad_scz, "AD -> SCZ",
                                  file.path(res_dir, paste0("cause_AD_SCZ_ldpruned", TAG, ".rds")))
cause_scz_ad <- run_cause_cached(X_scz_ad, params_scz_ad, "SCZ -> AD",
                                  file.path(res_dir, paste0("cause_SCZ_AD_ldpruned", TAG, ".rds")))

# ── 5. Parse and report results ────────────────────────────────────────────────
cat("[5/5] Summarizing results...\n")

parse_cause_result <- function(res, direction) {
  if (is.null(res)) return(NULL)
  s <- tryCatch(summary(res, digits = 3), error = function(e) NULL)
  if (is.null(s)) return(NULL)

  cat("\n=== CAUSE:", direction, "===\n")

  # CAUSE 1.2.x: summary has s$z, s$p; model table in res$elpd
  # Older CAUSE: summary has s$elpd data frame
  z_elpd_val    <- NA_real_
  p_causal_val  <- NA_real_
  delta_elpd_val <- NA_real_
  se_elpd_val   <- NA_real_

  # Try new CAUSE 1.2.x API: s$z and s$p are scalars
  if (!is.null(s$z) && is.numeric(s$z)) {
    z_elpd_val   <- as.numeric(s$z)
    p_causal_val <- if (!is.null(s$p)) as.numeric(s$p) else pnorm(z_elpd_val)
  }

  # res$elpd data frame (cause object, not summary): rows = pairwise model comparisons
  # Last row = sharing vs causal
  if (!is.null(res$elpd) && is.data.frame(res$elpd)) {
    elpd_df <- res$elpd
    cat("Model comparison (res$elpd):\n"); print(elpd_df)
    # Find sharing vs causal row
    sc_row <- which(
      (elpd_df$model1 == "sharing" & elpd_df$model2 == "causal") |
      (elpd_df$model1 == "causal"  & elpd_df$model2 == "sharing")
    )
    if (length(sc_row) > 0) {
      r <- elpd_df[sc_row[1], ]
      dcol  <- intersect(c("delta_elpd","delta"),        names(r))[1]
      secol <- intersect(c("se_delta_elpd","se","se_delta"), names(r))[1]
      zcol  <- intersect(c("z","zscore"),                names(r))[1]
      if (!is.na(dcol))  delta_elpd_val <- as.numeric(r[[dcol]])
      if (!is.na(secol)) se_elpd_val    <- as.numeric(r[[secol]])
      if (!is.na(zcol) && is.na(z_elpd_val)) {
        z_elpd_val   <- as.numeric(r[[zcol]])
        p_causal_val <- if (is.finite(z_elpd_val)) pnorm(z_elpd_val) else NA_real_
      }
    }
  } else {
    # Fallback: try s$elpd (older CAUSE)
    elpd_df <- tryCatch(s[["elpd"]], error = function(e) NULL)
    if (!is.null(elpd_df) && is.data.frame(elpd_df)) {
      cat("Model comparison (s$elpd):\n"); print(elpd_df)
      last_row <- nrow(elpd_df)
      dcol  <- intersect(c("delta_elpd","delta"),            names(elpd_df))[1]
      secol <- intersect(c("se","se_elpd","se_delta"),       names(elpd_df))[1]
      zcol  <- intersect(c("z","z_elpd","zscore"),           names(elpd_df))[1]
      if (!is.na(dcol))  delta_elpd_val <- as.numeric(elpd_df[[dcol]][last_row])
      if (!is.na(secol)) se_elpd_val    <- as.numeric(elpd_df[[secol]][last_row])
      if (!is.na(zcol) && is.na(z_elpd_val)) {
        z_elpd_val   <- as.numeric(elpd_df[[zcol]][last_row])
        p_causal_val <- if (is.finite(z_elpd_val)) pnorm(z_elpd_val) else NA_real_
      }
    }
  }

  # Extract gamma (causal effect) from s$quants [[2]] = causal model
  # rows: [median, 2.5%, 97.5%]; cols: gamma/eta/q
  med_gamma <- NA_real_; lo_gamma <- NA_real_; hi_gamma <- NA_real_
  q <- tryCatch({
    qq <- s$quants
    if (is.list(qq) && length(qq) >= 2 && "gamma" %in% colnames(qq[[2]])) {
      list(med = qq[[2]][1, "gamma"], lo = qq[[2]][2, "gamma"], hi = qq[[2]][3, "gamma"])
    } else NULL
  }, error = function(e) NULL)

  if (is.null(q) && !is.null(res$causal)) {
    q <- tryCatch({
      g <- res$causal$post$gamma
      list(med = median(g), lo = quantile(g, 0.025), hi = quantile(g, 0.975))
    }, error = function(e) NULL)
  }
  if (!is.null(q)) { med_gamma <- q$med; lo_gamma <- q$lo; hi_gamma <- q$hi }

  cat("  z_elpd =", round(z_elpd_val, 3), "| p_causal =",
      formatC(p_causal_val, format="e", digits=2),
      "| gamma =", round(med_gamma, 3), "\n")
  data.table(
    direction    = direction,
    n_variants_p_below_threshold = res$n_candidates,
    n_variants_after_pruning     = res$n_pruned,
    clump_r2     = CLUMP_R2,
    delta_elpd   = delta_elpd_val,
    se_elpd      = se_elpd_val,
    z_elpd       = z_elpd_val,
    p_causal     = p_causal_val,
    gamma_median = med_gamma,
    gamma_lo95   = lo_gamma,
    gamma_hi95   = hi_gamma
  )
}

results_list <- list(
  parse_cause_result(cause_ad_scz, "AD->SCZ"),
  parse_cause_result(cause_scz_ad, "SCZ->AD")
)
results_df <- rbindlist(Filter(Negate(is.null), results_list), fill = TRUE)

if (nrow(results_df) > 0) {
  fwrite(results_df, file.path(res_dir, paste0("CAUSE_summary", TAG, ".tsv")), sep = "\t")
  cat("\n--- Summary ---\n")
  cat("Interpretation: z < -1.64 (p_causal < 0.05) supports causal model\n")
  cat("                z > 0 supports sharing (confounding) model\n")
  print(results_df[, .(direction, delta_elpd, z_elpd, p_causal, gamma_median)])
}

cat("\n=== [07] CAUSE done:", format(Sys.time()), "===\n")