# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 07 (Causal inference): MR Steiger directionality, leave-one-out, and AD -> SCZ without the Steiger filter
# Manuscript: Sec 2.5, 3.6; Table S7
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/mr/MR_steiger_loo_summary.tsv, MR_LOO_SCZ_to_AD.tsv, MR_instrument_flow.tsv,
#               MR_AD_to_SCZ_without_steiger_filter.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 08b_mr_sensitivity.R
# Follow-up to 08_mr.R: formal MR-Steiger directionality test + leave-one-out (LOO)
# sensitivity for the SCZ -> AD result, which is the headline significant finding
# but has Cochran Q=297.9 (P=2.2e-15) heterogeneity. Re-derives the exact same
# harmonized/Steiger-filtered instrument set 08_mr.R used, then asks:
#   1) Is the SCZ->AD direction itself well-supported (r2_exposure > r2_outcome,
#      tested formally, not just per-SNP filtered)?
#   2) Is the IVW significance (P=0.045) driven by one or a few SNPs?
# 2026-12-24: added the number of variants left after each step of the instrument selection (both
# directions), and the AD -> SCZ estimate with the instruments that the per-variant Steiger filter removes.

library(MendelianRandomization)
library(data.table)

source("C:/AD_Schizo/config.R")
res_dir <- file.path(RES_DIR, "mr")

cat("=== [08b] MR sensitivity start:", format(Sys.time()), "===\n")

ad  <- fread(AD_PREP_GZ)
scz <- fread(SCZ_PREP_GZ)
bim <- fread(paste0(MERGED_PLINK, ".bim"), col.names = c("CHR","SNP","CM","BP","A1","A2"))[, .(SNP,CHR,BP)]
scz_bp <- merge(scz, bim, by="SNP")

plink_clump <- function(dt, bfile, p_thresh = PVAL_GWAS, r2 = LD_CLUMP_R2, kb = LD_CLUMP_KB) {
  plink_bin <- Sys.which("plink")
  if (plink_bin == "") for (p in c(PLINK_BIN, "plink2")) if (file.exists(p)) { plink_bin <- p; break }
  if (plink_bin == "") return(NULL)
  tmp_in <- tempfile(fileext=".tsv"); tmp_out <- tempfile()
  fwrite(dt[, .(SNP, P)], tmp_in, sep="\t")
  system2(plink_bin, args=c("--bfile", bfile, "--clump", tmp_in,
    "--clump-snp-field","SNP","--clump-field","P",
    "--clump-p1", p_thresh, "--clump-r2", r2, "--clump-kb", kb,
    "--out", tmp_out, "--silent"), stdout=FALSE, stderr=FALSE)
  cf <- paste0(tmp_out, ".clumped")
  if (!file.exists(cf)) return(NULL)
  fread(cf)$SNP
}

scz_ivs <- plink_clump(scz_bp, MERGED_PLINK)
cat("SCZ instruments (clumped):", length(scz_ivs), "\n")

is_palindromic <- function(a1, a2) toupper(paste0(a1, a2)) %in% c("AT","TA","CG","GC")

exp_sub <- scz[SNP %in% scz_ivs]
out_sub <- ad[SNP %in% scz_ivs]
common <- intersect(exp_sub$SNP, out_sub$SNP)
exp_sub <- exp_sub[SNP %in% common][order(SNP)]
out_sub <- out_sub[SNP %in% common][order(SNP)]

palin <- is_palindromic(exp_sub$A1, exp_sub$A2)
exp_sub <- exp_sub[!palin]; out_sub <- out_sub[!palin]

a1e <- toupper(exp_sub$A1); a2e <- toupper(exp_sub$A2)
a1o <- toupper(out_sub$A1); a2o <- toupper(out_sub$A2)
same <- a1e==a1o & a2e==a2o; flip <- a1e==a2o & a2e==a1o; mismatch <- !same & !flip
exp_sub <- exp_sub[!mismatch]; out_sub <- out_sub[!mismatch]; flip <- flip[!mismatch]
out_sub[flip, BETA := -BETA]

# Steiger per-SNP filter (same as 08_mr.R) to match the published instrument set
r2_exp <- (exp_sub$BETA / exp_sub$SE)^2 / exp_sub$N
r2_out <- (out_sub$BETA / out_sub$SE)^2 / out_sub$N
keep <- r2_exp > r2_out
exp_sub_f <- exp_sub[keep]; out_sub_f <- out_sub[keep]
r2_exp_f <- r2_exp[keep]; r2_out_f <- r2_out[keep]
cat("Final harmonized + Steiger-filtered IVs:", nrow(exp_sub_f), "\n")

# ── 1) Formal MR-Steiger directionality test (Hemani et al 2017 approach) ─────
# Aggregate variance explained across instruments (sum of per-SNP r2, the
# standard MR-Steiger "total r2" approach), then a Fisher-z test for the
# difference between two INDEPENDENT correlations (exposure GWAS and outcome
# GWAS use non-overlapping samples here).
R2_exposure <- sum(r2_exp_f)
R2_outcome  <- sum(r2_out_f)
r_exp <- sqrt(min(R2_exposure, 0.999))
r_out <- sqrt(min(R2_outcome, 0.999))
n_exp <- median(exp_sub_f$N)
n_out <- median(out_sub_f$N)
z_exp <- atanh(r_exp); z_out <- atanh(r_out)
se_diff <- sqrt(1/(n_exp-3) + 1/(n_out-3))
steiger_z <- (z_exp - z_out) / se_diff
steiger_p <- 2*pnorm(-abs(steiger_z))
correct_direction <- R2_exposure > R2_outcome

cat("\n=== MR-Steiger directionality test (SCZ -> AD) ===\n")
cat(sprintf("R2_exposure(SCZ)=%.5f  R2_outcome(AD)=%.5f\n", R2_exposure, R2_outcome))
cat(sprintf("r_exp=%.4f r_out=%.4f  z=%.3f  p=%.3e\n", r_exp, r_out, steiger_z, steiger_p))
cat(sprintf("Correct direction (SCZ explains more variance in its own IVs than AD does): %s\n", correct_direction))

# ── 2) Leave-one-out sensitivity for IVW ───────────────────────────────────────
cat("\n=== Leave-one-out IVW sensitivity (SCZ -> AD) ===\n")
loo <- rbindlist(lapply(seq_len(nrow(exp_sub_f)), function(i) {
  e <- exp_sub_f[-i]; o <- out_sub_f[-i]
  mi <- mr_input(bx=e$BETA, bxse=e$SE, by=o$BETA, byse=o$SE, snps=e$SNP)
  fit <- tryCatch(mr_ivw(mi), error=function(err) NULL)
  if (is.null(fit)) return(NULL)
  data.table(excluded_snp=exp_sub_f$SNP[i], beta=fit@Estimate, se=fit@StdError,
             p=fit@Pvalue, Q=fit@Heter.Stat[1])
}))

full_mi <- mr_input(bx=exp_sub_f$BETA, bxse=exp_sub_f$SE, by=out_sub_f$BETA, byse=out_sub_f$SE, snps=exp_sub_f$SNP)
full_fit <- mr_ivw(full_mi)
cat(sprintf("Full IVW: beta=%.4f se=%.4f p=%.3e Q=%.1f (n=%d)\n",
            full_fit@Estimate, full_fit@StdError, full_fit@Pvalue, full_fit@Heter.Stat[1], nrow(exp_sub_f)))
cat(sprintf("LOO beta range: [%.4f, %.4f]  (full=%.4f)\n", min(loo$beta), max(loo$beta), full_fit@Estimate))
cat(sprintf("LOO p range: [%.3e, %.3e]\n", min(loo$p), max(loo$p)))
n_loo_nonsig <- sum(loo$p >= 0.05)
cat(sprintf("Number of single-SNP exclusions that flip IVW to P>=0.05: %d / %d\n", n_loo_nonsig, nrow(loo)))
cat("Top 5 most influential SNPs (largest |beta shift| from full estimate):\n")
loo[, beta_shift := abs(beta - full_fit@Estimate)]
print(loo[order(-beta_shift)][1:5])

fwrite(loo, file.path(res_dir, "MR_LOO_SCZ_to_AD.tsv"), sep="\t")
fwrite(data.table(test="MR-Steiger", R2_exposure=R2_exposure, R2_outcome=R2_outcome,
                   z=steiger_z, p=steiger_p, correct_direction=correct_direction,
                   full_ivw_beta=full_fit@Estimate, full_ivw_p=full_fit@Pvalue,
                   full_ivw_Q=full_fit@Heter.Stat[1], n_snps=nrow(exp_sub_f),
                   n_loo_flip_nonsig=n_loo_nonsig),
       file.path(res_dir, "MR_steiger_loo_summary.tsv"), sep="\t")
cat("\nSaved MR_LOO_SCZ_to_AD.tsv and MR_steiger_loo_summary.tsv\n")

# ── 3) Instrument flow, and AD -> SCZ without the per-variant Steiger filter ───
# Same steps and order as run_mr() in 08_mr.R and 08d_mr_revision_presso.R.
# The prepared SCZ GWAS (script 01) has no variants with imputation INFO < 0.8, so a variant can be absent from it
# although the released GWAS lists it.
instrument_steps <- function(ivs, exposure, outcome, label) {
  e <- exposure[SNP %in% ivs]; o <- outcome[SNP %in% ivs]
  both <- intersect(e$SNP, o$SNP)
  e <- e[SNP %in% both][order(SNP)]; o <- o[SNP %in% both][order(SNP)]
  pal <- is_palindromic(e$A1, e$A2)
  e <- e[!pal]; o <- o[!pal]
  a1e <- toupper(e$A1); a2e <- toupper(e$A2); a1o <- toupper(o$A1); a2o <- toupper(o$A2)
  same <- a1e==a1o & a2e==a2o; flip <- a1e==a2o & a2e==a1o; mismatch <- !same & !flip
  e <- e[!mismatch]; o <- o[!mismatch]; flip <- flip[!mismatch]
  o[flip, BETA := -BETA]
  keep <- (e$BETA / e$SE)^2 / e$N > (o$BETA / o$SE)^2 / o$N
  list(e = e, o = o, keep = keep,
       flow = data.table(direction = label, lead_snps = length(ivs), absent_from_prepared_outcome_gwas = length(ivs) - length(both),
                         strand_ambiguous = sum(pal), allele_mismatch = sum(mismatch), removed_by_steiger_filter = sum(!keep),
                         instruments = sum(keep), steiger_removed_snps = paste(e$SNP[!keep], collapse = ",")))
}
ad_ivs <- plink_clump(merge(ad, bim, by="SNP"), MERGED_PLINK)
s_scz <- instrument_steps(scz_ivs, scz, ad, "SCZ -> AD")
s_ad  <- instrument_steps(ad_ivs, ad, scz, "AD -> SCZ")
stopifnot(identical(s_scz$e$SNP[s_scz$keep], exp_sub_f$SNP))   # the instruments of sections 1 and 2
flow <- rbind(s_scz$flow, s_ad$flow)
cat("\n=== Instrument flow ===\n"); print(flow)

mi  <- mr_input(bx=s_ad$e$BETA, bxse=s_ad$e$SE, by=s_ad$o$BETA, byse=s_ad$o$SE, snps=s_ad$e$SNP)
ivw <- mr_ivw(mi); wm <- mr_median(mi, weighting="weighted"); egg <- mr_egger(mi)
nofilter <- rbindlist(list(
  data.table(method="IVW", beta=ivw@Estimate, se=ivw@StdError, p=ivw@Pvalue, n_snps=ivw@SNPs,
             mean_F=round(mean((s_ad$e$BETA / s_ad$e$SE)^2), 1), Q=ivw@Heter.Stat[1], Q_pval=ivw@Heter.Stat[2]),
  data.table(method="WeightedMedian", beta=wm@Estimate, se=wm@StdError, p=wm@Pvalue, n_snps=wm@SNPs),
  data.table(method="MR-Egger", beta=egg@Estimate, se=egg@StdError.Est, p=egg@Pvalue.Est, n_snps=egg@SNPs,
             intercept=egg@Intercept, intercept_se=egg@StdError.Int, intercept_p=egg@Pvalue.Int)), fill=TRUE)
nofilter[, direction := "AD -> SCZ, no Steiger filter"]
nofilter[, ci_lo := beta - 1.959964 * se]; nofilter[, ci_hi := beta + 1.959964 * se]
cat("\n=== AD -> SCZ with the instruments that the Steiger filter removes ===\n")
print(nofilter[, .(method, beta, ci_lo, ci_hi, p, n_snps)])
fwrite(flow, file.path(res_dir, "MR_instrument_flow.tsv"), sep="\t")
fwrite(nofilter, file.path(res_dir, "MR_AD_to_SCZ_without_steiger_filter.tsv"), sep="\t")
cat("\nSaved MR_instrument_flow.tsv and MR_AD_to_SCZ_without_steiger_filter.tsv\n")
cat("=== [08b] done:", format(Sys.time()), "===\n")
