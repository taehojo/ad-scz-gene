# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): M4 re-fit with AD/PD residual variances fixed (Heywood case)
# Manuscript: Sec 3.10; Table S12
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/m4_fixed_variance_results.tsv, m4_fixed_variance_fit.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
## Step 14e: GenomicSEM M4 refit with AD/PD residual variances fixed
##
## Model names: M4 here is M3 in Table S12, and M4-fixed is M3-fixed.
##
## Context (added 2026-08-06, internal co-author review):
## M4 ("F_psych =~ SCZ+MDD+ASD \n F_neuro =~ AD+PD \n F_psych~~F_neuro \n AD~~SCZ",
## from 14_multifactor_gsem.R / 14b_gsem_model_comparison.R) is a Heywood case in its
## original, unconstrained specification: AD's own residual variance is estimated
## negative (-52.5) and AD's loading onto F_neuro is not identified (7.25, SE about
## 123,000; saved by 14g) -- the model's standardized fit does not converge
## at all. The manuscript's originally-cited Wald test for the residual AD-SCZ
## covariance (est=0.0079, SE=0.0027, Z=2.93, P=0.0034) came only from the
## unstandardized fit, obtained with CFIcalc=FALSE specifically to sidestep the
## standardization failure (see 14b's own comments) -- a real instability, not a
## resolved caveat.
##
## Fix: fix AD's and PD's own residual variances to their values in M2 (2-factor, no
## AD-SCZ residual term), as an identification constraint. The values come from the
## same data. This refit converges cleanly (CFI=1.0, SRMR=0.019, chisq=3.05,
## df=5, no Heywood case), and the residual AD-SCZ covariance is smaller and less
## significant than in the unstable fit: est=0.0060, SE=0.0024, Z=2.50, P=0.012.
## This P=0.012 is the manuscript's operative statistic for this claim (Results
## Section 3.10, Table S12), not the original P=0.0034.
##
## R1 change (2026-12-24): the fit indices are now written to m4_fixed_variance_fit.tsv.
## Before, they were only printed. The estimates did not change.

suppressPackageStartupMessages({library(GenomicSEM)})
ROOT <- "C:/AD_Schizo"
source(file.path(ROOT, "config.R"))
RESULTS <- file.path(ROOT, "results", "genomic_sem")
TRAITS <- c(
  file.path(ROOT, "data", "processed", "AD_munged.sumstats.gz"),
  file.path(ROOT, "data", "processed", "SCZ_munged.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "MDD.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "Parkinson.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "ASD.sumstats.gz"))

ldsc_out <- ldsc(
  traits = TRAITS,
  sample.prev = c(N_AD_CASE, N_SCZ_CASE, 59851, 33674, 18381) / c(N_AD, N_SCZ, 173005, 482730, 46350),
  population.prev = c(K_AD, K_SCZ, 0.15, 0.004, 0.015),
  ld = file.path(ROOT, "reference", "eur_w_ld_chr"),
  wld = file.path(ROOT, "reference", "eur_w_ld_chr"),
  trait.names = c("AD", "SCZ", "MDD", "PD", "ASD"),
  ldsc.log = file.path(RESULTS, "5trait_ldsc_m4fixed"),
  stand = TRUE
)

# Reference model: well-identified 2-factor model, no AD-SCZ residual term
m2 <- usermodel(
  covstruc = ldsc_out,
  model = "F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro",
  CFIcalc = TRUE, std.lv = TRUE
)
ad_var <- as.numeric(m2$results[m2$results$lhs == "AD" & m2$results$rhs == "AD" & m2$results$op == "~~", "Unstand_Est"][1])
pd_var <- as.numeric(m2$results[m2$results$lhs == "PD" & m2$results$rhs == "PD" & m2$results$op == "~~", "Unstand_Est"][1])
cat("M2-identified AD~~AD:", ad_var, " PD~~PD:", pd_var, "\n\n")

# M4-fixed: 2-factor + AD-SCZ residual covariance, AD/PD residual variances anchored to M2
spec <- sprintf(
  "F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro\nAD ~~ SCZ\nAD ~~ %.6f*AD\nPD ~~ %.6f*PD",
  ad_var, pd_var
)
cat("=== M4-fixed spec ===\n", spec, "\n\n")

m4_fixed <- tryCatch(
  suppressWarnings(usermodel(covstruc = ldsc_out, model = spec, CFIcalc = TRUE, std.lv = TRUE)),
  error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); NULL }
)

if (!is.null(m4_fixed)) {
  cat("CONVERGED. CFI:", m4_fixed$modelfit$CFI, " SRMR:", m4_fixed$modelfit$SRMR,
      " chisq:", m4_fixed$modelfit$chisq, " df:", m4_fixed$modelfit$df, "\n\n")
  print(m4_fixed$results[, c("lhs", "op", "rhs", "Unstand_Est", "Unstand_SE",
                              "STD_Genotype", "STD_Genotype_SE", "p_value")])
  ad_scz <- m4_fixed$results[m4_fixed$results$lhs == "SCZ" & m4_fixed$results$rhs == "AD" & m4_fixed$results$op == "~~", ]
  est <- as.numeric(ad_scz$Unstand_Est[1]); se <- as.numeric(ad_scz$Unstand_SE[1])
  cat(sprintf("\n>>> Residual AD-SCZ covariance (M4-fixed): est=%.5f SE=%.5f Z=%.3f P=%.5f\n",
              est, se, est / se, 2 * pnorm(-abs(est / se))))
  saveRDS(m4_fixed, file.path(RESULTS, "m4_fixed_variance.rds"))
  write.table(m4_fixed$results, file.path(RESULTS, "m4_fixed_variance_results.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(m4_fixed$modelfit, file.path(RESULTS, "m4_fixed_variance_fit.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("\nSaved: results/genomic_sem/m4_fixed_variance_results.tsv, m4_fixed_variance_fit.tsv\n")
} else {
  cat("M4-fixed refit did not converge -- investigate before trusting any reported statistic.\n")
}
