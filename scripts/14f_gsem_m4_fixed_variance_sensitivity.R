# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): Sensitivity of the M4 residual covariance to the fixed values
# Manuscript: Table S12; Results Section 3.10
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/m4_fixed_variance_sensitivity.tsv
#               (LDSC log: results/genomic_sem/5trait_ldsc_m4sens_ldsc.log)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
## Step 14f: Sensitivity of the M4-fixed residual AD-SCZ covariance (14e) to the values
## at which the residual variances of AD and PD are fixed.
##
## Model names: M4 here is M3 in Table S12, and M4-fixed is M3-fixed.
##
## 14e resolves the Heywood case in M4 by fixing the residual variances of AD and PD to
## their estimates in M2. Those values are estimates with standard errors, so this script
## refits the model at seven settings of the two fixed values:
##   1. central        both at their M2 estimates (the fit reported in 14e)
##   2. both -1 SE     AD and PD each lowered by one standard error
##   3. both +1 SE     AD and PD each raised by one standard error
##   4. AD -1 SE, PD +1 SE
##   5. AD +1 SE, PD -1 SE
##   6. both x0.5
##   7. both x1.5
## That is the central fit plus six perturbations. There is no setting in which only one of
## the two values is changed.
##
## R1 change (2026-12-15): the seven fits are now written to
## results/genomic_sem/m4_fixed_variance_sensitivity.tsv. Before, they were only printed to
## the console, so the ranges quoted in the manuscript could not be traced to a file.
## R1 change (2026-12-24): the script was rerun, and chi-square, df and its P value were
## added as the last columns of the file.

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
  ldsc.log = file.path(RESULTS, "5trait_ldsc_m4sens"),
  stand = TRUE
)

m2 <- usermodel(covstruc = ldsc_out,
  model = "F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro",
  CFIcalc = TRUE, std.lv = TRUE)

ad_row <- m2$results[m2$results$lhs == "AD" & m2$results$rhs == "AD" & m2$results$op == "~~", ]
pd_row <- m2$results[m2$results$lhs == "PD" & m2$results$rhs == "PD" & m2$results$op == "~~", ]
ad_var <- as.numeric(ad_row$Unstand_Est[1]); ad_se <- as.numeric(ad_row$Unstand_SE[1])
pd_var <- as.numeric(pd_row$Unstand_Est[1]); pd_se <- as.numeric(pd_row$Unstand_SE[1])
cat(sprintf("M2 AD~~AD = %.6f (SE %.6f), PD~~PD = %.6f (SE %.6f)\n\n", ad_var, ad_se, pd_var, pd_se))

run_fixed <- function(ad_fix, pd_fix, label) {
  spec <- sprintf(
    "F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro\nAD ~~ SCZ\nAD ~~ %.6f*AD\nPD ~~ %.6f*PD",
    ad_fix, pd_fix)
  m <- tryCatch(
    suppressWarnings(usermodel(covstruc = ldsc_out, model = spec, CFIcalc = TRUE, std.lv = TRUE)),
    error = function(e) NULL)
  if (is.null(m)) {
    cat(sprintf("%-28s: FAILED TO CONVERGE\n", label))
    return(data.frame(setting = label, AD_fixed = ad_fix, PD_fixed = pd_fix, converged = FALSE,
                      est = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_,
                      CFI = NA_real_, SRMR = NA_real_,
                      chisq = NA_real_, df = NA_real_, p_chisq = NA_real_))
  }
  row <- m$results[m$results$lhs == "AD" & m$results$rhs == "SCZ" & m$results$op == "~~", ]
  if (nrow(row) == 0) row <- m$results[m$results$lhs == "SCZ" & m$results$rhs == "AD" & m$results$op == "~~", ]
  est <- as.numeric(row$Unstand_Est[1]); se <- as.numeric(row$Unstand_SE[1])
  z <- est / se; p <- 2 * pnorm(-abs(z))
  cat(sprintf("%-28s: AD_fix=%.5f PD_fix=%.5f -> est=%.5f SE=%.5f Z=%.3f P=%.5f  CFI=%.3f\n",
              label, ad_fix, pd_fix, est, se, z, p, m$modelfit$CFI))
  data.frame(setting = label, AD_fixed = ad_fix, PD_fixed = pd_fix, converged = TRUE,
             est = est, se = se, z = z, p = p,
             CFI = as.numeric(m$modelfit$CFI), SRMR = as.numeric(m$modelfit$SRMR),
             chisq = m$modelfit$chisq, df = m$modelfit$df, p_chisq = m$modelfit$p_chisq)
}

cat("=== Sensitivity of the AD-SCZ residual covariance test to the fixed values ===\n")
sens <- rbind(
  run_fixed(ad_var,          pd_var,          "Central (as reported)"),
  run_fixed(ad_var - ad_se,  pd_var - pd_se,  "Both -1 SE"),
  run_fixed(ad_var + ad_se,  pd_var + pd_se,  "Both +1 SE"),
  run_fixed(ad_var - ad_se,  pd_var + pd_se,  "AD-1SE, PD+1SE"),
  run_fixed(ad_var + ad_se,  pd_var - pd_se,  "AD+1SE, PD-1SE"),
  run_fixed(ad_var * 0.5,    pd_var * 0.5,    "Both x0.5"),
  run_fixed(ad_var * 1.5,    pd_var * 1.5,    "Both x1.5")
)
out_file <- file.path(RESULTS, "m4_fixed_variance_sensitivity.tsv")
write.table(sens, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
ok <- sens[sens$converged, ]
cat(sprintf("\nWritten: %s\n%d of %d fits converged; P range %.4f-%.4f; estimate range %.5f-%.5f\n",
            out_file, nrow(ok), nrow(sens), min(ok$p), max(ok$p), min(ok$est), max(ok$est)))
