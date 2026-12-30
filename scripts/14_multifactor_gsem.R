# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): Five-trait (AD, SCZ, MDD, PD, ASD) LDSC covariance and models M1-M4
# Manuscript: Sec 2.9, 3.10; Table S12
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/multifactor_gsem_*
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
## Step 14: Multi-factor GenomicSEM (5 traits: AD, SCZ, MDD, PD, ASD)
## Goal: Test whether AD-SCZ genetic overlap reflects a shared psychiatric factor,
## a shared neurodegenerative factor, or an AD-SCZ-specific connection.
##
## Methods:
##   Model 1 (baseline): 1 common factor
##   Model 2 (2-factor correlated): F_psychiatric (SCZ,MDD,ASD) + F_neuro (AD,PD)
##   Model 3 (2-factor, AD cross-loading): F_psychiatric (SCZ,MDD,ASD) + F_neuro (AD,PD)
##              with AD loading on both factors to test AD-psychiatric connection
##   Model 4 (2-factor plus a residual AD-SCZ covariance)
##
## Model names: M4 here is M3 in Table S12. M3 here (AD loading on both factors) is equivalent
## to M2 by construction and is no longer in the paper. The estimates and fit indices of
## Table S12 are saved by 14g_gsem_save_all_fits.R.

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(lavaan)
})

ROOT    <- "C:/AD_Schizo"
source(file.path(ROOT, "config.R"))  # canonical N_AD/N_AD_CASE/N_SCZ/N_SCZ_CASE/K_AD/K_SCZ
RESULTS <- file.path(ROOT, "results", "genomic_sem")
dir.create(RESULTS, showWarnings = FALSE, recursive = TRUE)

LDSC_LOG <- file.path(RESULTS, "5trait_rg.log")
LD_REF   <- file.path(ROOT, "reference", "eur_w_ld_chr")
TRAITS   <- c(
  file.path(ROOT, "data", "processed",   "AD_munged.sumstats.gz"),
  file.path(ROOT, "data", "processed",   "SCZ_munged.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "MDD.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "Parkinson.sumstats.gz"),
  file.path(ROOT, "data", "external_munged", "ASD.sumstats.gz")
)
TRAIT_NAMES <- c("AD", "SCZ", "MDD", "PD", "ASD")

# Sample sizes, cases and population prevalences for the liability-scale conversion
#   AD, SCZ  config.R
#   MDD      Wray et al. 2018 without 23andMe: N=173,005 (59,851 cases)
#   PD       Nalls et al. 2019 without 23andMe (GCST009325): N=482,730 (15,056 diagnosed and
#            18,618 UK Biobank by-proxy cases, together 33,674; 449,056 controls)
#   ASD      Grove et al. 2019: N=46,350 (18,381 cases, 27,969 controls)
N_TOTAL <- c(N_AD,      N_SCZ,      173005, 482730, 46350)
N_CASE  <- c(N_AD_CASE, N_SCZ_CASE, 59851,  33674,  18381)
PREV_POP  <- c(K_AD,    K_SCZ,      0.15,  0.004, 0.015)  # population prevalence

# ── Step 1: read LDSC output ────────────────────────────────────────────────
cat("Reading LDSC results from", LDSC_LOG, "\n")

ldsc_out <- tryCatch({
  ldsc(
    traits     = TRAITS,
    sample.prev= N_CASE / N_TOTAL,
    population.prev = PREV_POP,
    ld         = LD_REF,
    wld        = LD_REF,
    trait.names = TRAIT_NAMES,
    ldsc.log   = file.path(RESULTS, "5trait_ldsc"),
    stand      = TRUE
  )
}, error = function(e) {
  cat("ERROR in ldsc():", conditionMessage(e), "\n")
  stop(e)
})

S <- ldsc_out$S
V <- ldsc_out$V

cat("\n=== Genetic Covariance Matrix S (standardized) ===\n")
print(round(S, 4))

# ── Step 2: Model 1 — Single Common Factor ───────────────────────────────────
cat("\n\n=== MODEL 1: Single common factor ===\n")
m1_spec <- "
  F1 =~ AD + SCZ + MDD + PD + ASD
"
m1 <- usermodel(
  covstruc = ldsc_out,
  model    = m1_spec,
  CFIcalc  = TRUE,
  std.lv   = TRUE
)
cat("CFI:", m1$modelfit$CFI, "  SRMR:", m1$modelfit$SRMR, "\n")
print(m1$results[, c("lhs","op","rhs","Unstand_Est","Unstand_SE","STD_Genotype","p_value")])

# ── Step 3: Model 2 — Two correlated factors (psychiatric vs neurodegenerative) ──
cat("\n\n=== MODEL 2: Two correlated factors (psychiatric vs neurodegenerative) ===\n")
m2_spec <- "
  F_psych =~ SCZ + MDD + ASD
  F_neuro =~ AD + PD
  F_psych ~~ F_neuro
"
m2 <- tryCatch(usermodel(
  covstruc = ldsc_out,
  model    = m2_spec,
  CFIcalc  = TRUE,
  std.lv   = TRUE
), error = function(e) { cat("M2 error:", conditionMessage(e), "\n"); NULL })

if (!is.null(m2)) {
  cat("CFI:", m2$modelfit$CFI, "  SRMR:", m2$modelfit$SRMR, "\n")
  print(m2$results[, c("lhs","op","rhs","Unstand_Est","Unstand_SE","STD_Genotype","p_value")])
  m2_corr <- m2$results[m2$results$op == "~~" & m2$results$lhs != m2$results$rhs, ]
  cat("Factor correlation (F_psych ~~ F_neuro):", round(as.numeric(m2_corr$STD_Genotype[1]), 4), "\n")
}

# ── Step 4: Model 3 — AD cross-loads on both factors ─────────────────────────
cat("\n\n=== MODEL 3: AD cross-loads on both factors ===\n")
m3_spec <- "
  F_psych =~ SCZ + MDD + ASD + AD
  F_neuro =~ AD + PD
  F_psych ~~ F_neuro
  AD ~~ 0*AD
"
m3 <- tryCatch(usermodel(
  covstruc = ldsc_out,
  model    = m3_spec,
  CFIcalc  = TRUE,
  std.lv   = TRUE
), error = function(e) { cat("M3 error:", conditionMessage(e), "\n"); NULL })

if (!is.null(m3)) {
  cat("CFI:", m3$modelfit$CFI, "  SRMR:", m3$modelfit$SRMR, "\n")
  print(m3$results[, c("lhs","op","rhs","Unstand_Est","Unstand_SE","STD_Genotype","p_value")])
}

# ── Step 5: Model 4 — Residual AD-SCZ covariance after 2-factor ─────────────
cat("\n\n=== MODEL 4: 2-factor + AD-SCZ residual covariance ===\n")
m4_spec <- "
  F_psych =~ SCZ + MDD + ASD
  F_neuro =~ AD + PD
  F_psych ~~ F_neuro
  AD ~~ SCZ
"
m4 <- tryCatch(usermodel(
  covstruc = ldsc_out,
  model    = m4_spec,
  CFIcalc  = TRUE,
  std.lv   = TRUE
), error = function(e) { cat("M4 error:", conditionMessage(e), "\n"); NULL })

if (!is.null(m4)) {
  cat("CFI:", m4$modelfit$CFI, "  SRMR:", m4$modelfit$SRMR, "\n")
  ad_scz <- m4$results[m4$results$lhs=="AD" & m4$results$rhs=="SCZ", ]
  cat("Residual AD-SCZ cov:", round(as.numeric(ad_scz$STD_Genotype[1]), 4),
      " p=", format(as.numeric(ad_scz$p_value[1]), digits=3), "\n")
  print(m4$results[, c("lhs","op","rhs","Unstand_Est","Unstand_SE","STD_Genotype","p_value")])
}

# ── Step 6: Save results ─────────────────────────────────────────────────────
results_list <- list(
  S_matrix = S,
  V_matrix = V,
  model1   = if (exists("m1") && !is.null(m1)) m1$results else NULL,
  model2   = if (exists("m2") && !is.null(m2)) m2$results else NULL,
  model3   = if (exists("m3") && !is.null(m3)) m3$results else NULL,
  model4   = if (exists("m4") && !is.null(m4)) m4$results else NULL,
  fit_indices = data.frame(
    model = c("M1_1factor", "M2_2factor", "M3_AD_crossload", "M4_2factor_AD-SCZ_residual"),
    CFI   = c(if (!is.null(m1)) m1$modelfit$CFI  else NA,
              if (!is.null(m2)) m2$modelfit$CFI  else NA,
              if (!is.null(m3)) m3$modelfit$CFI  else NA,
              if (!is.null(m4)) m4$modelfit$CFI  else NA),
    SRMR  = c(if (!is.null(m1)) m1$modelfit$SRMR else NA,
              if (!is.null(m2)) m2$modelfit$SRMR else NA,
              if (!is.null(m3)) m3$modelfit$SRMR else NA,
              if (!is.null(m4)) m4$modelfit$SRMR else NA)
  )
)

saveRDS(results_list, file.path(RESULTS, "multifactor_gsem_results.rds"))
write.table(results_list$fit_indices,
            file.path(RESULTS, "multifactor_gsem_fit.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)

if (!is.null(m2)) {
  write.table(m2$results,
              file.path(RESULTS, "multifactor_gsem_m2_loadings.tsv"),
              sep="\t", row.names=FALSE, quote=FALSE)
}

cat("\n=== FIT INDICES SUMMARY ===\n")
print(results_list$fit_indices)
cat("\nSaved to:", file.path(RESULTS, "multifactor_gsem_results.rds"), "\n")
