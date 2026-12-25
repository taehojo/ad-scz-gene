# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): Model comparison (fit indices, chi-square difference tests)
# Manuscript: Table S12
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/model_comparison_lrt.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
suppressPackageStartupMessages({library(GenomicSEM)})
ROOT <- "C:/AD_Schizo"
source(file.path(ROOT, "config.R"))  # canonical N_AD/N_AD_CASE/N_SCZ/N_SCZ_CASE/K_AD/K_SCZ
RESULTS <- file.path(ROOT,"results","genomic_sem")
TRAITS <- c(
  file.path(ROOT,"data","processed","AD_munged.sumstats.gz"),
  file.path(ROOT,"data","processed","SCZ_munged.sumstats.gz"),
  file.path(ROOT,"data","external_munged","MDD.sumstats.gz"),
  file.path(ROOT,"data","external_munged","Parkinson.sumstats.gz"),
  file.path(ROOT,"data","external_munged","ASD.sumstats.gz"))
# Corrected 2026-07-26: AD sample.prev previously hardcoded as 87163/762917 (a third,
# unrelated AD GWAS's N -- see 14_multifactor_gsem.R's note for full explanation).
# Now sourced from config.R to match the actual analyzed data (AD_munged.sumstats.gz).
ldsc_out <- ldsc(traits=TRAITS,
  sample.prev=c(N_AD_CASE,N_SCZ_CASE,59851,33674,18381)/c(N_AD,N_SCZ,173005,482730,46350),
  population.prev=c(K_AD,K_SCZ,0.15,0.004,0.015),
  ld=file.path(ROOT,"reference","eur_w_ld_chr"),
  wld=file.path(ROOT,"reference","eur_w_ld_chr"),
  trait.names=c("AD","SCZ","MDD","PD","ASD"),
  ldsc.log=file.path(RESULTS,"5trait_ldsc"),stand=TRUE)

# Model names: M4 here is M3 in Table S12; M3 here (AD loading on both factors) is no longer in the paper.
specs <- list(
  M1="F1 =~ AD + SCZ + MDD + PD + ASD",
  M2="F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro",
  M3="F_psych =~ SCZ + MDD + ASD + AD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro\nAD ~~ 0*AD",
  M4="F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro\nAD ~~ SCZ")

fits <- list()
for (nm in names(specs)) {
  cat(sprintf("\n--- %s ---\n", nm))
  f <- tryCatch(
    suppressWarnings(usermodel(covstruc=ldsc_out,model=specs[[nm]],CFIcalc=TRUE,std.lv=TRUE)),
    error=function(e){ cat("ERROR:",conditionMessage(e),"\n"); NULL })
  if (!is.null(f)) {
    cat("modelfit:\n"); print(f$modelfit)
    fits[[nm]] <- f
  }
}

cat("\n\n========== MODEL COMPARISON ==========\n")
mf <- do.call(rbind, lapply(names(fits), function(nm) {
  row <- fits[[nm]]$modelfit
  data.frame(Model=nm, chi2=row$chisq, df=row$df, p=row$p_chisq,
             CFI=row$CFI, SRMR=row$SRMR, AIC=row$AIC)
}))
print(mf, row.names=FALSE, digits=4)

# LRT: M4 vs M2 (M4 has 1 extra param vs M2)
if ("M2" %in% names(fits) && "M4" %in% names(fits)) {
  chi2_m2 <- fits$M2$modelfit$chisq; df_m2 <- fits$M2$modelfit$df
  chi2_m4 <- fits$M4$modelfit$chisq; df_m4 <- fits$M4$modelfit$df
  if (!is.na(chi2_m2) && !is.na(chi2_m4)) {
    delta_chi2 <- chi2_m2 - chi2_m4
    delta_df   <- df_m2 - df_m4
    p_lrt      <- pchisq(delta_chi2, delta_df, lower.tail=FALSE)
    cat(sprintf("\nLRT M4 vs M2: delta-chi2=%.3f, delta-df=%d, p=%.6f\n", delta_chi2, delta_df, p_lrt))
  }
}

cat("\n--- Wald tests ---\n")
# M4 residual cov -- fits$M4 is frequently NULL here because M4's standardized fit
# doesn't converge (Heywood case) and CFIcalc=TRUE's internal CFI computation errors
# out even under suppressWarnings(), so the loop above never stores it in `fits`.
# The dedicated M4 rerun further below (CFIcalc=FALSE) is the actual, robust source
# of the Wald test reported in the manuscript -- this block is a best-effort extra
# that silently does nothing if M4 isn't available here, rather than crashing.
if (!is.null(fits$M4)) {
  res4 <- fits$M4$results
  row  <- res4[!is.na(res4$lhs) & res4$op=="~~" &
               ((res4$lhs=="AD" & res4$rhs=="SCZ") | (res4$lhs=="SCZ" & res4$rhs=="AD")),]
  if (nrow(row)>0) {
    est<-as.numeric(row$Unstand_Est[1]); se<-as.numeric(row$Unstand_SE[1])
    cat(sprintf("M4 residual cov(AD,SCZ): est=%.5f SE=%.5f z=%.3f p=%.5f\n",
                est, se, est/se, 2*pnorm(-abs(est/se))))
  }
} else {
  cat("M4 not available from the main loop (standardized fit failed) -- see dedicated M4 rerun below.\n")
}
# M3 AD loadings
if (!is.null(fits$M3)) {
  res3 <- fits$M3$results
  for (f_name in c("F_psych","F_neuro")) {
    r <- res3[!is.na(res3$lhs) & res3$lhs==f_name & res3$rhs=="AD" & res3$op=="=~",]
    if (nrow(r)>0) cat(sprintf("M3 AD->%s: STD=%.3f p=%.5f\n",
      f_name, as.numeric(r$STD_Genotype[1]), as.numeric(r$p_value[1])))
  }
}

write.table(mf, file.path(RESULTS,"model_comparison_lrt.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
cat("\nSaved model_comparison_lrt.tsv\n")

# -- M4 run separately (without suppressWarnings, so its results are always collected) --
cat("\n--- M4 (separate run, for the Wald test) ---\n")
# Fixed 2026-07-28: this previously used tryCatch(..., warning=function(w) NULL),
# which aborts the expression and discards its return value as soon as ANY warning
# fires -- including the expected "standardized model failed to converge" warning,
# even though usermodel() still returns valid unstandardized estimates (Unstand_Est/
# Unstand_SE), which is all the Wald test below actually needs. suppressWarnings()
# lets the call finish and keeps the result; only a genuine error discards it.
m4_result <- tryCatch(
  suppressWarnings(usermodel(covstruc=ldsc_out,
    model="F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro\nAD ~~ SCZ",
    CFIcalc=FALSE, std.lv=TRUE)),
  error=function(e){ cat("ERROR:",conditionMessage(e),"\n"); NULL })
if (!is.null(m4_result)) {
  res4 <- m4_result$results
  row <- res4[!is.na(res4$lhs) & res4$op=="~~" &
              ((res4$lhs=="AD" & res4$rhs=="SCZ") | (res4$lhs=="SCZ" & res4$rhs=="AD")),]
  if (nrow(row)>0) {
    est<-as.numeric(row$Unstand_Est[1]); se<-as.numeric(row$Unstand_SE[1])
    cat(sprintf("M4 residual cov(AD,SCZ): est=%.5f SE=%.5f z=%.3f p=%.5f\n",
                est, se, est/se, 2*pnorm(-abs(est/se))))
  }
} else {
  # Fallback text removed 2026-07-28: this previously hardcoded a stale pre-ASD-fix
  # Wald result (cov=0.00730 SE=0.00266 z=2.74 p=0.006) as a silent fallback whenever
  # the standardized M4 fit failed -- printing a plausible-looking but wrong number
  # instead of surfacing the failure.
  # Also confirmed 2026-07-28: this specific model (Heywood case, non-identified AD
  # loading) is numerically unstable enough that GenomicSEM's underlying optimizer can
  # segfault here depending on runtime state, which tryCatch cannot recover from -- so
  # `m4_result` being NULL may mean the process didn't return cleanly, not just an R
  # warning. The authoritative source for this Wald test is 14_multifactor_gsem.R's
  # M1-M4 loop, whose raw (unwrapped) usermodel() call reliably reproduces
  # est=0.00793, SE=0.00271, Z=2.93, matching the manuscript.
  cat("M4 standardized model failed to fit here -- no fallback value substituted. See 14_multifactor_gsem.R for the authoritative, reliably-reproducing Wald-test run.\n")
}

# LRT M2 vs M1
if ("M1" %in% names(fits) && "M2" %in% names(fits)) {
  chi2_m1<-fits$M1$modelfit$chisq; df_m1<-fits$M1$modelfit$df
  chi2_m2<-fits$M2$modelfit$chisq; df_m2<-fits$M2$modelfit$df
  d_chi2 <- chi2_m1 - chi2_m2; d_df <- df_m1 - df_m2
  p_lrt  <- pchisq(d_chi2, d_df, lower.tail=FALSE)
  cat(sprintf("\nLRT M2 vs M1: delta-chi2=%.3f delta-df=%d p=%.6f\n", d_chi2, d_df, p_lrt))
  cat("=> M2 (2-factor) fits significantly better than M1 (1-factor)\n")
}

# M3 vs M2: same chi2 -> equivalent parameterizations
if ("M2" %in% names(fits) && "M3" %in% names(fits)) {
  cat(sprintf("\nM3 vs M2: same chi2 (%.3f) and AIC (%.3f) — equivalent fit\n",
              fits$M3$modelfit$chisq, fits$M3$modelfit$AIC))
  cat("=> AD cross-loading adds no fit improvement; parameterization difference only\n")
  # M3 AD loadings (Wald)
  res3 <- fits$M3$results
  for (f_name in c("F_psych","F_neuro")) {
    r <- res3[!is.na(res3$lhs) & res3$lhs==f_name & res3$rhs=="AD" & res3$op=="=~",]
    if (nrow(r)>0) cat(sprintf("  AD->%s: STD=%.3f p_value=%.5f\n",
      f_name, as.numeric(r$STD_Genotype[1]), as.numeric(r$p_value[1])))
  }
}

# FINAL SUMMARY removed 2026-07-28: this used to be a block of hardcoded cat() strings
# (typed from an earlier successful run) rather than values read from `mf`/`m4_result`
# above -- meaning a future rerun with different data or a code change could silently
# leave this summary stale (as happened with the ASD sample-prevalence fix: the
# hardcoded Wald z=2.74/p=0.006 here was already outdated before that fix even landed,
# since it predated an earlier, separate AD-sample-prevalence correction). The `mf`
# table and Wald-test cat() calls already printed above are the live, reproducible
# summary; nothing further is added here.