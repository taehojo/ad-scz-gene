# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): Independent re-fit verifying the reported fit indices
# Manuscript: Table S12
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/model_comparison_VERIFIED.tsv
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

cat("Running 5-trait LDSC (this takes a few minutes)...\n")
# Corrected 2026-07-26: AD sample.prev previously hardcoded as 87163/762917 (a third,
# unrelated AD GWAS's N) -- see 14_multifactor_gsem.R's note. Now sourced from config.R.
ldsc_out <- ldsc(traits=TRAITS,
  sample.prev=c(N_AD_CASE,N_SCZ_CASE,59851,33674,18381)/c(N_AD,N_SCZ,173005,482730,46350),
  population.prev=c(K_AD,K_SCZ,0.15,0.004,0.015),
  ld=file.path(ROOT,"reference","eur_w_ld_chr"),
  wld=file.path(ROOT,"reference","eur_w_ld_chr"),
  trait.names=c("AD","SCZ","MDD","PD","ASD"),
  ldsc.log=file.path(RESULTS,"5trait_ldsc_verify"), stand=TRUE)

cat("class(ldsc_out):", paste(class(ldsc_out), collapse=","), "\n")
cat("names(ldsc_out):", paste(names(ldsc_out), collapse=", "), "\n")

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
    usermodel(covstruc=ldsc_out, model=specs[[nm]], CFIcalc=TRUE, std.lv=TRUE),
    error=function(e){ cat("ERROR:", conditionMessage(e), "\n"); NULL })
  if (!is.null(f)) {
    cat("names(f):", paste(names(f), collapse=", "), "\n")
    cat("modelfit:\n")
    print(f$modelfit)
    fits[[nm]] <- f
  }
}

saveRDS(fits, file.path(RESULTS, "gsem_fits_verified.rds"))
saveRDS(ldsc_out, file.path(RESULTS, "ldsc_out_5trait_verified.rds"))

mf <- do.call(rbind, lapply(names(fits), function(nm) {
  row <- fits[[nm]]$modelfit
  data.frame(Model=nm, chi2=row$chisq, df=row$df, p=row$p_chisq,
             CFI=row$CFI, SRMR=row$SRMR, AIC=row$AIC)
}))
cat("\n\n===== VERIFIED MODEL COMPARISON =====\n")
print(mf, row.names=FALSE, digits=4)
write.table(mf, file.path(RESULTS,"model_comparison_VERIFIED.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

if (!is.null(fits$M2) && !is.null(fits$M1)) {
  d_chi2 <- fits$M1$modelfit$chisq - fits$M2$modelfit$chisq
  d_df   <- fits$M1$modelfit$df - fits$M2$modelfit$df
  p_lrt  <- pchisq(d_chi2, d_df, lower.tail=FALSE)
  cat(sprintf("\nLRT M2 vs M1: delta-chi2=%.4f delta-df=%d p=%.6f\n", d_chi2, d_df, p_lrt))
}
if (!is.null(fits$M2)) {
  m2_corr <- fits$M2$results[fits$M2$results$op == "~~" & fits$M2$results$lhs != fits$M2$results$rhs, ]
  cat("M2 factor correlation F_psych~~F_neuro:", round(as.numeric(m2_corr$STD_Genotype[1]), 4),
      " p=", m2_corr$p_value[1], "\n")
}
if (!is.null(fits$M3)) {
  res3 <- fits$M3$results
  for (f_name in c("F_psych","F_neuro")) {
    r <- res3[!is.na(res3$lhs) & res3$lhs==f_name & res3$rhs=="AD" & res3$op=="=~",]
    if (nrow(r)>0) cat(sprintf("M3 AD->%s: STD=%.4f p=%.5g\n", f_name, as.numeric(r$STD_Genotype[1]), as.numeric(r$p_value[1])))
  }
}
if (!is.null(fits$M4)) {
  res4 <- fits$M4$results
  row <- res4[!is.na(res4$lhs) & res4$lhs=="AD" & res4$rhs=="SCZ" & res4$op=="~~",]
  if (nrow(row)>0) {
    est<-as.numeric(row$Unstand_Est[1]); se<-as.numeric(row$Unstand_SE[1])
    cat(sprintf("M4 residual cov(AD,SCZ): est=%.5f SE=%.5f z=%.3f p=%.5f\n", est, se, est/se, 2*pnorm(-abs(est/se))))
  }
  cat("M4 full results:\n")
  print(res4[, c("lhs","op","rhs","Unstand_Est","Unstand_SE","STD_Genotype","p_value")])
}
