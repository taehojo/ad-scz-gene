# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): Wald and likelihood-ratio tests of AD's loading in M1
# Manuscript: Sec 3.10; Table S12
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/ad_loading_lrt_summary.csv, m1_*.csv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
suppressPackageStartupMessages({library(GenomicSEM)})
ROOT <- "C:/AD_Schizo"
source(file.path(ROOT, "config.R"))  # canonical N_AD/N_AD_CASE/N_SCZ/N_SCZ_CASE/K_AD/K_SCZ
RESULTS <- file.path(ROOT,"results","genomic_sem")
OUT <- RESULTS  # results are written under results/genomic_sem/

TRAITS <- c(
  file.path(ROOT,"data","processed","AD_munged.sumstats.gz"),
  file.path(ROOT,"data","processed","SCZ_munged.sumstats.gz"),
  file.path(ROOT,"data","external_munged","MDD.sumstats.gz"),
  file.path(ROOT,"data","external_munged","Parkinson.sumstats.gz"),
  file.path(ROOT,"data","external_munged","ASD.sumstats.gz"))

cat("Running ldsc()...\n")
# Corrected 2026-07-26: AD sample.prev previously hardcoded as 87163/762917 (a third,
# unrelated AD GWAS's N) -- see 14_multifactor_gsem.R's note. Now sourced from config.R.
ldsc_out <- ldsc(traits=TRAITS,
  sample.prev=c(N_AD_CASE,N_SCZ_CASE,59851,33674,18381)/c(N_AD,N_SCZ,173005,482730,46350),
  population.prev=c(K_AD,K_SCZ,0.15,0.004,0.015),
  ld=file.path(ROOT,"reference","eur_w_ld_chr"),
  wld=file.path(ROOT,"reference","eur_w_ld_chr"),
  trait.names=c("AD","SCZ","MDD","PD","ASD"),
  ldsc.log=file.path(OUT,"5trait_ldsc_rerun"),stand=TRUE)
cat("ldsc() done.\n")

# M1: original single-factor model, AD loading free
m1_spec <- "F1 =~ AD + SCZ + MDD + PD + ASD"
cat("Fitting M1 (AD loading free)...\n")
m1 <- tryCatch(
  suppressWarnings(usermodel(covstruc=ldsc_out, model=m1_spec, CFIcalc=TRUE, std.lv=TRUE)),
  error=function(e){ cat("M1 ERROR:", conditionMessage(e), "\n"); NULL })

# M1_constrained: AD loading fixed to 0 (nested model, 1 fewer free parameter)
m1c_spec <- "F1 =~ 0*AD + SCZ + MDD + PD + ASD"
cat("Fitting M1_constrained (AD loading fixed to 0)...\n")
m1c <- tryCatch(
  suppressWarnings(usermodel(covstruc=ldsc_out, model=m1c_spec, CFIcalc=TRUE, std.lv=TRUE)),
  error=function(e){ cat("M1c ERROR:", conditionMessage(e), "\n"); NULL })

if (!is.null(m1) && !is.null(m1c)) {
  write.csv(m1$modelfit, file.path(OUT,"m1_modelfit.csv"), row.names=FALSE)
  write.csv(m1c$modelfit, file.path(OUT,"m1c_modelfit.csv"), row.names=FALSE)
  write.csv(m1$results, file.path(OUT,"m1_loadings.csv"), row.names=FALSE)
  write.csv(m1c$results, file.path(OUT,"m1c_loadings.csv"), row.names=FALSE)

  chi1 <- m1$modelfit$chisq
  df1  <- m1$modelfit$df
  chi1c <- m1c$modelfit$chisq
  df1c  <- m1c$modelfit$df

  delta_chi2 <- chi1c - chi1
  delta_df   <- df1c - df1
  lrt_p <- 1 - pchisq(delta_chi2, df=delta_df)

  lrt_summary <- data.frame(
    model="M1 vs M1_constrained (AD loading=0)",
    chi2_M1=chi1, df_M1=df1,
    chi2_M1c=chi1c, df_M1c=df1c,
    delta_chi2=delta_chi2, delta_df=delta_df, lrt_p=lrt_p
  )
  write.csv(lrt_summary, file.path(OUT,"ad_loading_lrt_summary.csv"), row.names=FALSE)
  cat("\n=== AD loading LRT ===\n")
  cat(sprintf("M1 chi2=%.4f df=%d\n", chi1, df1))
  cat(sprintf("M1_constrained (AD=0) chi2=%.4f df=%d\n", chi1c, df1c))
  cat(sprintf("Delta chi2=%.4f, delta df=%d, P=%.6g\n", delta_chi2, delta_df, lrt_p))
  cat("Done. Results written to ad_loading_lrt_summary.csv\n")
} else {
  cat("One or both models failed to fit — see errors above.\n")
}
