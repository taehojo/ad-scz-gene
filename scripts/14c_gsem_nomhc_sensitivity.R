# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 14 (Multi-trait GenomicSEM): GenomicSEM with the MHC region excluded
# Manuscript: additional check, not reported in the manuscript
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/genomic_sem/model_comparison_lrt_noMHC.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 14c_gsem_nomhc_sensitivity.R
# MHC-exclusion sensitivity check for the 5-trait GenomicSEM common-factor
# model (Step 14b: AD/SCZ/MDD/PD/ASD, M1 1-factor vs M2 2-factor).
#
# 2026-06-22: items 02b/03b already confirmed LDSC rg and S-LDSC functional
# enrichment are robust to MHC exclusion -- but GenomicSEM fits a structural
# covariance model (CFI/SRMR/factor loadings), a categorically different
# statistic that wasn't covered by either check. This closes that gap.
#
# Reuses the existing AD/SCZ noMHC sumstats from 02b_ldsc_rg_sensitivity.sh
# (same chr6:25-35Mb boundary) and builds matching noMHC versions for
# MDD/Parkinson/ASD using the identical MHC SNP list (derived from
# eur_w_ld_chr's own chr6 LD score file, same source 02b used).
suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
})

ROOT     <- "C:/AD_Schizo"
source(file.path(ROOT, "config.R"))  # canonical N_AD/N_AD_CASE/N_SCZ/N_SCZ_CASE/K_AD/K_SCZ
REF_DIR  <- file.path(ROOT, "reference")
PROC_DIR <- file.path(ROOT, "data", "processed")
EXT_DIR  <- file.path(ROOT, "data", "external_munged")
RESULTS  <- file.path(ROOT, "results", "genomic_sem")
dir.create(RESULTS, showWarnings = FALSE, recursive = TRUE)

MHC_CHR <- 6L; MHC_START <- 25000000L; MHC_END <- 35000000L

# ── 1. MHC SNP list (same boundaries as 02b/03b, from eur_w_ld_chr) ─────────────
mhc_snplist_path <- file.path(REF_DIR, "_mhc_snplist_chr6_25-35Mb.txt")
if (!file.exists(mhc_snplist_path)) {
  ld6 <- fread(file.path(REF_DIR, "eur_w_ld_chr", "6.l2.ldscore.gz"))
  mhc_snps <- ld6[BP >= MHC_START & BP <= MHC_END, SNP]
  writeLines(mhc_snps, mhc_snplist_path)
}
mhc_snps <- readLines(mhc_snplist_path)
cat(sprintf("MHC SNP list (chr6:%d-%d): %d SNPs\n", MHC_START, MHC_END, length(mhc_snps)))

# ── 2. Prepare MHC-excluded sumstats (AD/SCZ reuse the 02b cache; MDD/PD/ASD are new) ──
make_nomhc <- function(src, dst) {
  if (file.exists(dst)) {
    cat(sprintf("  %s -> cache exists, skipping\n", basename(dst)))
    return(invisible(NULL))
  }
  dt <- fread(src)
  n0 <- nrow(dt)
  dt <- dt[!(SNP %in% mhc_snps)]
  fwrite(dt, dst, sep = "\t", compress = "gzip")
  cat(sprintf("  %s: %d -> %d SNPs (removed %d)\n", basename(src), n0, nrow(dt), n0 - nrow(dt)))
}

cat("\n[1/3] Preparing MHC-excluded sumstats\n")
ad_nomhc  <- file.path(PROC_DIR, "AD_munged_noMHC.sumstats.gz")
scz_nomhc <- file.path(PROC_DIR, "SCZ_munged_noMHC.sumstats.gz")
if (!file.exists(ad_nomhc) || !file.exists(scz_nomhc))
  stop("AD/SCZ noMHC sumstats not found -- run scripts/02b_ldsc_rg_sensitivity.sh first.")
cat("  AD/SCZ: reusing the 02b cache\n")

mdd_nomhc <- file.path(EXT_DIR, "MDD_noMHC.sumstats.gz")
pd_nomhc  <- file.path(EXT_DIR, "Parkinson_noMHC.sumstats.gz")
asd_nomhc <- file.path(EXT_DIR, "ASD_noMHC.sumstats.gz")
make_nomhc(file.path(EXT_DIR, "MDD.sumstats.gz"),        mdd_nomhc)
make_nomhc(file.path(EXT_DIR, "Parkinson.sumstats.gz"),  pd_nomhc)
make_nomhc(file.path(EXT_DIR, "ASD.sumstats.gz"),        asd_nomhc)

traits_nomhc <- c(ad_nomhc, scz_nomhc, mdd_nomhc, pd_nomhc, asd_nomhc)

# ── 3. Re-run GenomicSEM ldsc() + usermodel() (MHC excluded) ────────────────────
cat("\n[2/3] GenomicSEM ldsc() (MHC excluded, 5 traits)...\n")
ldsc_out_nomhc <- ldsc(
  traits          = traits_nomhc,
  # Corrected 2026-07-26: AD sample.prev previously hardcoded as 87163/762917 (a third,
  # unrelated AD GWAS's N) -- see 14_multifactor_gsem.R's note. Now sourced from config.R.
  sample.prev     = c(N_AD_CASE,N_SCZ_CASE,59851,33674,18381)/c(N_AD,N_SCZ,173005,482730,46350),
  population.prev = c(K_AD,K_SCZ,0.15,0.004,0.015),
  ld              = file.path(REF_DIR, "eur_w_ld_chr"),
  wld             = file.path(REF_DIR, "eur_w_ld_chr"),
  trait.names     = c("AD","SCZ","MDD","PD","ASD"),
  ldsc.log        = file.path(RESULTS, "5trait_ldsc_noMHC"),
  stand           = TRUE
)

cat("\n[3/3] usermodel(): M1 (1-factor), M2 (2-factor) -- MHC excluded\n")
specs <- list(
  M1 = "F1 =~ AD + SCZ + MDD + PD + ASD",
  M2 = "F_psych =~ SCZ + MDD + ASD\nF_neuro =~ AD + PD\nF_psych ~~ F_neuro"
)
fits <- list()
for (nm in names(specs)) {
  cat(sprintf("\n--- %s (MHC excluded) ---\n", nm))
  f <- tryCatch(
    suppressWarnings(usermodel(covstruc = ldsc_out_nomhc, model = specs[[nm]],
                                CFIcalc = TRUE, std.lv = TRUE)),
    error = function(e) { cat("ERROR:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(f)) { cat("modelfit:\n"); print(f$modelfit); fits[[nm]] <- f }
}

cat("\n========== Comparison: full data (MHC included, values reported in the paper) vs MHC excluded ==========\n")
cat("M1 full:          CFI=0.9567 SRMR=0.0599\n")
if (!is.null(fits$M1))
  cat(sprintf("M1 MHC excluded: CFI=%.4f SRMR=%.4f\n", fits$M1$modelfit$CFI, fits$M1$modelfit$SRMR))
cat("M2 full:          CFI=0.9857 SRMR=0.0274  [BEST]\n")
if (!is.null(fits$M2))
  cat(sprintf("M2 MHC excluded: CFI=%.4f SRMR=%.4f\n", fits$M2$modelfit$CFI, fits$M2$modelfit$SRMR))

if (!is.null(fits$M2)) {
  res2 <- fits$M2$results
  r <- res2[!is.na(res2$lhs) & res2$lhs == "F_neuro" & res2$rhs == "AD" & res2$op == "=~", ]
  if (nrow(r) > 0)
    cat(sprintf("\nM2 MHC-excluded AD->F_neuro loading: STD=%.3f p=%.5f (compare with the full-data value in the result file)\n",
                as.numeric(r$STD_Genotype[1]), as.numeric(r$p_value[1])))
}

mf_nomhc <- do.call(rbind, lapply(names(fits), function(nm) {
  row <- fits[[nm]]$modelfit
  data.frame(Model = nm, chi2 = row$chisq, df = row$df, p = row$p_chisq,
             CFI = row$CFI, SRMR = row$SRMR, AIC = row$AIC)
}))
write.table(mf_nomhc, file.path(RESULTS, "model_comparison_lrt_noMHC.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("\nSaved: %s\n", file.path(RESULTS, "model_comparison_lrt_noMHC.tsv")))
cat("\n=== [14c] done ===\n")
