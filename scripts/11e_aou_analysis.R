#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): Same-trait and cross-trait PRS prediction; age/sex strata; deciles
# Manuscript: Sec 3.12; Table S14
# Run on: All of Us Researcher Workbench
# Main outputs: cross_prediction_main.tsv, sensitivity_{age,sex}.tsv, prs_decile_analysis.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 11e_aou_analysis.R
# AD-SCZ cross-trait PRS prediction: statistics + plots
# Run on: AoU Researcher Workbench (NOT Windows local)
#
# Prerequisites: 11b-11d done (phenotype_aou.tsv and prs_scores_aou.tsv exist)
# Run: Rscript 11e_aou_analysis.R

# data.table/ggplot2 are almost always present, but pROC/patchwork may be missing because
# the AoU Workbench environment has been rebuilt from scratch before -- install them automatically.
for (pkg in c("data.table", "ggplot2", "pROC", "patchwork")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("%s not installed -- trying to install...\n", pkg))
    install.packages(pkg, repos = "https://cran.r-project.org", quiet = TRUE)
    if (!requireNamespace(pkg, quietly = TRUE))
      stop(sprintf("Installing %s failed. Run install.packages(\"%s\") manually and check the log.", pkg, pkg))
  }
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(pROC)
  library(patchwork)
})

WORKSPACE_BUCKET <- Sys.getenv("WORKSPACE_BUCKET")
if (WORKSPACE_BUCKET == "")
  stop("The WORKSPACE_BUCKET environment variable is not set.")

# config_aou.R: K_AD, K_SCZ, K_S_AD, K_S_SCZ, P_BONF, WORK_DIR, OUT_DIR
config_local <- "/home/jupyter/config_aou.R"
if (!file.exists(config_local))
  system2("gsutil", c("cp",
    paste0(WORKSPACE_BUCKET, "/scripts/config_aou.R"), config_local))
source(config_local)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=== [11e] cross-trait prediction start:", format(Sys.time()), "===\n")
cat(sprintf("  K_AD=%.3f, K_SCZ=%.3f, K_S_AD=%.4f, K_S_SCZ=%.4f\n",
            K_AD, K_SCZ, K_S_AD, K_S_SCZ))
cat(sprintf("  Bonferroni P < %.4f (n=%d models)\n", P_BONF, N_MAIN_MODELS))

# ── 1. Load data ────────────────────────────────────────────────────────────────
for (fn in c("phenotype_aou.tsv", "prs_scores_aou.tsv")) {
  local_f <- file.path(WORK_DIR, fn)
  if (!file.exists(local_f))
    system2("gsutil", c("cp",
      paste0(WORKSPACE_BUCKET, "/prs/", fn), WORK_DIR))
}

pheno <- fread(file.path(WORK_DIR, "phenotype_aou.tsv"))
prs   <- fread(file.path(WORK_DIR, "prs_scores_aou.tsv"))

# PRS-method check: prs_scores_aou.tsv carries a 'method' column written by the 11d
# script that produced it; the canonical method is 11d_aou_ldpred2.R
# (CANONICAL_PRS_METHOD in config_aou.R).
if ("method" %in% names(prs)) {
  used_method <- prs$method[1]
  if (used_method != CANONICAL_PRS_METHOD) {
    cat(sprintf("\nWARNING: prs_scores_aou.tsv was produced by a non-canonical method ('%s'); expected: '%s'\n",
                used_method, CANONICAL_PRS_METHOD))
    cat("    These are not the canonical results reported in the paper. Re-run 11d_aou_ldpred2.R.\n\n")
  } else {
    cat(sprintf("PRS method check: '%s' (canonical) OK\n", used_method))
  }
} else {
  cat("WARNING: prs_scores_aou.tsv has no method column (produced before 2026-06-22) -- provenance unverified, continuing\n")
}

# drop duplicate PRS IIDs (can arise when chunks are appended)
dup_n <- nrow(prs) - prs[, uniqueN(IID)]
cat(sprintf("PRS file: %d rows, %d unique IIDs, %d duplicate rows\n",
            nrow(prs), prs[, uniqueN(IID)], dup_n))
if (dup_n > 0) {
  warning(sprintf("%d duplicate IIDs in the PRS file -> keeping the first row", dup_n))
  prs <- unique(prs, by = "IID")
}

dat <- merge(pheno, prs, by.x = "person_id", by.y = "IID")
cat(sprintf("Before merge: pheno %d rows, prs %d rows\n", nrow(pheno), nrow(prs)))
cat(sprintf("AD cases (phenotype): %d, SCZ cases (phenotype): %d\n",
            sum(pheno$AD == 1L, na.rm=TRUE), sum(pheno$SCZ == 1L, na.rm=TRUE)))
cat(sprintf("Merged data: %d participants\n", nrow(dat)))

dat[, AD_PRS_z  := as.numeric(scale(AD_PRS))]
dat[, SCZ_PRS_z := as.numeric(scale(SCZ_PRS))]

# detect PC columns automatically (N_PCS: config_aou.R)
pc_cols <- intersect(paste0("pc", 1:N_PCS), names(dat))
# PC standardisation: the raw PCs in ancestry_preds.tsv differ greatly in scale
# (PC1 has far larger variance than PC10). Scaling them to unit variance, like PRS_z,
# makes coefficients comparable and avoids numerical instability in likelihood-based
# models such as Cox (the cause of the HR~1e-26/1e19 artefact first seen in 11g).
for (pc in pc_cols) dat[, (pc) := as.numeric(scale(get(pc)))]
pc_formula <- if (length(pc_cols) > 0) {
  paste("+", paste(pc_cols, collapse = " + "))
} else {
  warning("No PC columns -- excluded from the covariates"); ""
}

# ── 2. Liability-scale R² (Lee et al. 2012) ──────────────────────────────────
liability_r2 <- function(r2_obs, K_pop, K_samp) {
  z   <- dnorm(qnorm(K_pop))
  num <- r2_obs * K_pop^2 * (1 - K_pop)^2
  den <- K_samp * (1 - K_samp) * z^2
  num / den
}

# ── 3. Cross-trait prediction function ──────────────────────────────────────────
run_crosspred <- function(data, prs_col, outcome_col, K_pop, K_samp, label,
                          excl_comorbid = TRUE, excl_other = TRUE) {
  d <- copy(data)
  if (excl_comorbid) d <- d[comorbid_AD_SCZ == 0]
  if (excl_other) {
    excl_col <- if (grepl("^AD", outcome_col)) "exclude_AD_ctrl" else "exclude_SCZ_ctrl"
    # exclusions apply to controls only (cases are kept regardless of co-occurring diagnoses)
    if (excl_col %in% names(d))
      d <- d[get(outcome_col) == 1L | get(excl_col) == 0L]
  }

  needed <- intersect(c(prs_col, outcome_col, "sex_male", "age_current", pc_cols), names(d))
  d <- d[complete.cases(d[, ..needed])]

  n_case <- sum(d[[outcome_col]] == 1L, na.rm = TRUE)
  n_ctrl <- sum(d[[outcome_col]] == 0L, na.rm = TRUE)
  if (n_case < MIN_CROSS_PRED_CASE || n_ctrl < MIN_CROSS_PRED_CASE) {
    warning(label, sprintf(": fewer than %d cases or controls, skipping", MIN_CROSS_PRED_CASE))
    return(NULL)
  }

  base_cov  <- "sex_male + age_current"
  fmla_null <- as.formula(paste(outcome_col, "~", base_cov, pc_formula))
  fmla_full <- as.formula(paste(outcome_col, "~", base_cov, pc_formula, "+", prs_col))

  fit_null <- glm(fmla_null, data = d, family = binomial)
  fit_full <- glm(fmla_full, data = d, family = binomial)

  cf    <- coef(summary(fit_full))
  beta  <- cf[prs_col, "Estimate"]
  se    <- cf[prs_col, "Std. Error"]
  pval  <- cf[prs_col, "Pr(>|z|)"]
  OR    <- exp(beta); OR_lo <- exp(beta - 1.96*se); OR_hi <- exp(beta + 1.96*se)

  # Nagelkerke R²
  ll0   <- as.numeric(logLik(fit_null))
  ll1   <- as.numeric(logLik(fit_full))
  n     <- nrow(d)
  r2_cs <- 1 - exp(2 * (ll0 - ll1) / n)
  r2_nk <- r2_cs / (1 - exp(2 * ll0 / n))
  r2_liab <- liability_r2(r2_nk, K_pop, K_samp)

  pred  <- predict(fit_full, type = "response")
  auc_v <- tryCatch(as.numeric(pROC::auc(d[[outcome_col]], pred, quiet=TRUE)),
                    error = function(e) NA_real_)

  cat(sprintf("\n  [%s]\n    cases=%d, controls=%d\n    OR=%.3f (%.3f–%.3f), P=%.2e\n    Nagelkerke R²=%.4f, Liability R²=%.4f, AUC=%.3f\n",
              label, n_case, n_ctrl, OR, OR_lo, OR_hi, pval, r2_nk, r2_liab, auc_v))

  data.table(label=label,
             prs_trait=sub("_PRS_z$","",prs_col), outcome=outcome_col,
             n_case=n_case, n_ctrl=n_ctrl, n_total=n,
             OR=OR, OR_lo=OR_lo, OR_hi=OR_hi,
             beta=beta, se=se, P=pval,
             r2_nk=r2_nk, r2_liab=r2_liab, AUC=auc_v)
}

# ── 4. Main analysis ────────────────────────────────────────────────────────────
cat("\n=== Main analysis ===")
results <- rbindlist(list(
  run_crosspred(dat, "AD_PRS_z",  "SCZ", K_SCZ, K_S_SCZ, "AD PRS → SCZ (cross-trait)"),
  run_crosspred(dat, "SCZ_PRS_z", "AD",  K_AD,  K_S_AD,  "SCZ PRS → AD (cross-trait)"),
  run_crosspred(dat, "AD_PRS_z",  "AD",  K_AD,  K_S_AD,  "AD PRS → AD (same-trait)"),
  run_crosspred(dat, "SCZ_PRS_z", "SCZ", K_SCZ, K_S_SCZ, "SCZ PRS → SCZ (same-trait)")
), fill = TRUE)
results[, sig_bonf := P < P_BONF]
results[, sig_nom  := P < 0.05]

# ── 5. Sensitivity: age strata ──────────────────────────────────────────────────
cat("\n=== Sensitivity analysis: age strata ===")
age_cuts <- c(0L, MIN_AD_AGE, AGE_SENSITIVITY_CUT, Inf)
age_labs <- c(sprintf("age <%d",            MIN_AD_AGE),
              sprintf("age %d-%d",          MIN_AD_AGE, AGE_SENSITIVITY_CUT),
              sprintf("age >=%d",           AGE_SENSITIVITY_CUT))
dat[, age_group := cut(age_current, breaks=age_cuts, labels=age_labs, right=FALSE)]
sens_age <- rbindlist(lapply(age_labs, function(ag) {
  d_sub <- dat[age_group == ag]
  rbindlist(list(
    tryCatch(run_crosspred(d_sub,"AD_PRS_z", "SCZ",K_SCZ,K_S_SCZ,paste0("AD→SCZ (",ag,")")),error=function(e)NULL),
    tryCatch(run_crosspred(d_sub,"SCZ_PRS_z","AD", K_AD, K_S_AD, paste0("SCZ→AD (",ag,")")),error=function(e)NULL)
  ),fill=TRUE)
}),fill=TRUE)

# ── 6. Sensitivity: sex ─────────────────────────────────────────────────────────
cat("\n=== Sensitivity analysis: sex ===")
sens_sex <- rbindlist(lapply(list(c(1L,"male"),c(0L,"female")), function(sg) {
  d_sub <- dat[sex_male == as.integer(sg[1])]
  rbindlist(list(
    tryCatch(run_crosspred(d_sub,"AD_PRS_z", "SCZ",K_SCZ,K_S_SCZ,paste0("AD→SCZ (",sg[2],")")),error=function(e)NULL),
    tryCatch(run_crosspred(d_sub,"SCZ_PRS_z","AD", K_AD, K_S_AD, paste0("SCZ→AD (",sg[2],")")),error=function(e)NULL)
  ),fill=TRUE)
}),fill=TRUE)

# ── 7. AD+SCZ comorbid group (analysed only if n >= MIN_CROSS_PRED_CASE; the count is console-only, never exported) ──
cat("\n=== AD+SCZ comorbidity ===")
comorbid_n <- sum(dat$comorbid_AD_SCZ == 1L, na.rm=TRUE)
cat(sprintf("  AD+SCZ comorbid: %d\n", comorbid_n))
if (comorbid_n >= MIN_CROSS_PRED_CASE) {
  prs_compare <- rbindlist(list(
    dat[comorbid_AD_SCZ==1,.(group="AD+SCZ",  AD_PRS_z, SCZ_PRS_z)],
    dat[AD==1 & SCZ==0,    .(group="AD only", AD_PRS_z, SCZ_PRS_z)],
    dat[SCZ==1 & AD==0,    .(group="SCZ only",AD_PRS_z, SCZ_PRS_z)],
    dat[AD==0 & SCZ==0 & exclude_AD_ctrl==0 & exclude_SCZ_ctrl==0,
                           .(group="Control", AD_PRS_z, SCZ_PRS_z)]
  ),fill=TRUE)
  aov_ad  <- aov(AD_PRS_z  ~ group, data=prs_compare)
  aov_scz <- aov(SCZ_PRS_z ~ group, data=prs_compare)
  cat(sprintf("  AD PRS ANOVA P:  %.3e\n", summary(aov_ad)[[1]]$`Pr(>F)`[1]))
  cat(sprintf("  SCZ PRS ANOVA P: %.3e\n", summary(aov_scz)[[1]]$`Pr(>F)`[1]))
  fwrite(prs_compare, file.path(OUT_DIR,"comorbid_prs_compare.tsv"), sep="\t")
}

# ── 8. PRS decile analysis (top vs bottom 10%) ──────────────────────────────────
cat("\n=== PRS decile analysis ===")
# ntile() is a dplyr function, so deciles are computed the data.table way
decile_of <- function(x) {
  # frank: rank with ties; deciles via ceiling(rank/N * 10)
  ceiling(frank(x, na.last = "keep") / sum(!is.na(x)) * 10)
}
decile_res <- rbindlist(lapply(list(
  list("AD_PRS_z",  "SCZ", K_SCZ, K_S_SCZ, "AD PRS decile→SCZ"),
  list("SCZ_PRS_z", "AD",  K_AD,  K_S_AD,  "SCZ PRS decile→AD")
), function(args) {
  prs_col <- args[[1]]; outcome <- args[[2]]
  K_pop <- args[[3]]; K_samp <- args[[4]]; lbl <- args[[5]]
  d <- dat[comorbid_AD_SCZ == 0]
  d[, prs_decile := decile_of(get(prs_col))]
  d_sub <- d[prs_decile %in% c(1L, 10L)]
  d_sub[, is_top := as.integer(prs_decile == 10L)]
  tryCatch(
    run_crosspred(d_sub, "is_top", outcome, K_pop, K_samp,
                  paste0(lbl, " (top vs bottom 10%)")),
    error = function(e) NULL)
}),fill=TRUE)

# ── 9. Save results ─────────────────────────────────────────────────────────────
fwrite(results,    file.path(OUT_DIR,"cross_prediction_main.tsv"),  sep="\t")
fwrite(sens_age,   file.path(OUT_DIR,"sensitivity_age.tsv"),         sep="\t")
fwrite(sens_sex,   file.path(OUT_DIR,"sensitivity_sex.tsv"),         sep="\t")
fwrite(decile_res, file.path(OUT_DIR,"prs_decile_analysis.tsv"),     sep="\t")

# ── 10. Plots ───────────────────────────────────────────────────────────────────
RED  <- "#E63946"; BLUE <- "#457B9D"

# (A) Forest plot
results[, label_f := factor(label, levels=rev(label))]
p_forest <- ggplot(results,
    aes(x=OR, xmin=OR_lo, xmax=OR_hi, y=label_f,
        color=sig_bonf, shape=grepl("same-trait",label))) +
  geom_vline(xintercept=1, linetype="dashed", color="grey40") +
  geom_point(size=3.5) + geom_errorbarh(height=0.2) +
  scale_color_manual(values=c("TRUE"=RED,"FALSE"="grey50"),
                     name=sprintf("Bonferroni P<%.4f",P_BONF)) +
  scale_shape_manual(values=c("FALSE"=16,"TRUE"=17),
                     name="Model", labels=c("Cross-trait","Same-trait")) +
  labs(x="Odds ratio (per SD PRS)", y=NULL, title="AD-SCZ cross-trait prediction: AoU") +
  theme_bw(base_size=13) + theme(legend.position="bottom")

# (B) PRS distribution violin plot
dat_long <- rbind(
  dat[,.(person_id, PRS=AD_PRS_z,
         group=fcase(AD==1&SCZ==0,"AD only",SCZ==1&AD==0,"SCZ only",
                     AD==1&SCZ==1,"AD+SCZ",default="Control"),
         trait="AD PRS")],
  dat[,.(person_id, PRS=SCZ_PRS_z,
         group=fcase(AD==1&SCZ==0,"AD only",SCZ==1&AD==0,"SCZ only",
                     AD==1&SCZ==1,"AD+SCZ",default="Control"),
         trait="SCZ PRS")]
)
dat_long[, group := factor(group, levels=c("Control","AD only","SCZ only","AD+SCZ"))]

# plot a group (e.g. AD+SCZ) only if it has >= MIN_CROSS_PRED_CASE participants (data.table)
valid_grps <- dat_long[, .N, by=.(group,trait)][N >= MIN_CROSS_PRED_CASE, group]
dat_long_plot <- dat_long[group %in% unique(valid_grps)]

p_violin <- ggplot(dat_long_plot, aes(x=group, y=PRS, fill=group)) +
  geom_violin(trim=FALSE, alpha=0.7) +
  geom_boxplot(width=0.08, fill="white", outlier.size=0.3) +
  facet_wrap(~trait) +
  scale_fill_manual(
    values=c("Control"="grey80","AD only"=RED,"SCZ only"=BLUE,"AD+SCZ"="#8B3A8B"),
    guide="none") +
  labs(x=NULL, y="PRS (standardised)", title="PRS distribution by case group") +
  theme_bw(base_size=13)

# (C) Age-stratum sensitivity forest plot
if (nrow(sens_age) > 0 && any(!is.na(sens_age$OR))) {
  p_age <- ggplot(sens_age[!is.na(OR)],
      aes(x=OR, xmin=OR_lo, xmax=OR_hi, y=label, color=prs_trait)) +
    geom_vline(xintercept=1, linetype="dashed", color="grey40") +
    geom_point(size=2.5) + geom_errorbarh(height=0.2) +
    scale_color_manual(values=c("AD"=RED,"SCZ"=BLUE)) +
    labs(x="OR (per SD PRS)", y=NULL, title="Sensitivity by age stratum") +
    theme_bw(base_size=11)
  ggsave(file.path(OUT_DIR,"forest_age_sensitivity.pdf"), p_age, width=9, height=6)
}
ggsave(file.path(OUT_DIR,"forest_main.pdf"),  p_forest, width=8, height=5)
ggsave(file.path(OUT_DIR,"violin_prs.pdf"),   p_violin, width=9, height=5)

# ── 11. Print summary ───────────────────────────────────────────────────────────
cat("\n========================================\n")
cat("AD-SCZ cross-trait prediction summary (AoU)\n")
cat("========================================\n")
for (i in seq_len(nrow(results))) {
  r <- results[i]
  sig_str <- if (isTRUE(r$sig_bonf)) "*** Bonferroni" else if (isTRUE(r$sig_nom)) "* P<0.05" else "ns"
  cat(sprintf("  [%s]\n    OR=%.3f (%.3f–%.3f), P=%.2e %s\n    Liability R²=%.4f, AUC=%.3f\n\n",
              r$label, r$OR, r$OR_lo, r$OR_hi, r$P, sig_str, r$r2_liab, r$AUC))
}

system2("gsutil", c("-m", "cp", "-r",
  paste0(OUT_DIR, "/"),
  paste0(WORKSPACE_BUCKET, "/prs/results/")))

cat(sprintf("=== [11e] done: %s ===\n", format(Sys.time())))
cat(sprintf("Results saved: %s/prs/results/\n", WORKSPACE_BUCKET))
