#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): Logistic and Cox (age time scale) models
# Manuscript: Sec 3.12; Table S14
# Run on: All of Us Researcher Workbench
# Main outputs: 03_cox_results.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 11g_aou_survival.R
# SCZ PRS -> AD onset survival analysis + logistic PRS validation
#   1. All EUR: PRS distributions
#   2. Logistic regression: P(AD) ~ AD_PRS + covariates (all / SCZ subset)
#   3. Cox proportional-hazards regression with age as the time scale
#   4. Kaplan-Meier by AD PRS tertile (all / SCZ subset)
#
# Run on: AoU Researcher Workbench JupyterLab
# Prerequisites: 11b (phenotype), 11d (PRS) done
# Run: Rscript 11g_aou_survival.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(survival)
})

WORKSPACE_BUCKET <- Sys.getenv("WORKSPACE_BUCKET")
if (WORKSPACE_BUCKET == "")
  stop("The WORKSPACE_BUCKET environment variable is not set.")

config_local <- "/home/jupyter/config_aou.R"
if (!file.exists(config_local))
  system2("gsutil", c("cp", paste0(WORKSPACE_BUCKET, "/scripts/config_aou.R"), config_local))
source(config_local)

# survminer is only used for the KM plots (optional) -- the Cox regression (main result) needs only survival.
# If installation fails the script continues and falls back to base R plot().
HAVE_SURVMINER <- requireNamespace("survminer", quietly = TRUE)
if (!HAVE_SURVMINER) {
  tryCatch({
    install.packages("survminer", repos = "https://cran.r-project.org", quiet = TRUE)
    HAVE_SURVMINER <- requireNamespace("survminer", quietly = TRUE)
  }, error = function(e) cat("  survminer installation failed -- KM plots will use base R:\n  ", conditionMessage(e), "\n"))
}
if (HAVE_SURVMINER) library(survminer) else cat("  [WARNING] survminer not used. KM plots are drawn with base plot().\n")

# PRS_DIR: the shared PRS directory defined by config_aou.R (same path as 11d/11e).
# Saved before WORK_DIR is redefined as this script's own output directory.
# (Without this, phenotype_aou.tsv/prs_scores_aou.tsv would be read from /home/jupyter
#  directly, while 11d/11e always write to and read from /home/jupyter/aou_prs/ --
#  so a stale cached copy could be used silently after re-running 11d.
#  Fixed 2026-08-02.)
PRS_DIR  <- WORK_DIR
WORK_DIR <- "/home/jupyter/aou_survival"
dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("=== [11g] survival analysis start: %s ===\n", format(Sys.time())))

# ── Download data ───────────────────────────────────────────────────────────────
for (f in c("phenotype_aou.tsv", "prs_scores_aou.tsv")) {
  local_f <- file.path(PRS_DIR, f)
  if (!file.exists(local_f))
    system2("gsutil", c("cp", paste0(WORKSPACE_BUCKET, "/prs/", f), local_f))
}

pheno <- fread(file.path(PRS_DIR, "phenotype_aou.tsv"))
prs   <- fread(file.path(PRS_DIR, "prs_scores_aou.tsv"))

# PRS-method check -- same check as 11e_aou_analysis.R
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

# unify the ID column name (phenotype: person_id, PRS: IID)
setnames(prs, "IID", "person_id", skip_absent = TRUE)

# drop duplicate PRS person_ids (can arise when chunks are appended)
dup_n <- nrow(prs) - prs[, uniqueN(person_id)]
if (dup_n > 0) {
  warning(sprintf("%d duplicate person_ids in the PRS file -> keeping the first row", dup_n))
  prs <- unique(prs, by = "person_id")
}

dat <- merge(pheno, prs, by = "person_id", all = FALSE)

cat(sprintf("Samples after merge: %d\n", nrow(dat)))
cat(sprintf("  AD cases: %d | SCZ cases: %d | comorbid: %d (console only; not exported)\n",
            dat[, sum(AD==1)], dat[, sum(SCZ==1)],
            dat[, sum(AD==1 & SCZ==1)]))

# detect PC columns
pc_cols <- grep("^pc[0-9]+$", names(dat), value = TRUE)[1:min(N_PCS, sum(grepl("^pc[0-9]+$", names(dat))))]
if (length(pc_cols) == 0)
  pc_cols <- grep("^PC[0-9]+$", names(dat), value = TRUE)[1:N_PCS]

# standardise the PRS (SD=1)
dat[, AD_PRS_z  := scale(AD_PRS)[,1]]
dat[, SCZ_PRS_z := scale(SCZ_PRS)[,1]]

# PC standardisation: raw-scale PCs in the Cox model produced numerical artefacts
# such as HR~9.5e-26 (PC1) / 6.2e19 (PC9) (PRS_z was standardised but the PCs were not);
# now uses the same rule as 11e.
for (pc in pc_cols) dat[, (pc) := scale(get(pc))[,1]]

cat(sprintf("Covariate PCs: %s (standardised)\n", paste(pc_cols, collapse=", ")))

# ── Apply exclusions ────────────────────────────────────────────────────────────
# Participants with comorbid_AD_SCZ==1 are excluded from dat_ad/dat_scz, matching
# run_crosspred() in 11e_aou_analysis.R, so that models with the same name
# (e.g. "AD_PRS -> AD") use the same N and case definition in both scripts.
# dat_scz_only intentionally keeps them: it asks whether AD occurs among SCZ
# patients (SCZ -> AD direction), so AD status within SCZ is the outcome
# itself; excluding comorbid participants would defeat the purpose.
#
dat_ad  <- dat[comorbid_AD_SCZ == 0][AD  == 1 | exclude_AD_ctrl  == 0]
dat_scz <- dat[comorbid_AD_SCZ == 0][SCZ == 1 | exclude_SCZ_ctrl == 0]
# SCZ-case subset (SCZ -> AD direction) -- comorbid participants kept, intentionally
dat_scz_only <- dat[SCZ == 1]

cat(sprintf("Analysis sets -- AD analysis: %d, SCZ analysis: %d, SCZ only: %d\n",
            nrow(dat_ad), nrow(dat_scz), nrow(dat_scz_only)))

# ── 1. PRS distributions ────────────────────────────────────────────────────────
cat("\n[1/4] PRS distributions\n")

prs_summary <- dat[, .(
  AD_PRS_mean = mean(AD_PRS_z), AD_PRS_sd = sd(AD_PRS_z),
  SCZ_PRS_mean = mean(SCZ_PRS_z), SCZ_PRS_sd = sd(SCZ_PRS_z)
), by = .(AD, SCZ)]
print(prs_summary)
fwrite(prs_summary, file.path(WORK_DIR, "01_prs_summary_by_group.tsv"), sep = "\t")

# PRS distribution violin plot
dat_long_prs <- melt(dat[, .(person_id, AD, SCZ, AD_PRS_z, SCZ_PRS_z)],
                     id.vars = c("person_id", "AD", "SCZ"),
                     variable.name = "prs_type", value.name = "prs_z")
dat_long_prs[, group := fcase(AD==1 & SCZ==1, "AD+SCZ",
                               AD==1 & SCZ==0, "AD only",
                               AD==0 & SCZ==1, "SCZ only",
                               default         = "Control")]
p_violin <- ggplot(dat_long_prs[group %in% c("AD+SCZ","AD only","SCZ only","Control")],
                   aes(x = group, y = prs_z, fill = group)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.12, fill = "white", outlier.shape = NA) +
  facet_wrap(~prs_type, labeller = labeller(
    prs_type = c(AD_PRS_z = "AD PRS (z)", SCZ_PRS_z = "SCZ PRS (z)"))) +
  scale_fill_manual(values = c("AD+SCZ"="#7c3aed","AD only"="#0891b2",
                                "SCZ only"="#16a34a","Control"="#94a3b8")) +
  labs(title = "PRS distribution by diagnostic group", x = NULL, y = "PRS (standardised)") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(WORK_DIR, "01_prs_violin.pdf"), p_violin, width = 10, height = 5)

# ── 2. Logistic regression ──────────────────────────────────────────────────────
cat("\n[2/4] Logistic regression\n")

run_logistic <- function(data, outcome, predictor, label) {
  if (data[, sum(get(outcome))] < MIN_LOGISTIC_CASE)
    return(data.table(label=label, n=nrow(data), n_case=data[,sum(get(outcome))],
                      OR=NA, CI_lo=NA, CI_hi=NA, P=NA))
  covars <- c(predictor, "age_current", "sex_male", pc_cols)
  covars <- covars[covars %in% names(data)]
  f <- as.formula(paste(outcome, "~", paste(covars, collapse = " + ")))
  fit <- tryCatch(glm(f, data = data, family = binomial()),
                  error = function(e) { cat("  logistic error:", conditionMessage(e), "\n"); NULL })
  if (is.null(fit)) return(NULL)
  cf  <- coef(summary(fit))[predictor, , drop=FALSE]
  ci  <- confint(fit, predictor, level = 0.95)
  # n/n_case: glm() drops rows with missing values (e.g. PCs) via na.omit, so the
  # complete-case sample actually used in the regression is reported (OR/P were always
  # computed on that sample; earlier versions reported the pre-filter N in this column,
  # which differed from 11e's explicit complete.cases() N).
  n_used      <- nobs(fit)
  n_case_used <- sum(fit$model[[outcome]] == 1)
  data.table(label=label, n=n_used, n_case=n_case_used,
             OR=exp(cf[,"Estimate"]), CI_lo=exp(ci[1]), CI_hi=exp(ci[2]),
             P=cf[,"Pr(>|z|)"])
}

logistic_results <- rbindlist(list(
  # AD PRS -> AD (all)
  run_logistic(dat_ad, "AD", "AD_PRS_z", "AD_PRS → AD (all EUR)"),
  # SCZ PRS -> SCZ (all)
  run_logistic(dat_scz, "SCZ", "SCZ_PRS_z", "SCZ_PRS → SCZ (all EUR)"),
  # AD PRS -> AD in SCZ patients (SCZ -> AD direction)
  run_logistic(dat_scz_only, "AD", "AD_PRS_z", "AD_PRS → AD (within SCZ patients)"),
  # SCZ PRS -> AD (all -- cross-trait prediction)
  run_logistic(dat_ad, "AD", "SCZ_PRS_z", "SCZ_PRS → AD (all EUR)"),
  # AD PRS -> SCZ (all -- cross-trait prediction)
  run_logistic(dat_scz, "SCZ", "AD_PRS_z", "AD_PRS → SCZ (all EUR)")
), use.names = TRUE, fill = TRUE)

logistic_results[, P_bonf := p.adjust(P, method = "bonferroni")]
print(logistic_results[, .(label, n, n_case, OR=round(OR,3),
                            CI=sprintf("[%.3f, %.3f]", CI_lo, CI_hi),
                            P=sprintf("%.3e", P), P_bonf=sprintf("%.3e", P_bonf))])
fwrite(logistic_results, file.path(WORK_DIR, "02_logistic_results.tsv"), sep = "\t")

# ── 3. Cox proportional-hazards regression ──────────────────────────────────────
cat("\n[3/4] Cox proportional-hazards regression\n")
# age as the time scale: Surv(age_at_first_ad [case] or age_current [control], AD)
dat_ad[, surv_time  := ifelse(AD == 1, age_at_first_ad, age_current)]
dat_ad[, surv_event := AD]

# controls with NA age_at_first_ad use age_current (already handled in ifelse)
dat_cox <- dat_ad[!is.na(surv_time) & surv_time > 0]

cox_covars <- c("AD_PRS_z", "SCZ_PRS_z", "sex_male", pc_cols)
cox_covars <- cox_covars[cox_covars %in% names(dat_cox)]
cox_formula <- as.formula(
  paste("Surv(surv_time, surv_event) ~", paste(cox_covars, collapse = " + ")))

cox_fit <- tryCatch(
  coxph(cox_formula, data = dat_cox),
  error = function(e) { cat("  Cox error:", conditionMessage(e), "\n"); NULL }
)

# coxph() also drops rows with missing PCs (na.omit), so the sample actually analysed
# is reported after fitting from cox_fit$n/$nevent (not the raw count of dat_cox),
# for the same reason as the logistic regression above.
if (!is.null(cox_fit)) {
  cat(sprintf("  Cox analysis set: %d (AD %d, controls %d)\n",
              cox_fit$n, cox_fit$nevent, cox_fit$n - cox_fit$nevent))
} else {
  cat(sprintf("  Cox analysis set (before filtering, model failed): %d\n", nrow(dat_cox)))
}

if (!is.null(cox_fit)) {
  cox_sum <- summary(cox_fit)
  cox_dt  <- as.data.table(cox_sum$coefficients, keep.rownames = "term")
  cox_dt[, HR     := exp(coef)]
  cox_dt[, CI_lo  := exp(confint(cox_fit)[, 1])]
  cox_dt[, CI_hi  := exp(confint(cox_fit)[, 2])]
  setnames(cox_dt, c("Pr(>|z|)"), c("P"))
  fwrite(cox_dt, file.path(WORK_DIR, "03_cox_results.tsv"), sep = "\t")
  cat("  Cox results (AD_PRS_z, SCZ_PRS_z):\n")
  print(cox_dt[term %in% c("AD_PRS_z", "SCZ_PRS_z"),
               .(term, HR=round(HR,3), CI=sprintf("[%.3f, %.3f]", CI_lo, CI_hi),
                 P=sprintf("%.3e", P))])
}

# ── 4. Kaplan-Meier (by AD PRS tertile) ─────────────────────────────────────────
cat("\n[4/4] Kaplan-Meier\n")

plot_km <- function(data, title_suffix, file_suffix) {
  if (nrow(data) < MIN_KM_TOTAL || data[surv_event==1, .N] < MIN_KM_CASE) {
    cat(sprintf("  KM skipped (%s): too few cases\n", title_suffix)); return(invisible(NULL))
  }
  data[, prs_tertile := cut(AD_PRS_z, breaks = quantile(AD_PRS_z, c(0, 1/3, 2/3, 1), na.rm=TRUE),
                             labels = c("Bottom 1/3", "Middle 1/3", "Top 1/3"),
                             include.lowest = TRUE)]
  dat_km <- data[!is.na(prs_tertile)]
  km <- survfit(Surv(surv_time, surv_event) ~ prs_tertile, data = dat_km)

  pdf(file.path(WORK_DIR, sprintf("04_km_%s.pdf", file_suffix)),
      width = 10, height = 8)
  if (HAVE_SURVMINER) {
    p_km <- ggsurvplot(
      km, data = dat_km,
      pval         = TRUE,
      conf.int     = TRUE,
      risk.table   = TRUE,
      palette      = c("#0ea5e9", "#f59e0b", "#ef4444"),
      xlab         = "Age (years)",
      ylab         = "AD-free probability",
      title        = sprintf("Kaplan-Meier by AD PRS tertile -- %s", title_suffix),
      legend.labs  = c("Bottom 1/3 AD PRS", "Middle 1/3", "Top 1/3"),
      ggtheme      = theme_minimal(base_size = 12)
    )
    print(p_km)
  } else {
    lr_p <- 1 - pchisq(survdiff(Surv(surv_time, surv_event) ~ prs_tertile, data = dat_km)$chisq, df = 2)
    plot(km, col = c("#0ea5e9", "#f59e0b", "#ef4444"), lwd = 2, conf.int = TRUE,
         xlab = "Age (years)", ylab = "AD-free probability",
         main = sprintf("Kaplan-Meier by AD PRS tertile -- %s\nlog-rank P = %.3g", title_suffix, lr_p))
    legend("bottomleft", legend = c("Bottom 1/3 AD PRS", "Middle 1/3", "Top 1/3"),
           col = c("#0ea5e9", "#f59e0b", "#ef4444"), lwd = 2, bty = "n")
  }
  dev.off()
  cat(sprintf("  saved: 04_km_%s.pdf\n", file_suffix))
}

plot_km(dat_cox, "all EUR", "all_eur")
dat_scz_cox <- dat_scz_only[!is.na(age_current)][
  , surv_time  := ifelse(AD==1, age_at_first_ad, age_current)][
  , surv_event := AD][!is.na(surv_time) & surv_time > 0]
plot_km(dat_scz_cox, "within SCZ patients", "scz_only")

# ── GCS upload ──────────────────────────────────────────────────────────────────
cat("\nUploading to GCS...\n")
upload_files <- list.files(WORK_DIR, pattern = "\\.(tsv|pdf)$", full.names = TRUE)
for (f in upload_files)
  system2("gsutil", c("cp", f, paste0(WORKSPACE_BUCKET, "/survival/")))
cat(sprintf("  uploaded: %d files -> %s/survival/\n", length(upload_files), WORKSPACE_BUCKET))

cat(sprintf("\n=== [11g] done: %s ===\n", format(Sys.time())))
