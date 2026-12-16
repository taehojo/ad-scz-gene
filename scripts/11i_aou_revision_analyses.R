#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): R1: participant characteristics, 95% CIs, narrower-definition sensitivities, delayed-entry Cox with PH checks; writes masked *_export.tsv
# Manuscript: Sec 2.12, 3.12; Table S17
# Run on: All of Us Researcher Workbench
# Main outputs: rev_01/02/03_*_export.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 11i_aou_revision_analyses.R  (ADJ R1 revision, Reviewer #1 comment 7; written 2026-12-09)
#
# Prereq: 11b (phenotype_aou.tsv), 11b2 (revision/phenotype_revision_extra.tsv),
#         11d (prs_scores_aou.tsv). Run 11e/11g/11h as before for the canonical numbers;
#         this script adds what the reviewer asked for:
#   (1) descriptives: age distributions, sex, EHR coverage, F25 counts, control eligibility
#   (2) logistic self/cross prediction with 95% CI + narrower-definition sensitivities
#   (3) Cox with age timescale, delayed entry (left truncation at first EHR visit),
#       censoring at last EHR visit / death, prevalent-case exclusion, PH checks (cox.zph)
#
# AoU dissemination policy: no exported cell with 1-20 participants. *_export.tsv files
# mask such counts; only the *_export files may leave the workspace.

suppressPackageStartupMessages({ library(data.table); library(survival) })

WORKSPACE_BUCKET <- Sys.getenv("WORKSPACE_BUCKET")
if (WORKSPACE_BUCKET == "") stop("WORKSPACE_BUCKET not set")
config_local <- "/home/jupyter/config_aou.R"
if (!file.exists(config_local))
  system2("gsutil", c("cp", paste0(WORKSPACE_BUCKET, "/scripts/config_aou.R"), config_local))
source(config_local)

REV_DIR <- "/home/jupyter/aou_revision"
dir.create(REV_DIR, recursive = TRUE, showWarnings = FALSE)
get_file <- function(gcs_rel, local) {
  if (!file.exists(local)) system2("gsutil", c("cp", paste0(WORKSPACE_BUCKET, gcs_rel), local))
  fread(local)
}
pheno <- get_file("/prs/phenotype_aou.tsv",                  file.path(WORK_DIR, "phenotype_aou.tsv"))
prs   <- get_file("/prs/prs_scores_aou.tsv",                 file.path(WORK_DIR, "prs_scores_aou.tsv"))
extra <- get_file("/revision/phenotype_revision_extra.tsv",  file.path(REV_DIR, "phenotype_revision_extra.tsv"))

if ("method" %in% names(prs) && prs$method[1] != CANONICAL_PRS_METHOD)
  stop("prs_scores_aou.tsv is not the canonical LDpred2 output")
prs <- unique(prs, by = "IID")
dat <- merge(pheno, prs, by.x = "person_id", by.y = "IID")
# 11b's pheno also carries n_ad_dx (case-only, age-filtered); keep 11b2's
# any-age version under the plain name and suffix the 11b copy with _11b.
clash <- setdiff(intersect(names(dat), names(extra)), "person_id")
if (length(clash)) setnames(dat, clash, paste0(clash, "_11b"))
dat <- merge(dat, extra, by = "person_id", all.x = TRUE)
cat(sprintf("merged N = %d\n", nrow(dat)))

# identical standardization to 11e/11g: z-score within the merged EUR analysis set
dat[, AD_PRS_z  := as.numeric(scale(AD_PRS))]
dat[, SCZ_PRS_z := as.numeric(scale(SCZ_PRS))]
pc_cols <- intersect(paste0("pc", 1:N_PCS), names(dat))
for (pc in pc_cols) dat[, (pc) := as.numeric(scale(get(pc)))]

# ── derived ages (decimal years) ────────────────────────────────────────────
yrs <- function(d) as.numeric(as.IDate(d) - as.IDate(dat$birth_date)) / 365.25
dat[, age_first_ehr := yrs(first_ehr_date)]
dat[, age_last_ehr  := yrs(last_ehr_date)]
dat[, age_death     := yrs(death_date)]
dat[, age_first_ad_exact := yrs(first_ad_date)]
dat[, ehr_years     := age_last_ehr - age_first_ehr]
dat[, has_ehr       := n_visit_days > 0]

# narrow / contamination flags
dat[, SCZ_F20only := as.integer(SCZ == 1 & n_f20_dx >= MIN_DX_SCZ)]
dat[, scz_f25_only_case := as.integer(SCZ == 1 & n_f20_dx < MIN_DX_SCZ)]
dat[, AD_G30only := as.integer(AD == 1 & n_g30_dx >= MIN_DX_AD)]
dat[, any_ad_code  := n_ad_dx  > 0]
dat[, any_scz_code := n_scz_any_dx > 0]

mask <- function(dt) {   # AoU policy: suppress 1-20
  dt <- copy(dt)
  for (c in names(dt)) if (is.numeric(dt[[c]]) && grepl("^n(_|$)|^N$|count", c))
    dt[, (c) := fifelse(get(c) >= 1 & get(c) <= 20, NA_real_, as.numeric(get(c)))]
  # percentages imply counts: mask when round(pct * N / 100) is 1-20
  if ("N" %in% names(dt)) for (c in grep("^pct_", names(dt), value = TRUE)) {
    k <- round(dt[[c]] * dt$N / 100)
    dt[, (c) := fifelse(!is.na(k) & k >= 1 & k <= 20, NA_real_, get(c))]
  }
  # a row describing a group of 1-19 people (N masked above) must carry no
  # statistics at all: means/medians/% of a tiny group are disclosive
  if ("N" %in% names(dt)) {
    small <- is.na(dt$N)
    stat_cols <- names(dt)[vapply(dt, is.numeric, TRUE)]
    for (c in stat_cols) set(dt, which(small), c, NA)
  }
  # Counts in different rows or tables can be subtracted to reveal groups of 1-20
  # (e.g. cases before vs after an exclusion, events before vs after a restriction),
  # so no participant or event counts are exported at all.
  cnt <- grep("^n(_|$)|^N$|count", names(dt), value = TRUE)
  if (length(cnt)) dt[, (cnt) := NULL]
  dt
}
save <- function(dt, name) {
  fwrite(dt, file.path(REV_DIR, paste0(name, ".tsv")), sep = "\t")
  fwrite(mask(dt), file.path(REV_DIR, paste0(name, "_export.tsv")), sep = "\t")
}

# analysis sets exactly as 11e/11g (comorbid excluded; control exclusions)
set_ad  <- function(d) d[comorbid_AD_SCZ == 0][AD  == 1 | exclude_AD_ctrl  == 0]
set_scz <- function(d) d[comorbid_AD_SCZ == 0][SCZ == 1 | exclude_SCZ_ctrl == 0]

# ── (1) descriptives ───────────────────────────────────────────────────────
desc <- function(d, label) {
  q <- function(x) quantile(x, c(.25, .5, .75), na.rm = TRUE)
  data.table(group = label, N = nrow(d),
    age_current_mean = mean(d$age_current, na.rm=TRUE), age_current_sd = sd(d$age_current, na.rm=TRUE),
    age_current_med = q(d$age_current)[2], age_current_q1 = q(d$age_current)[1], age_current_q3 = q(d$age_current)[3],
    age_last_ehr_med = q(d$age_last_ehr)[2], age_last_ehr_q1 = q(d$age_last_ehr)[1], age_last_ehr_q3 = q(d$age_last_ehr)[3],
    pct_male = 100 * mean(d$sex_male == 1, na.rm = TRUE),
    pct_with_ehr = 100 * mean(d$has_ehr, na.rm = TRUE),
    ehr_years_med = q(d$ehr_years)[2], ehr_years_q1 = q(d$ehr_years)[1], ehr_years_q3 = q(d$ehr_years)[3],
    visit_days_med = q(d$n_visit_days)[2],
    n_age_ge60 = sum(d$age_current >= 60, na.rm = TRUE),
    n_any_ad_code = sum(d$any_ad_code, na.rm = TRUE),
    n_any_scz_code = sum(d$any_scz_code, na.rm = TRUE),
    n_f25_ge1 = sum(d$n_f25_dx > 0, na.rm = TRUE),
    n_f25_only_case = sum(d$scz_f25_only_case, na.rm = TRUE),
    n_deceased = sum(!is.na(d$death_date)))
}
A <- set_ad(dat); S <- set_scz(dat)
descriptives <- rbindlist(list(
  desc(dat, "All EUR merged"),
  desc(A[AD == 1], "AD cases"),   desc(A[AD == 0], "AD analysis controls"),
  desc(S[SCZ == 1], "SCZ cases"), desc(S[SCZ == 0], "SCZ analysis controls"),
  desc(dat[comorbid_AD_SCZ == 1], "AD+SCZ comorbid (excluded)")))
save(descriptives, "rev_01_descriptives")
print(descriptives[, .(group, N, age_current_med, ehr_years_med, pct_with_ehr, n_f25_only_case)])

# ── (2) logistic with CI + sensitivities ────────────────────────────────────
fit_lr <- function(d, prs, y, label, extra_cov = NULL) {
  covs <- c(prs, "sex_male", "age_current", pc_cols, extra_cov)
  d <- d[complete.cases(d[, c(y, covs), with = FALSE])]
  nc <- sum(d[[y]] == 1)
  if (nc < MIN_CROSS_PRED_CASE) return(data.table(model = label, n_case = nc))
  f <- glm(as.formula(paste(y, "~", paste(covs, collapse = "+"))), data = d, family = binomial)
  cf <- coef(summary(f))[prs, ]
  data.table(model = label, prs = prs, outcome = y, n_case = nc, n_ctrl = sum(d[[y]] == 0),
             OR = exp(cf[1]), OR_lo = exp(cf[1] - 1.96 * cf[2]), OR_hi = exp(cf[1] + 1.96 * cf[2]),
             P = cf[4])
}
four <- function(dA, dS, tag, yA = "AD", yS = "SCZ", extra_cov = NULL) rbindlist(list(
  fit_lr(dA, "AD_PRS_z",  yA, paste(tag, "AD PRS -> AD"),   extra_cov),
  fit_lr(dS, "SCZ_PRS_z", yS, paste(tag, "SCZ PRS -> SCZ"), extra_cov),
  fit_lr(dS, "AD_PRS_z",  yS, paste(tag, "AD PRS -> SCZ"),  extra_cov),
  fit_lr(dA, "SCZ_PRS_z", yA, paste(tag, "SCZ PRS -> AD"),  extra_cov)), fill = TRUE)

# narrow SCZ: F20-only cases (F25-only cases dropped from the analysis, not made controls)
S_f20 <- S[!(SCZ == 1 & SCZ_F20only == 0)]
# narrow AD: G30-only cases (F00-only cases dropped)
A_g30 <- A[!(AD == 1 & AD_G30only == 0)]
# stricter controls: drop controls with ANY single AD/SCZ code (incl. AD dx <60)
A_cln <- A[AD == 1 | !any_ad_code];  S_cln <- S[SCZ == 1 | !any_scz_code]
# EHR-eligible: >=2 visit days and >=1 year EHR span (cases and controls)
A_ehr <- A[n_visit_days >= 2 & ehr_years >= 1]; S_ehr <- S[n_visit_days >= 2 & ehr_years >= 1]
# AD controls aged >=65 at last EHR visit (old enough to have had a chance of AD dx)
A_old <- A[AD == 1 | age_last_ehr >= 65]
dat[, log_visit_days := log1p(n_visit_days)]; A[, log_visit_days := log1p(n_visit_days)]; S[, log_visit_days := log1p(n_visit_days)]

logistic <- rbindlist(list(
  four(A, S, "[main]"),
  four(A, S_f20, "[SCZ=F20 only]", yS = "SCZ_F20only"),
  four(A_g30, S, "[AD=G30 only]",  yA = "AD_G30only"),
  four(A_cln, S_cln, "[controls without any single AD/SCZ code]"),
  four(A_ehr, S_ehr, "[>=2 visit days & >=1 yr EHR]"),
  four(A_old, S, "[AD controls age>=65 at last EHR]"),
  four(A, S, "[+ log EHR visit days covariate]", extra_cov = "log_visit_days")), fill = TRUE)
save(logistic, "rev_02_logistic_sensitivity")
print(logistic[, .(model, n_case, OR = round(OR, 3), CI = sprintf("%.3f-%.3f", OR_lo, OR_hi), P = signif(P, 3))])

# ── (3) Cox: delayed entry, censoring, prevalent cases, PH checks ──────────
# time scale = age. entry = age at first EHR visit. exit = age at first AD dx (event)
# or min(age at last EHR visit, age at death) (censored). Requires EHR data.
cx <- A[has_ehr == TRUE & !is.na(age_first_ehr)]
cx[, event := as.integer(AD == 1)]
cx[, exit := fifelse(event == 1, age_first_ad_exact, pmin(age_last_ehr, age_death, na.rm = TRUE))]
cx[, entry := age_first_ehr]
n0 <- nrow(cx)
cx <- cx[!is.na(exit) & exit > entry]           # drops cases diagnosed at/before EHR entry
cat(sprintf("Cox set: %d of %d with EHR (dropped %d with exit<=entry)\n", nrow(cx), n0, n0 - nrow(cx)))

cox_covs <- c("sex_male", pc_cols)
run_cox <- function(d, prs_terms, label) {
  f <- as.formula(paste("Surv(entry, exit, event) ~", paste(c(prs_terms, cox_covs), collapse = "+")))
  fit <- coxph(f, data = d)
  zph <- cox.zph(fit)
  s <- summary(fit)$conf.int; p <- summary(fit)$coefficients
  out <- rbindlist(lapply(prs_terms, function(t) data.table(
    model = label, term = t, n = fit$n, n_event = fit$nevent,
    HR = s[t, "exp(coef)"], HR_lo = s[t, "lower .95"], HR_hi = s[t, "upper .95"], P = p[t, "Pr(>|z|)"],
    zph_P_term = zph$table[t, "p"], zph_P_global = zph$table["GLOBAL", "p"])))
  pdf(file.path(REV_DIR, paste0("rev_03_zph_", gsub("[^A-Za-z0-9]+", "_", label), ".pdf")), width = 9, height = 4)
  par(mfrow = c(1, length(prs_terms))); for (t in prs_terms) plot(zph[t], main = t)
  dev.off()
  out
}
both <- c("AD_PRS_z", "SCZ_PRS_z")
cox <- rbindlist(list(
  run_cox(cx, both, "[main] delayed entry"),
  run_cox(cx, "AD_PRS_z", "[AD PRS only] delayed entry"),
  run_cox(cx, "SCZ_PRS_z", "[SCZ PRS only] delayed entry"),
  # prevalent-case exclusion: drop cases diagnosed within 1 yr of EHR entry
  run_cox(cx[!(event == 1 & exit - entry < 1)], both, "[excl. AD dx <1 yr after EHR entry]"),
  # follow-up from age 60 (no events possible earlier by case definition)
  run_cox(cx[exit > 60][, entry := pmax(entry, 60)], both, "[at-risk from age 60]")), fill = TRUE)

# original 11g specification (no delayed entry, censor at age_current) for comparison
orig <- A[!is.na(age_current)][, `:=`(t = fifelse(AD == 1, age_at_first_ad, age_current), e = AD)][t > 0]
fo <- coxph(as.formula(paste("Surv(t, e) ~", paste(c(both, cox_covs), collapse = "+"))), data = orig)
so <- summary(fo)
cox <- rbind(cox, data.table(model = "[original 11g spec, no delayed entry]", term = both, n = fo$n, n_event = fo$nevent,
  HR = so$conf.int[both, 1], HR_lo = so$conf.int[both, 3], HR_hi = so$conf.int[both, 4],
  P = so$coefficients[both, 5], zph_P_term = cox.zph(fo)$table[both, "p"],
  zph_P_global = cox.zph(fo)$table["GLOBAL", "p"]), fill = TRUE)
save(cox, "rev_03_cox_delayed_entry")
print(cox[, .(model, term, n_event, HR = round(HR, 3), CI = sprintf("%.2f-%.2f", HR_lo, HR_hi), P = signif(P, 3), zph = signif(zph_P_term, 2))])

writeLines(capture.output(sessionInfo()), file.path(REV_DIR, "rev_sessionInfo.txt"))
system2("gsutil", c("-m", "cp", "-r", paste0(REV_DIR, "/"), paste0(WORKSPACE_BUCKET, "/revision/")))
cat("=== [11i] done ===\n")
