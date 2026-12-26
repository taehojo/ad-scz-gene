#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): PheWAS of AD and SCZ PRS over three-character diagnosis-code groups
# Manuscript: Sec 3.12; Table S14
# Run on: All of Us Researcher Workbench
# Main outputs: 01_phewas_results.tsv, 02/03_phewas_sig_*.tsv, 04_phewas_manhattan_*.pdf
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 11h_aou_phewas.R
# PheWAS: scan of AD PRS and SCZ PRS against all AoU EHR phenotypes
#   Diagnosis codes grouped by their first three characters -> phenotypes (>= MIN_PHEWAS_CASE cases)
#   (ICD-10-CM codes; ICD-9-CM V and E codes are also included, because they begin with a letter)
#   Logistic regression: phecode_case ~ PRS + age + sex + PCs
#   Bonferroni + BH FDR correction
#   Manhattan plot
#
# Run on: AoU Researcher Workbench JupyterLab
# Prerequisites: 11b (phenotype), 11d (PRS) done
# Run: Rscript 11h_aou_phewas.R

# bigrquery is essential for this script's BigQuery queries (code counts/matrix);
# it is usually in the AoU base image, but the Workbench environment has been rebuilt
# from scratch before, so install it automatically if missing.
for (pkg in c("data.table", "ggplot2", "bigrquery")) {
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
  library(bigrquery)
})
if (!requireNamespace("ggrepel", quietly = TRUE))
  install.packages("ggrepel", repos = "https://cran.r-project.org", quiet = TRUE)
library(ggrepel)

WORKSPACE_BUCKET <- Sys.getenv("WORKSPACE_BUCKET")
WORKSPACE_CDR    <- Sys.getenv("WORKSPACE_CDR")
GOOGLE_PROJECT   <- Sys.getenv("GOOGLE_PROJECT")

if (WORKSPACE_BUCKET == "")
  stop("The WORKSPACE_BUCKET environment variable is not set.")

config_local <- "/home/jupyter/config_aou.R"
if (!file.exists(config_local))
  system2("gsutil", c("cp", paste0(WORKSPACE_BUCKET, "/scripts/config_aou.R"), config_local))
source(config_local)

# PRS_DIR: the shared PRS directory defined by config_aou.R (same path as 11d/11e).
# Saved before WORK_DIR is redefined as this script's own output directory
# (see 11g_aou_survival.R for the bug this prevents).
PRS_DIR  <- WORK_DIR
WORK_DIR <- "/home/jupyter/aou_phewas"
dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Analysis parameters (from config_aou.R) ─────────────────────────────────────
# MIN_PHEWAS_CASE, MAX_PHEWAS_CODE → config_aou.R

cat(sprintf("=== [11h] PheWAS start: %s ===\n", format(Sys.time())))
cat(sprintf("  MIN_PHEWAS_CASE=%d, MAX_PHEWAS_CODE=%d\n",
            MIN_PHEWAS_CASE, MAX_PHEWAS_CODE))

# ── Load data ───────────────────────────────────────────────────────────────────
for (f in c("phenotype_aou.tsv", "prs_scores_aou.tsv")) {
  local_f <- file.path(PRS_DIR, f)
  if (!file.exists(local_f))
    system2("gsutil", c("cp", paste0(WORKSPACE_BUCKET, "/prs/", f), local_f))
}

pheno <- fread(file.path(PRS_DIR, "phenotype_aou.tsv"))
prs   <- fread(file.path(PRS_DIR, "prs_scores_aou.tsv"))

# PRS-method check -- same check as 11e/11g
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

setnames(prs, "IID", "person_id", skip_absent = TRUE)

# drop duplicate PRS person_ids (can arise when chunks are appended)
dup_n <- nrow(prs) - prs[, uniqueN(person_id)]
if (dup_n > 0) {
  warning(sprintf("%d duplicate person_ids in the PRS file -> keeping the first row", dup_n))
  prs <- unique(prs, by = "person_id")
}

dat <- merge(pheno, prs, by = "person_id", all = FALSE)
dat[, AD_PRS_z  := scale(AD_PRS)[,1]]
dat[, SCZ_PRS_z := scale(SCZ_PRS)[,1]]

pc_cols <- grep("^[Pp][Cc][0-9]+$", names(dat), value = TRUE)
pc_cols <- pc_cols[1:min(N_PCS, length(pc_cols))]
# PC standardisation: same rule as 11e/11g (numerical stability + consistency)
for (pc in pc_cols) dat[, (pc) := scale(get(pc))[,1]]

cat(sprintf("Samples: %d, PCs: %d\n", nrow(dat), length(pc_cols)))

# ── BigQuery: ICD-10 code x person counts ───────────────────────────────────────
cat("\nBigQuery: counting ICD-10 codes...\n")

# EUR subquery: cb_search_person (used instead of inlining the ID list, to stay under the SQL size limit)
EUR_SUBQ_STR <- sprintf(
  "SELECT person_id FROM `%s.cb_search_person`
   WHERE race = '%s' AND ethnicity = '%s' AND has_whole_genome_variant = 1",
  WORKSPACE_CDR, EUR_RACE, EUR_ETHNICITY
)

# Stage 1: per-code counts (BigQuery)
SQL_CODE_FREQ <- sprintf("
SELECT
  SUBSTR(condition_source_value, 1, 3) AS icd3,
  COUNT(DISTINCT person_id) AS n_case
FROM `%s.condition_occurrence`
WHERE REGEXP_CONTAINS(condition_source_value, r'^[A-Z][0-9]')
  AND person_id IN (%s)
GROUP BY icd3
HAVING n_case >= %d
ORDER BY n_case DESC
LIMIT %d
", WORKSPACE_CDR, EUR_SUBQ_STR, MIN_PHEWAS_CASE, MAX_PHEWAS_CODE)

code_freq <- bq_table_download(
  bq_project_query(GOOGLE_PROJECT, SQL_CODE_FREQ),
  bigint = "integer64"
)
setDT(code_freq)
cat(sprintf("  Three-character code groups analysed: %d\n", nrow(code_freq)))

# Stage 2: code x person matrix for the analysed codes (BigQuery)
target_codes <- code_freq$icd3
codes_str    <- paste0("'", target_codes, "'", collapse = ",")

SQL_CODE_MATRIX <- sprintf("
SELECT
  person_id,
  SUBSTR(condition_source_value, 1, 3) AS icd3,
  1 AS has_code
FROM `%s.condition_occurrence`
WHERE SUBSTR(condition_source_value, 1, 3) IN (%s)
  AND person_id IN (%s)
GROUP BY person_id, icd3
", WORKSPACE_CDR, codes_str, EUR_SUBQ_STR)

code_matrix_long <- bq_table_download(
  bq_project_query(GOOGLE_PROJECT, SQL_CODE_MATRIX),
  bigint = "integer64"
)
setDT(code_matrix_long)
# integer64 -> standard types (for setnafill/merge compatibility)
code_matrix_long[, person_id := as.numeric(person_id)]
code_matrix_long[, has_code  := as.integer(has_code)]

# long -> wide
code_matrix <- dcast(code_matrix_long, person_id ~ icd3,
                     value.var = "has_code", fill = 0L)
cat(sprintf("  code matrix: %d persons x %d codes\n",
            nrow(code_matrix), ncol(code_matrix) - 1))

# merge into the analysis data (unify the person_id type)
dat[, person_id := as.numeric(person_id)]
dat_pw <- merge(dat, code_matrix, by = "person_id", all.x = TRUE)

# NA -> 0 (code absent = non-case); integer columns, so setnafill works
code_cols <- names(code_matrix)[-1]  # excluding person_id
setnafill(dat_pw, fill = 0L, cols = code_cols)
cat(sprintf("  dat_pw: %d persons x %d codes\n", nrow(dat_pw), length(code_cols)))
# merge diagnostics
n_matched  <- dat_pw[!is.na(get(code_cols[1])), .N]
na_pct     <- 100 * mean(is.na(dat_pw[[code_cols[1]]]))
n_case_ex  <- sum(dat_pw[[code_cols[1]]] == 1L, na.rm = TRUE)
cat(sprintf("  merge check -- matched persons: %d, NA fraction: %.1f%%, cases for the first code: %d\n",
            n_matched, na_pct, n_case_ex))

# ── PheWAS logistic regression ──────────────────────────────────────────────────
cat("\nRunning PheWAS logistic regressions...\n")

base_covars  <- c("age_current", "sex_male", pc_cols)
base_covars  <- base_covars[base_covars %in% names(dat_pw)]
base_formula <- paste(base_covars, collapse = " + ")

run_phewas_one <- function(icd3_code) {
  col_vals <- dat_pw[[icd3_code]]
  if (any(is.na(col_vals))) return(NULL)   # skip if NAs remain
  n_case <- sum(col_vals == 1L)
  if (n_case < MIN_PHEWAS_CASE) return(NULL)

  out <- vector("list", 2L)
  for (j in 1:2) {
    prs_col <- c("AD_PRS_z", "SCZ_PRS_z")[j]
    f   <- as.formula(sprintf("`%s` ~ %s + %s", icd3_code, prs_col, base_formula))
    fit <- tryCatch(
      glm(f, data = dat_pw, family = binomial(),
          control = glm.control(maxit = 25, epsilon = 1e-6)),
      error   = function(e) NULL,
      warning = function(w) tryCatch(
        suppressWarnings(glm(f, data = dat_pw, family = binomial(),
                             control = glm.control(maxit = 25))),
        error = function(e2) NULL
      )
    )
    if (is.null(fit)) next
    cf <- tryCatch(coef(summary(fit))[prs_col, , drop = FALSE], error = function(e) NULL)
    if (is.null(cf) || nrow(cf) == 0) next
    # confint.default: Wald CI (fast) -- ~100x faster than profile-likelihood confint()
    ci <- tryCatch(confint.default(fit, prs_col, level = 0.95), error = function(e) c(NA, NA))
    out[[j]] <- data.table(
      icd3 = icd3_code, prs = prs_col,
      n_eur = nrow(dat_pw), n_case = n_case,
      OR = exp(cf[, "Estimate"]), CI_lo = exp(ci[1]), CI_hi = exp(ci[2]),
      P  = cf[, "Pr(>|z|)"]
    )
  }
  rbindlist(out[lengths(out) > 0], use.names = TRUE)
}

total_codes  <- length(code_cols)
results_list <- vector("list", total_codes)
cat(sprintf("  codes analysed: %d (progress printed every 100 codes)\n", total_codes))

for (i in seq_along(code_cols)) {
  if (i %% 100 == 0)
    cat(sprintf("  progress: %d / %d (%.0f%%) -- %s\n",
                i, total_codes, 100*i/total_codes, format(Sys.time(), "%H:%M:%S")))
  results_list[[i]] <- run_phewas_one(code_cols[i])
}

phewas_dt <- rbindlist(
  Filter(function(x) is.data.table(x) && nrow(x) > 0, results_list),
  use.names = TRUE, fill = TRUE
)
cat(sprintf("  combined: %d rows, prs column type: %s\n", nrow(phewas_dt), class(phewas_dt$prs)[1]))

if (nrow(phewas_dt) == 0) {
  # no results -- print diagnostics and save an empty file
  cat("  WARNING: PheWAS returned 0 rows. run_phewas_one returned NULL for every code.\n")
  cat(sprintf("  first code '%s' NA fraction: %.1f%%\n",
              code_cols[1], 100 * mean(is.na(dat_pw[[code_cols[1]]]))))
  cat(sprintf("  first code case count: %d\n", sum(dat_pw[[code_cols[1]]] == 1L, na.rm=TRUE)))
  empty_dt <- data.table(icd3=character(), prs=character(), n_eur=integer(),
                          n_case=integer(), OR=double(), CI_lo=double(),
                          CI_hi=double(), P=double())
  fwrite(empty_dt, file.path(WORK_DIR, "01_phewas_results.tsv"), sep="\t")
  stop("No PheWAS results -- check the diagnostics printed above.")
}

# make sure the prs column is atomic (not a list)
phewas_dt[, prs          := as.character(prs)]
phewas_dt[, icd3         := as.character(icd3)]

# multiple-testing correction (separately for each PRS)
phewas_dt[, P_bonf := p.adjust(P, method = "bonferroni"), by = "prs"]
phewas_dt[, P_fdr  := p.adjust(P, method = "BH"),         by = "prs"]
phewas_dt[, neg_log10_P := -log10(pmax(P, 1e-300))]

# ICD-10 chapter -> organ-system category
icd_chapter <- function(code) {
  fcase(
    code < "B99", "Infectious (A-B)",
    code < "D50", "Neoplasms (C-D0)",
    code < "E00", "Blood (D5-D8)",
    code < "F00", "Endocrine/metabolic (E)",
    code < "G00", "Mental/behavioural (F)",
    code < "H00", "Nervous system (G)",
    code < "I00", "Eye/ear (H)",
    code < "J00", "Circulatory (I)",
    code < "K00", "Respiratory (J)",
    code < "L00", "Digestive (K)",
    code < "M00", "Skin (L)",
    code < "N00", "Musculoskeletal (M)",
    code < "O00", "Genitourinary (N)",
    code < "Q00", "Pregnancy/perinatal (O-P)",
    code < "R00", "Congenital (Q)",
    code < "S00", "Symptoms/signs (R)",
    code < "V00", "Injury (S-T)",
    default       = "Other (V-Z)"
  )
}
phewas_dt[, chapter := icd_chapter(icd3)]

# ICD-10 chapter order for plotting
chapter_order <- c("Mental/behavioural (F)", "Nervous system (G)", "Endocrine/metabolic (E)", "Circulatory (I)",
                   "Musculoskeletal (M)", "Digestive (K)", "Neoplasms (C-D0)", "Infectious (A-B)",
                   "Respiratory (J)", "Genitourinary (N)", "Blood (D5-D8)", "Skin (L)",
                   "Eye/ear (H)", "Symptoms/signs (R)", "Injury (S-T)", "Other (V-Z)",
                   "Congenital (Q)", "Pregnancy/perinatal (O-P)")
phewas_dt[, chapter := factor(chapter, levels = chapter_order)]

fwrite(phewas_dt[order(prs, P)],
       file.path(WORK_DIR, "01_phewas_results.tsv"), sep = "\t")
cat(sprintf("  PheWAS: %d tests done\n", nrow(phewas_dt)))

# summary of significant results
sig_bonf <- phewas_dt[P_bonf < ALPHA_PHEWAS]
sig_fdr   <- phewas_dt[P_fdr  < ALPHA_PHEWAS]
cat(sprintf("  Bonferroni significant: %d | FDR significant: %d\n",
            nrow(sig_bonf), nrow(sig_fdr)))
if (nrow(sig_bonf) > 0) {
  cat("  Bonferroni-significant results:\n")
  print(sig_bonf[order(P), .(prs, icd3, chapter, n_case,
                              OR=round(OR,3), P=sprintf("%.2e", P),
                              P_bonf=sprintf("%.2e", P_bonf))][1:min(.N, 20)])
}
fwrite(sig_bonf, file.path(WORK_DIR, "02_phewas_sig_bonferroni.tsv"), sep = "\t")
fwrite(sig_fdr,  file.path(WORK_DIR, "03_phewas_sig_fdr.tsv"),        sep = "\t")

# ── Manhattan plot ──────────────────────────────────────────────────────────
cat("\nDrawing Manhattan plots...\n")

n_tests     <- nrow(phewas_dt) / 2   # two PRSs, so divide to get the number of codes
bonf_thresh <- -log10(ALPHA_PHEWAS / n_tests)
fdr_sig     <- phewas_dt[P_fdr < ALPHA_PHEWAS]
fdr_thresh  <- if (nrow(fdr_sig) > 0) -log10(max(fdr_sig$P)) else bonf_thresh - 1

# order codes on the x axis by chapter
phewas_dt[, code_idx := .I]  # simple order; chapter ordering is done below

for (prs_var in c("AD_PRS_z", "SCZ_PRS_z")) {
  pw_sub <- phewas_dt[prs == prs_var][order(chapter, icd3)]
  pw_sub[, x_pos := .I]

  prs_label <- ifelse(prs_var == "AD_PRS_z", "AD PRS", "SCZ PRS")

  # chapter midpoints (for x-axis labels)
  chap_mid <- pw_sub[, .(mid = mean(x_pos)), by = chapter]

  n_chapters <- pw_sub[, uniqueN(chapter)]
  pal <- rep(c("#1d4ed8","#64748b"), ceiling(n_chapters / 2))[1:n_chapters]
  chap_cols <- setNames(pal, levels(pw_sub$chapter)[levels(pw_sub$chapter) %in% pw_sub$chapter])

  p_mht <- ggplot(pw_sub, aes(x = x_pos, y = neg_log10_P, colour = chapter)) +
    geom_point(size = 1.2, alpha = 0.7) +
    geom_hline(yintercept = bonf_thresh, linetype = "dashed",
               colour = "red", linewidth = 0.5) +
    geom_hline(yintercept = fdr_thresh,  linetype = "dotted",
               colour = "orange", linewidth = 0.5) +
    {if (nrow(pw_sub[neg_log10_P > bonf_thresh]) > 0)
       ggrepel::geom_text_repel(
         data = pw_sub[neg_log10_P > bonf_thresh],
         aes(label = icd3), size = 2.8, max.overlaps = 30, force = 2)} +
    scale_x_continuous(breaks = chap_mid$mid, labels = chap_mid$chapter) +
    scale_colour_manual(values = chap_cols, guide = "none") +
    labs(
      title    = sprintf("PheWAS Manhattan — %s", prs_label),
      subtitle = sprintf("Red dashed: Bonferroni (P<%.1e) | orange dotted: FDR %.0f%%",
                         ALPHA_PHEWAS/nrow(pw_sub), ALPHA_PHEWAS * 100),
      x        = "ICD-10 chapter",
      y        = "-log₁₀(P)"
    ) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          plot.title   = element_text(face = "bold"))

  ggsave(file.path(WORK_DIR, sprintf("04_phewas_manhattan_%s.pdf",
                                     sub("_z$","",prs_var))),
         p_mht, width = 16, height = 6)
  cat(sprintf("  saved: 04_phewas_manhattan_%s.pdf\n", prs_var))
}

# ── GCS upload ──────────────────────────────────────────────────────────────────
cat("\nUploading to GCS...\n")
upload_files <- list.files(WORK_DIR, pattern = "\\.(tsv|pdf)$", full.names = TRUE)
for (f in upload_files)
  system2("gsutil", c("cp", f, paste0(WORKSPACE_BUCKET, "/phewas/")))
cat(sprintf("  uploaded: %d files -> %s/phewas/\n", length(upload_files), WORKSPACE_BUCKET))

cat(sprintf("\n=== [11h] done: %s ===\n", format(Sys.time())))
