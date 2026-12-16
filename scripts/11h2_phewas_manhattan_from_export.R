#!/usr/bin/env Rscript
# 11h2_phewas_manhattan_from_export.R
# Redraws the PheWAS Manhattan plots locally from the exported aggregate table
# results/aou/01_phewas_results.tsv (one row per ICD-10 code x PRS; every code has
# >= 50 cases). The plotting code is the Manhattan-plot block of 11h_aou_phewas.R,
# unchanged except for reading the exported table instead of the in-workspace object.
#
# Why: the PDFs written inside the AoU workspace used category labels that the
# workspace fonts could not render. Labels are now English (see 11h), and this script
# reproduces the figures from the aggregate output without workspace access.
#
# Run: Rscript scripts/11h2_phewas_manhattan_from_export.R
# Output: results/aou/04_phewas_manhattan_{AD,SCZ}_PRS.pdf

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
source("C:/AD_Schizo/config.R")
AOU_DIR <- file.path(BASE_DIR, "results", "aou")
ALPHA_PHEWAS <- 0.05   # as in config_aou.R

phewas_dt <- fread(file.path(AOU_DIR, "01_phewas_results.tsv"))
chapter_order <- c("Mental/behavioural (F)", "Nervous system (G)", "Endocrine/metabolic (E)", "Circulatory (I)",
                   "Musculoskeletal (M)", "Digestive (K)", "Neoplasms (C-D0)", "Infectious (A-B)",
                   "Respiratory (J)", "Genitourinary (N)", "Blood (D5-D8)", "Skin (L)",
                   "Eye/ear (H)", "Symptoms/signs (R)", "Injury (S-T)", "Other (V-Z)",
                   "Congenital (Q)", "Pregnancy/perinatal (O-P)")
stopifnot(all(phewas_dt$chapter %in% chapter_order))
phewas_dt[, chapter := factor(chapter, levels = chapter_order)]

# ── Manhattan plot (same as 11h_aou_phewas.R) ──────────────────────────────────
n_tests     <- nrow(phewas_dt) / 2   # two PRSs, so divide to get the number of codes
bonf_thresh <- -log10(ALPHA_PHEWAS / n_tests)
fdr_sig     <- phewas_dt[P_fdr < ALPHA_PHEWAS]
fdr_thresh  <- if (nrow(fdr_sig) > 0) -log10(max(fdr_sig$P)) else bonf_thresh - 1

for (prs_var in c("AD_PRS_z", "SCZ_PRS_z")) {
  pw_sub <- phewas_dt[prs == prs_var][order(chapter, icd3)]
  pw_sub[, x_pos := .I]
  prs_label <- ifelse(prs_var == "AD_PRS_z", "AD PRS", "SCZ PRS")
  chap_mid <- pw_sub[, .(mid = mean(x_pos)), by = chapter]
  n_chapters <- pw_sub[, uniqueN(chapter)]
  pal <- rep(c("#1d4ed8","#64748b"), ceiling(n_chapters / 2))[1:n_chapters]
  chap_cols <- setNames(pal, levels(pw_sub$chapter)[levels(pw_sub$chapter) %in% pw_sub$chapter])

  p_mht <- ggplot(pw_sub, aes(x = x_pos, y = neg_log10_P, colour = chapter)) +
    geom_point(size = 1.2, alpha = 0.7) +
    geom_hline(yintercept = bonf_thresh, linetype = "dashed", colour = "red", linewidth = 0.5) +
    geom_hline(yintercept = fdr_thresh,  linetype = "dotted", colour = "orange", linewidth = 0.5) +
    {if (nrow(pw_sub[neg_log10_P > bonf_thresh]) > 0)
       ggrepel::geom_text_repel(
         data = pw_sub[neg_log10_P > bonf_thresh],
         aes(label = icd3), size = 2.8, max.overlaps = 30, force = 2)} +
    scale_x_continuous(breaks = chap_mid$mid, labels = chap_mid$chapter) +
    scale_colour_manual(values = chap_cols, guide = "none") +
    labs(title    = sprintf("PheWAS Manhattan — %s", prs_label),
         subtitle = sprintf("Red dashed: Bonferroni (P<%.1e) | orange dotted: FDR %.0f%%",
                            ALPHA_PHEWAS/nrow(pw_sub), ALPHA_PHEWAS * 100),
         x = "ICD-10 chapter", y = expression(-log[10](P))) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          plot.title   = element_text(face = "bold"))
  out <- file.path(AOU_DIR, sprintf("04_phewas_manhattan_%s.pdf", sub("_z$", "", prs_var)))
  set.seed(1)   # ggrepel label placement
  ggsave(out, p_mht, width = 16, height = 6)
  cat("saved:", out, "\n")
}
