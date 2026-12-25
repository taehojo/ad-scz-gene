# Aggregate results

These are summary-level outputs only; nothing here is individual-level. Each folder is written by the scripts listed. The tables and figures the files support are listed in `MANIFEST.tsv` and the [reproducibility notes](../docs/REPRODUCIBILITY_NOTES.md).

| Folder | Written by | Main files → manuscript |
|---|---|---|
| `ldsc/` | 02, 02b, 02c, 02d, 02e | `AD_SCZ_rg*.log`, `AD_h2.log`, `SCZ_h2.log`, Kunkle/Wightman runs, `AD_SCZ_rg_no_APOE.tsv` (*APOE* region excluded) → §3.1, Table S4 |
| `extended_rg/` | 13e | `extended_rg_computed.tsv`, `rg_comparative.tsv`: genetic correlations of AD with MDD, PD and ASD from an earlier run with constrained intercepts. Not reported; the reported free-intercept estimates are in `genomic_sem/` |
| `s_ldsc/` | 03, 03b | `{AD,SCZ}_baseline.results` (and `_noMHC`) → Table S5 |
| `lava/` | 05 | `LAVA_local_rg_all.tsv` (bivariate tests), `LAVA_univ.tsv` (univariate tests), `LAVA_locus_status.tsv` (outcome of every LD block) → Table 3, Figure 1 |
| `magma/` | 09, 09e, 09h | `{AD,SCZ}_genes.genes.out.txt`, `{AD,SCZ}_gene_pval.tsv`, `shared_genes.tsv` (the 29 genes) → Table 4, Figure 2 |
| `magma/shared_gene_analysis/` | 09b, 09g, 09h, 09i, 09k | `01_shared_genes_annotated.tsv`, `03_enrich_*.tsv` (Table S13), `gwas_catalog_novelty_TIERED_2026-12-24.tsv` (Table 4 tiers, Table S6), `gwas_catalog_novelty_ENTRIES_2026-12-24.tsv` (every matching Catalog entry, counted or not, with the reason), `29gene_hypergeometric_enrichment.tsv`, `block_permutation_enrichment_1M.tsv` (primary overlap test), `cluster_preserving_enrichment.tsv` (two supporting overlap tests) → §3.4, §3.7 |
| `magma/shared_gene_analysis_nomhc/` | 09b2 | MHC-excluded over-representation results |
| `magma/geneset_competitive/` | 09f | MAGMA competitive gene-set results → Table S13. The KEGG gene-set file that 09f builds is not redistributed (see the [reproducibility notes](../docs/REPRODUCIBILITY_NOTES.md)) |
| `magma/wightman_sensitivity/` | 09j | Wightman 2021 MAGMA results and summary |
| `susie_coloc/` | 06, 06e, 06f, 13m | `coloc_AD_loci.tsv`, `coloc_SCZ_loci.tsv` (coloc.abf at every locus; `scan_step` 1, lead SNPs from clumping; 2, loci outside those windows), `coloc_H4_candidates.tsv` (PP.H4 > 0.5) and `coloc_scan_locus_status.tsv` (outcome of every lead SNP) → Table 2; `coloc_susie_*.tsv` (coloc.susie and SuSiE credible sets) and `susie_ld_diagnostic.tsv` → §3.5, Table S15; `coloc_prior_sensitivity.tsv` (PP.H4 at other priors) → §3.5 |
| `coloc/` | 13a, 13g, 13h | `coloc_results_CANONICAL.tsv` (gene-centered windows at ACE and chr17q21.31, *TMEM106B*, *ERC2* and other candidate regions) → §3.5, Table S15; `coloc_17q21_window_sensitivity_FIXED.tsv` (window widths) and `coloc_wightman_sensitivity_17q21.tsv` (Wightman 2021 AD GWAS) → Table S15; `coloc_wightman_table2_loci.tsv` (the same check at every lead SNP of Table 2) → Table 2 |
| `mapt_r1/` | 13k, 13l | **R1** chr17q21.31 diagnostics A–E (13k) and the comparison of the H1/H2 tag with the most strongly associated variants, F (13l) → Table S15, Figure 3B, Figure S2. The three variant-level files (`E_regional_AD.tsv`, `E_regional_SCZ.tsv`, `E_conditional_hm3.tsv`) are not in the repository, because the terms of use of the source GWAS do not allow re-posting; script 13k writes them again from the downloaded summary statistics |
| `lcm/` | 07, 07b | `CAUSE_summary.tsv`, `CAUSE_q_eta_summary.tsv` (variants LD-pruned at r² < 0.01) and `CAUSE_summary_r2_0.1.tsv` (looser threshold) → §3.6, Table S7 |
| `mr/` | 08, 08b, 08c, 08d | `MR_results_R1_with_CI.tsv` (reported, Table S7), `MR_results_MHC_excluded_sensitivity.tsv`, MR-PRESSO outlier test of every instrument (`MR_PRESSO_outlier_test*.tsv`) and its check with a second seed (`MR_PRESSO_seed_check.tsv`), Steiger/LOO, `MR_instrument_flow.tsv` (variants left after each step of the instrument selection), `MR_AD_to_SCZ_without_steiger_filter.tsv`. `MR_results.tsv` is the output of the first submission |
| `twas/` | 12a, 12c, 12d | `twas_shared_genes.tsv` (144 genes, 13 brain tissues) → Table S2; `twas_overlap_hypergeometric.tsv` and `twas_overlap_hypergeometric_with_whole_blood.tsv` → §3.7; `model_variant_coverage.tsv` (share of the model variants found in each GWAS) → §2.6; S-PrediXcan and S-MultiXcan results of all genes. The `*_brain_only_sensitivity.tsv` files are the same analysis under its working name: 12d writes them and then copies them to the canonical file names |
| `smr_heidi/` | run_smr_* , summarize_smr_heidi.py | `*.smr` per locus/trait/QTL type, `smr_heidi_summary.tsv` → Table S8, Figure 3C |
| `mixer/replicates/` | mixer_20replicate_official_ref.sh | per-replicate fit JSONs (seeds 1001–1020) and `AD_vs_SCZ_20rep_fit_combined.csv` (one row per replicate, from MiXeR's `mixer_figures.py two`; mean ± SD reported) → Table S9, Figure S1 |
| `sc_ldsc/` | 10b, 10b2, 10d, 10e | `bryois_lvl5_all.tsv` (265 cell types, with the one-sided coefficient P and FDR used as the cell-type test; Table S10, Figure 4); `bryois_lvl5/` (per-cell-type LDSC `.results` and `.log`); `bryois_lvl5_jackknife/` (delete values); `R1_tau_star_difference_all265.tsv`, `R1_tau_star_jackknife15.tsv` (Tables S11, S16); `R1_human_hpa_magma_celltype.tsv` (Table S16) |
| `genomic_sem/` | 14, 14b–14g | `gsem_ldsc_matrix.tsv`, `gsem_ldsc_sampling_covariance.tsv` and `gsem_rg_difference_tests.tsv` (14g; log `5trait_ldsc_ldsc.log`): genetic covariances and correlations of the five traits → §3.1, Table S3; `gsem_fit_indices.tsv` and `gsem_parameter_estimates.tsv` (14g): all models of Table S12, including the unconstrained one; `gsem_unconstrained_stopping_points.tsv` (14g): refits of the unconstrained model after very small changes of the input; `m4_fixed_variance_sensitivity.tsv` (14f): the seven settings of the two fixed variances → §3.10, Table S12. The other files are the outputs of 14 and 14b–14e. M4 in the code is M3 in Table S12, M4-fixed is M3-fixed and M4-direct is M3-direct; M3 in the code, with AD loading on both factors, is no longer in the paper |
| `aou/` | 11e, 11g, 11h, 11i, 11h2, 11j | All of Us aggregate exports → Table S14, Table S17; `power_and_relative_risk.tsv` → §3.12, §4 (see below) |
| `_superseded_first_submission/` | 05, 06, 07, 07b, 08c, 09g, 12c, 12d, 13a, 13g, 13h, 14c, 14d (first-submission code) | Result files of the first submission that the corrected code has replaced (see below). They are kept for comparison and support no table or figure of the revised manuscript |

## Status after the R1 code corrections (2026-12-15)

The corrections are described in the [reproducibility notes](../docs/REPRODUCIBILITY_NOTES.md). Every result file written by a corrected script has been regenerated with the corrected code. The console output of the reruns is in `logs/R1_rerun/`. The numbers below are those of 2026-12-15 and 2026-12-22; where a file was written again on 2026-12-24, the last list of this section gives the present numbers.

**Regenerated with the corrected code**

- `sc_ldsc/bryois_lvl5_all.tsv` (10b `--parse-only`): coefficient test; AD 0 of 265 and SCZ 50 of 265 cell types at FDR < 5%.
- `sc_ldsc/R1_tau_star_jackknife15.tsv`, `sc_ldsc/R1_tau_star_difference_all265.tsv` (10d).
- `magma/shared_gene_analysis/block_permutation_enrichment_1M.tsv` (09i, Python 3.13.3 and numpy 2.2.5): GRCh37 blocks of Berisa & Pickrell; genes placed by Entrez ID (MAGMA) or Ensembl ID (TWAS). Empirical P = 0.054 (MAGMA), 0.066 (S-PrediXcan) and 0.083 (S-MultiXcan). The table also gives the number of units, of blocks holding genes and of single-gene units.
- `susie_coloc/coloc_AD_loci.tsv`, `coloc_SCZ_loci.tsv`, `coloc_H4_candidates.tsv`, `coloc_scan_locus_status.tsv` (06): coloc.abf at all 62 AD-lead and 153 SCZ-lead loci outside the MHC. The first submission tested 43 and 91 of them; its results at these 134 loci are reproduced exactly. Seven lead SNPs at five loci have PP.H4 > 0.5 (Table 2); the one that is new is rs4292 at ACE (PP.H4 0.986). The three lead SNPs whose windows overlap the MHC are listed in `coloc_scan_locus_status.tsv` as not tested.
- `susie_coloc/coloc_susie_H4_verified.tsv` (06), `coloc_susie_credible_sets.tsv`, `coloc_susie_all_pairs.tsv`, `coloc_susie_sets_before_purity_filter.tsv` (06e): SuSiE converges for both traits at all seven lead SNPs. coloc.susie gives a result at ACE (PP.H4 0.982 for the AD credible set that holds rs4292) and at chr16p11.2 (PP.H3 0.56, PP.H4 0.44). At chr17q21.31, chr2 and chr11, at least one trait has no credible set that passes the purity filter, so there is no coloc.susie result.
- `susie_coloc/susie_ld_diagnostic.tsv` (06f): 5.4–9.0% of the variants are flagged in the seven windows (4.6% is expected when the LD matrix fits the summary statistics exactly).
- `coloc/coloc_results_CANONICAL.tsv` (13a): gene-centered windows; ACE PP.H4 0.986. The chr17q21.31 window was corrected on 2026-12-22 (see below).
- `coloc/coloc_17q21_window_sensitivity_FIXED.tsv` (13g): PP.H4 0.561–0.911 over six window widths.
- `coloc/coloc_wightman_sensitivity_17q21.tsv` (13h): PP.H4 0.259 and 0.317 in the two lead-SNP windows. The gene-centered window was corrected on 2026-12-22 (see below).
- `lava/LAVA_local_rg_all.tsv`, `LAVA_univ.tsv`, `LAVA_locus_status.tsv` (05): regenerated with the GRCh37 blocks (run ended 2026-12-16). 1,703 blocks; 10 MHC blocks excluded; 994 bivariate tests, 3 of them without a valid estimate; Bonferroni threshold 0.05/994 = 5.03e-5. One block is significant: LOC706, chr6:112,345,014–114,220,833 (rho −0.943, P 4.52e-5). None of the five blocks of the first submission is significant in this run. The run was interrupted once and continued from its checkpoint; the seed is set for each block, so this does not affect the results.

**Label corrected, values unchanged**

- `mapt_r1/B_kriging_ld_mismatch.tsv` (13k): the 1000 Genomes EUR panel used here holds 489 individuals (the number of rows of its `.fam` file). The label of this table, and the comment in 13k, said 503.

**Not affected**

- `mapt_r1/` (13k): the LD matrix was already ordered and sign-aligned in that script.
- All other folders.

**Corrected or added on 2026-12-22**

- `lcm/CAUSE_summary.tsv`, `CAUSE_q_eta_summary.tsv` (07, 07b): CAUSE on LD-pruned variants (r² < 0.01). SCZ → AD: 3,073 variants, P = 0.093, γ = 0.024. AD → SCZ: 1,701 variants, P = 0.21, γ = 0.033. `CAUSE_summary_r2_0.1.tsv` holds the same analysis at r² < 0.1 (P = 0.043 and 0.28).
- `coloc/coloc_results_CANONICAL.tsv` (13a): the gene-centered chr17q21.31 window is now at its GRCh38 position (chr17:44.81–47.31 Mb; PP.H4 0.906, PP.H3 0.094). *TMEM106B* (PP.H4 0.017) and *ERC2* (0.010) were added; the paper does not use them.
- `coloc/coloc_wightman_sensitivity_17q21.tsv` (13h): PP.H4 0.246 in the corrected gene-centered window.
- New files: `ldsc/AD_SCZ_rg_no_APOE.tsv` (02e), `magma/shared_gene_analysis/cluster_preserving_enrichment.tsv` (09k), `mapt_r1/F_*.tsv` (13l), `susie_coloc/coloc_prior_sensitivity.tsv` (13m) and `aou/power_and_relative_risk.tsv` (11j).
- Removed: `drug_targets/` (13b). The analysis is no longer part of the paper; its script and output are in release v1.0.1.

**Corrected or added on 2026-12-24**

- `twas/` (12a, 12c, 12d): variants matched to the models by position and both alleles. 144 genes have FDR < 5% in both traits (S-PrediXcan, 13 brain tissues; 105 before), 115 with S-MultiXcan (87) and 167 with whole blood (124). 91% of the model variants of the brain tissues are found in the AD GWAS (52% before) and 84% in the SCZ GWAS.
- `magma/shared_gene_analysis/block_permutation_enrichment_1M.tsv` (09i) and `cluster_preserving_enrichment.tsv` (09k): rerun with the new TWAS genes (18,277 genes in 1,591 units). LD-block test: P = 0.049 (S-PrediXcan) and 0.064 (S-MultiXcan). Block move: 0.0019 and 0.0048. Circular shift: 5 × 10⁻⁵ for both. The MAGMA rows did not change.
- `susie_coloc/` (06, 06e, 06f, 13m): 8 AD and 40 SCZ loci outside the windows of the first scan were added; the results of the 215 loci tested before did not change. Ten lead SNPs at six loci have PP.H4 > 0.5. The new ones are rs602602 at *ADAM10* (PP.H4 0.954), rs199456 near *NSF* at chr17q21.31 (0.881) and rs11692435 at chr2:98 Mb (0.785). coloc.susie now also gives a result near *NSF* (PP.H4 0.806). The LD diagnostic flags 5.4–9.2% of the variants in the ten windows.
- `coloc/coloc_wightman_table2_loci.tsv` (13h): PP.H4 with the Wightman et al. AD GWAS is 0.858 at *ACE*, 0.952 at *ADAM10* and 0.965 near *NSF*; it is 0.259 and 0.317 in the other two chr17q21.31 windows and at most 0.160 at the other loci.
- `mr/` (08b, 08c, 08d): MR-PRESSO with 50,000 simulated distributions. SCZ → AD: 3 outliers, β = 0.031 (−0.0001 to 0.062), P = 0.053; without the MHC, β = 0.034 (0.002 to 0.066), P = 0.037.
- `magma/shared_gene_analysis/gwas_catalog_novelty*.tsv` (09g): the tiers are now written by the script. Confirmed for both traits, 8 genes; for AD only, 4; for SCZ only, 3; for neither, 14 (11 of these are listed for one trait at the locus level).
- `genomic_sem/` (14, 14b–14g), rerun from newly downloaded MDD, PD and ASD summary statistics: all saved result files were reproduced. New files: `gsem_*.tsv` (14g), `m4_fixed_variance_fit.tsv` (14e) and `m4_fixed_variance_sensitivity.tsv` (14f).
- `aou/power_and_relative_risk.tsv` (11j): the expected cross-trait effect now depends on both heritabilities. Power is 25–61% for the AD score and 6–9% for the SCZ score (18% and 12% before).

**Kept from the first submission: `_superseded_first_submission/`**

These files were written by the code of the first submission and are not used by the revised manuscript.

| File | Script | What was wrong |
|---|---|---|
| `susie_coloc/coloc_AD_loci.tsv`, `coloc_SCZ_loci.tsv`, `coloc_H4_candidates.tsv` | 06 | Loci whose window held an rsID listed on more than one row of the AD file were skipped without a message (19 AD-lead and 62 SCZ-lead loci). The values in these files are correct for the loci they list; the SCZ file also lists two loci in MHC windows, which the manuscript excludes |
| `coloc/coloc_results_CANONICAL.tsv` | 13a | Variant merge lost the variants with the opposite allele order in the two studies; `min_P_*` and lead SNPs were chosen by text comparison; the chr17q21.31 window used GRCh37 positions as GRCh38 positions |
| `coloc/coloc_17q21_window_sensitivity_FIXED.tsv` | 13g | Same merge |
| `coloc/coloc_wightman_sensitivity_17q21.tsv` | 13h | Same merge and same window |
| `lava/LAVA_local_rg_all.tsv`, `LAVA_univ.tsv` | 05 | The blocks were GRCh38 boundaries applied to a GRCh37 panel |
| `lcm/CAUSE_summary.tsv`, `CAUSE_q_eta_summary.tsv` | 07, 07b | No LD pruning: every variant with P < 10⁻³ in the exposure GWAS was used, although CAUSE assumes independent variants |
| `twas/twas_shared_genes.tsv`, `twas_overlap_hypergeometric.tsv` | 12c, 12d | AD variants whose effect allele is the reference allele were not matched to the models, so about half of the model variants were missing for AD |
| `mr/MR_results_MHC_excluded_sensitivity.tsv` | 08c | MR-PRESSO without a seed and with 1,000 simulated distributions, too few for its outlier test |
| `magma/shared_gene_analysis/gwas_catalog_novelty_TIERED_2026-07-04.tsv` | 09g | Entries of *KCTD13-DT* and *TSBP1-AS1* were counted for *KCTD13* and *TSBP1*, a former symbol of *FIMP1* was missed, and one P value above 5 × 10⁻⁸ was counted |
| `genomic_sem/14c_verify_run.log`, `5trait_ldsc_verify_ldsc.log`, `M1_AD_loading_free_loadings.csv`, `M1_constrained_AD_loading0_loadings.csv` | 14c, 14d | Run of 2026-06-17 with the case counts of other GWAS (AD 87,163 of 762,917; PD 37,688 of 482,730; ASD 11,986 of 46,350). The fit indices of M1 and M2 are the same, because they do not depend on the scale; the unstandardized estimates differ |

The LD diagnostic of the first submission is kept next to the corrected one, as `susie_coloc/susie_ld_diagnostic_UNALIGNED_superseded.tsv` (LD matrix not in the order of the z-scores; alleles not aligned to the panel).

## `aou/`

These tables were exported from the All of Us Researcher Workbench (Controlled Tier, CDR v8) under the AoU Data and Statistics Dissemination Policy. No cell describes 1–20 participants, and no such count can be derived from other cells. Every count column in these files was re-checked before release.

- `cross_prediction_main.tsv`, `sensitivity_age.tsv`, `sensitivity_sex.tsv`, `prs_decile_analysis.tsv`: from 11e
- `03_cox_results.tsv`: from 11g
- `01_phewas_results.tsv`, `02_phewas_sig_bonferroni.tsv`, `03_phewas_sig_fdr.tsv`: from 11h (codes with at least 50 cases)
- `04_phewas_manhattan_{AD,SCZ}_PRS.pdf`: redrawn from `01_phewas_results.tsv` by 11h2. The PDFs made in the workspace could not render the category labels.
- `rev_01_descriptives_export.tsv`, `rev_02_logistic_sensitivity_export.tsv`, `rev_03_cox_delayed_entry_export.tsv`: from 11i (masked exports)
- `rev_sessionInfo.txt`: R session of the AoU run
- `power_and_relative_risk.tsv`: from 11j, computed outside the Workbench from the values in `cross_prediction_main.tsv` and published heritabilities

The text labels in these tables (model labels, ICD-10 chapter names) were translated to English with an exact string map, and the AoU scripts were changed to produce the same labels. No numeric value was changed.
