# Aggregate results

These are summary-level outputs only; nothing here is individual-level. Each folder is written by the scripts listed. The tables and figures the files support are listed in `MANIFEST.tsv` and the [reproducibility notes](../docs/REPRODUCIBILITY_NOTES.md).

| Folder | Written by | Main files → manuscript |
|---|---|---|
| `ldsc/` | 02, 02b, 02c, 02d | `AD_SCZ_rg*.log`, `AD_h2.log`, `SCZ_h2.log`, Kunkle/Wightman runs → §3.1, Table S4 |
| `extended_rg/` | 13e | `extended_rg_computed.tsv`, `rg_comparative.tsv` → Table S4 |
| `s_ldsc/` | 03, 03b | `{AD,SCZ}_baseline.results` (and `_noMHC`) → Table S5 |
| `lava/` | 05 | `LAVA_local_rg_all.tsv` (bivariate tests), `LAVA_univ.tsv` (univariate tests), `LAVA_locus_status.tsv` (outcome of every LD block) → Table 1, Figure 1 |
| `magma/` | 09, 09e, 09h | `{AD,SCZ}_genes.genes.out.txt`, `{AD,SCZ}_gene_pval.tsv`, `shared_genes.tsv` (the 29 genes) → Table 2, Figure 2 |
| `magma/shared_gene_analysis/` | 09b, 09g, 09h, 09i | `01_shared_genes_annotated.tsv`, `03_enrich_*.tsv` (Table S13), `gwas_catalog_novelty_TIERED_2026-07-04.tsv` (Table 2 tiers, Table S6), `29gene_hypergeometric_enrichment.tsv`, `block_permutation_enrichment_1M.tsv` |
| `magma/shared_gene_analysis_nomhc/` | 09b2 | MHC-excluded over-representation results |
| `magma/geneset_competitive/` | 09f | MAGMA competitive gene-set results → Table S13. The KEGG gene-set file that 09f builds is not redistributed (see the [reproducibility notes](../docs/REPRODUCIBILITY_NOTES.md)) |
| `magma/wightman_sensitivity/` | 09j | Wightman 2021 MAGMA results and summary |
| `susie_coloc/` | 06, 06e, 06f | `coloc_AD_loci.tsv`, `coloc_SCZ_loci.tsv` (coloc.abf at every lead-SNP locus), `coloc_H4_candidates.tsv` (PP.H4 > 0.5) and `coloc_scan_locus_status.tsv` (outcome of every lead SNP) → Table 3; `coloc_susie_*.tsv` (coloc.susie and SuSiE credible sets) and `susie_ld_diagnostic.tsv` → §3.5, Table S15 |
| `coloc/` | 13a, 13g, 13h | `coloc_results_CANONICAL.tsv` (gene-centered windows at ACE and chr17q21.31) → §3.5; `coloc_17q21_window_sensitivity_FIXED.tsv` (window widths) and `coloc_wightman_sensitivity_17q21.tsv` (Wightman 2021 AD GWAS) → Table S15 |
| `mapt_r1/` | 13k | **R1** chr17q21.31 diagnostics A–E → Table S15, Figure 3B, Figure S2. The three variant-level files (`E_regional_AD.tsv`, `E_regional_SCZ.tsv`, `E_conditional_hm3.tsv`) are not in the repository, because the terms of use of the source GWAS do not allow re-posting; script 13k writes them again from the downloaded summary statistics |
| `lcm/` | 07, 07b | `CAUSE_summary.tsv`, `CAUSE_q_eta_summary.tsv` → Table S7 |
| `mr/` | 08, 08b, 08c, 08d | `MR_results_R1_with_CI.tsv` (reported, Table S7), Steiger/LOO, MHC-excluded |
| `twas/` | 12a, 12c, 12d | `twas_shared_genes.tsv` (105 genes, 13 brain tissues) → Table S2; `twas_overlap_hypergeometric.tsv`; per-tissue S-PrediXcan and S-MultiXcan results. The `*_brain_only_sensitivity.tsv` files are the same analysis under its working name: 12d writes them and then copies them to the canonical file names |
| `smr_heidi/` | run_smr_* , summarize_smr_heidi.py | `*.smr` per locus/trait/QTL type, `smr_heidi_summary.tsv` → Table 4, Table S8, Figure 3C |
| `mixer/replicates/` | mixer_20replicate_official_ref.sh | per-replicate fit JSONs (seeds 1001–1020) and `AD_vs_SCZ_20rep_fit_combined.csv` (one row per replicate, from MiXeR's `mixer_figures.py two`; mean ± SD reported) → Table S9, Figure S1 |
| `sc_ldsc/` | 10b, 10b2, 10d, 10e | `bryois_lvl5_all.tsv` (265 cell types, with the one-sided coefficient P and FDR used as the cell-type test; Table S10, Figure 4); `bryois_lvl5/` (per-cell-type LDSC `.results` and `.log`); `bryois_lvl5_jackknife/` (delete values); `R1_tau_star_difference_all265.tsv`, `R1_tau_star_jackknife15.tsv` (Tables S11, S16); `R1_human_hpa_magma_celltype.tsv` (Table S16) |
| `genomic_sem/` | 14, 14b–14f | model fits, loadings, LRT and M4 re-fit results → Table S12. The seven fits of the M4 sensitivity analysis (14f) were printed by the original run and are not stored as a file (see below) |
| `drug_targets/` | 13b | `drug_target_raw.tsv`, `drug_targets_summary.tsv` → Table S3 |
| `aou/` | 11e, 11g, 11h, 11i, 11h2 | All of Us aggregate exports → Table S14, Table S17 (see below) |
| `_superseded_first_submission/` | 05, 06, 13a, 13g, 13h (first-submission code) | Result files of the first submission that the corrected code has replaced (see below). They are kept for comparison and support no table or figure of the revised manuscript |

## Status after the R1 code corrections (2026-12-15)

The corrections are described in the [reproducibility notes](../docs/REPRODUCIBILITY_NOTES.md). Every result file written by a corrected script has been regenerated with the corrected code, with the one exception given at the end of this section. The console output of the reruns is in `logs/R1_rerun/`.

**Regenerated with the corrected code**

- `sc_ldsc/bryois_lvl5_all.tsv` (10b `--parse-only`): coefficient test; AD 0 of 265 and SCZ 50 of 265 cell types at FDR < 5%.
- `sc_ldsc/R1_tau_star_jackknife15.tsv`, `sc_ldsc/R1_tau_star_difference_all265.tsv` (10d).
- `magma/shared_gene_analysis/block_permutation_enrichment_1M.tsv` (09i, Python 3.13.3 and numpy 2.2.5): GRCh37 blocks of Berisa & Pickrell; genes placed by Entrez ID (MAGMA) or Ensembl ID (TWAS). Empirical P = 0.054 (MAGMA), 0.066 (S-PrediXcan) and 0.083 (S-MultiXcan). The table also gives the number of units, of blocks holding genes and of single-gene units.
- `susie_coloc/coloc_AD_loci.tsv`, `coloc_SCZ_loci.tsv`, `coloc_H4_candidates.tsv`, `coloc_scan_locus_status.tsv` (06): coloc.abf at all 62 AD-lead and 153 SCZ-lead loci outside the MHC. The first submission tested 43 and 91 of them; its results at these 134 loci are reproduced exactly. Seven lead SNPs at five loci have PP.H4 > 0.5 (Table 3); the one that is new is rs4292 at ACE (PP.H4 0.986). The three lead SNPs whose windows overlap the MHC are listed in `coloc_scan_locus_status.tsv` as not tested.
- `susie_coloc/coloc_susie_H4_verified.tsv` (06), `coloc_susie_credible_sets.tsv`, `coloc_susie_all_pairs.tsv`, `coloc_susie_sets_before_purity_filter.tsv` (06e): SuSiE converges for both traits at all seven lead SNPs. coloc.susie gives a result at ACE (PP.H4 0.982 for the AD credible set that holds rs4292) and at chr16p11.2 (PP.H3 0.56, PP.H4 0.44). At chr17q21.31, chr2 and chr11, at least one trait has no credible set that passes the purity filter, so there is no coloc.susie result.
- `susie_coloc/susie_ld_diagnostic.tsv` (06f): 5.4–9.0% of the variants are flagged in the seven windows (4.6% is expected when the LD matrix fits the summary statistics exactly).
- `coloc/coloc_results_CANONICAL.tsv` (13a): gene-centered windows; ACE PP.H4 0.986, chr17q21.31 PP.H3 0.942.
- `coloc/coloc_17q21_window_sensitivity_FIXED.tsv` (13g): PP.H4 0.561–0.911 over six window widths.
- `coloc/coloc_wightman_sensitivity_17q21.tsv` (13h): PP.H4 0.396 in the gene-centered window and 0.259 and 0.317 in the two lead-SNP windows.
- `lava/LAVA_local_rg_all.tsv`, `LAVA_univ.tsv`, `LAVA_locus_status.tsv` (05): regenerated with the GRCh37 blocks (run ended 2026-12-16). 1,703 blocks; 10 MHC blocks excluded; 994 bivariate tests, 3 of them without a valid estimate; Bonferroni threshold 0.05/994 = 5.03e-5. One block is significant: LOC706, chr6:112,345,014–114,220,833 (rho −0.943, P 4.52e-5). None of the five blocks of the first submission is significant in this run. The run was interrupted once and continued from its checkpoint; the seed is set for each block, so this does not affect the results.

**Label corrected, values unchanged**

- `mapt_r1/B_kriging_ld_mismatch.tsv` (13k): the 1000 Genomes EUR panel used here holds 489 individuals (the number of rows of its `.fam` file). The label of this table, and the comment in 13k, said 503.

**Not affected**

- `mapt_r1/` (13k): the LD matrix was already ordered and sign-aligned in that script.
- All other folders.

**Kept from the first submission: `_superseded_first_submission/`**

These files were written by the code of the first submission and are not used by the revised manuscript.

| File | Script | What was wrong |
|---|---|---|
| `susie_coloc/coloc_AD_loci.tsv`, `coloc_SCZ_loci.tsv`, `coloc_H4_candidates.tsv` | 06 | Loci whose window held an rsID listed on more than one row of the AD file were skipped without a message (19 AD-lead and 62 SCZ-lead loci). The values in these files are correct for the loci they list; the SCZ file also lists two loci in MHC windows, which the manuscript excludes |
| `coloc/coloc_results_CANONICAL.tsv` | 13a | Variant merge lost the variants with the opposite allele order in the two studies; `min_P_*` and lead SNPs were chosen by text comparison |
| `coloc/coloc_17q21_window_sensitivity_FIXED.tsv` | 13g | Same merge |
| `coloc/coloc_wightman_sensitivity_17q21.tsv` | 13h | Same merge |
| `lava/LAVA_local_rg_all.tsv`, `LAVA_univ.tsv` | 05 | The blocks were GRCh38 boundaries applied to a GRCh37 panel |

The LD diagnostic of the first submission is kept next to the corrected one, as `susie_coloc/susie_ld_diagnostic_UNALIGNED_superseded.tsv` (LD matrix not in the order of the z-scores; alleles not aligned to the panel).

**Not regenerated**

- `genomic_sem/m4_fixed_variance_sensitivity.tsv` (14f): the script printed the seven fits of the M4 sensitivity analysis and did not save them. It now writes this file, but it was not rerun for R1 because the change does not alter any estimate. The values in Table S12 are those printed by the original run.

## `aou/`

These tables were exported from the All of Us Researcher Workbench (Controlled Tier, CDR v8) under the AoU Data and Statistics Dissemination Policy. No cell describes 1–20 participants, and no such count can be derived from other cells. Every count column in these files was re-checked before release.

- `cross_prediction_main.tsv`, `sensitivity_age.tsv`, `sensitivity_sex.tsv`, `prs_decile_analysis.tsv`: from 11e
- `03_cox_results.tsv`: from 11g
- `01_phewas_results.tsv`, `02_phewas_sig_bonferroni.tsv`, `03_phewas_sig_fdr.tsv`: from 11h (codes with at least 50 cases)
- `04_phewas_manhattan_{AD,SCZ}_PRS.pdf`: redrawn from `01_phewas_results.tsv` by 11h2. The PDFs made in the workspace could not render the category labels.
- `rev_01_descriptives_export.tsv`, `rev_02_logistic_sensitivity_export.tsv`, `rev_03_cox_delayed_entry_export.tsv`: from 11i (masked exports)
- `rev_sessionInfo.txt`: R session of the AoU run

The text labels in these tables (model labels, ICD-10 chapter names) were translated to English with an exact string map, and the AoU scripts were changed to produce the same labels. No numeric value was changed.
