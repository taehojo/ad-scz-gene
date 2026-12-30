# Pipeline: which script produced what

`MANIFEST.tsv` at the repository root holds the same table in machine-readable form.

Scripts are listed in the order to run them within each stage. *Run on* is one of: local Windows (Git Bash, R 4.5.3 or Python); WSL2/Linux (SMR, MiXeR in Docker); or the *All of Us* Researcher Workbench (AoU).

### Summary-statistics analyses

| Stage | Script | What it does | Manuscript | Run on |
|---|---|---|---|---|
| 00 Setup | `00_setup_environment.sh` | Tools, R packages, reference files | – | Git Bash |
| 01 Preprocessing | `01_munge_sumstats.sh` | Harmonizes the AD and SCZ GWAS; LDSC munge | §2.1, Table S1 | Git Bash |
| 02 Genetic correlation | `02_ldsc_rg.sh` | LDSC h² and AD–SCZ rg | §2.2, §3.1, Table S4 | Git Bash |
| | `02b_ldsc_rg_sensitivity.sh` | rg with the MHC excluded; constrained intercepts | §2.12, Table S4 | Git Bash |
| | `02c_ldsc_rg_kunkle_sensitivity.sh` | rg with Kunkle 2019 (no by-proxy cases) | §2.12, Table S4 | Git Bash |
| | `02d_ldsc_rg_wightman_sensitivity.sh` | rg with Wightman 2021 (no UKB/23andMe); builds the rsID map used by 09j/13h | §2.12, Table S4 | Git Bash |
| | `02e_ldsc_rg_no_apoe.py` | **R1** rg without the *APOE* region (±1 Mb, ±2 Mb), with a compact implementation of the free-intercept LDSC estimator; stops if it does not reproduce the primary estimate | §2.12, §3.1, Table S4 | Python |
| | `13e_extended_rg_compute.py` | Munges MDD, PD and ASD for GenomicSEM (14); its own rg values use constrained intercepts and are not reported | §2.9 | Python |
| 03 Partitioned h² | `03_s_ldsc.sh` | S-LDSC, 97 BaselineLD v2.2 annotations | §2.2, §3.2, Table S5 | Git Bash |
| | `03b_s_ldsc_nomhc_sensitivity.sh` | S-LDSC with the MHC excluded (additional check) | – | Git Bash |
| 05 Local rg | `05_lava_local_rg.R` | LAVA local rg over GRCh37 LD blocks (`LD_BLOCK_FILE` in `config.R`; MHC blocks excluded). Seeded for each block; writes the outcome of every block | §2.2, §3.3, Table 1 | R |
| | `14_lava_manhattan_figure.py` | Figure 1 (PNG and the 300-dpi TIFF used for submission) | Figure 1 | Python |
| 09 MAGMA | `09_magma_fuma.R` | SNP-to-gene annotation (±10 kb); MAGMA gene analysis | §2.3 | R |
| | `09d_fix_magma_underflow.py` | Fixes a legacy proxy column (not used for the reported genes) | – | Python |
| | `09e_magma_postprocess_real.R` | MAGMA gene P values; the 29 shared genes | §3.4, Table 2, Figure 2 | R |
| | `09b_magma_shared_gene_analysis.R` | Annotation and clustering of the 29 genes; over-representation analysis (GO/KEGG/Reactome) | §2.10, §3.4, §3.11, Table S13 | R |
| | `09b2_magma_pathway_nomhc.R` | Over-representation analysis without MHC genes (additional check) | – | R |
| | `09f_magma_geneset_competitive.R` | MAGMA competitive gene-set test | §2.10, §3.11, Table S13 | R |
| | `09g_gwas_catalog_novelty.py` | Prior-evidence tiers of the 29 genes from the GWAS Catalog (2026-06-22 release), with every matching entry | §2.3, §3.4, Table 2, Table S6 | Python |
| | `09h_magma_29gene_enrichment.py` | Hypergeometric test of the 29-gene overlap | §3.4 | Python |
| | `09i_block_permutation_enrichment_1M.py` | LD-block permutation test (10⁶ permutations) of the MAGMA and TWAS overlaps; genes are placed in blocks by Entrez ID (MAGMA) or Ensembl ID (TWAS). The primary test of overlap | §2.12, §3.4, §3.7 | Python |
| | `09j_magma_wightman_sensitivity.R` | MAGMA overlap with Wightman 2021 | §2.12, §3.4 | R |
| | `09k_cluster_preserving_enrichment.py` | **R1** two supporting overlap tests that keep the observed gene clusters: block move (100,000 permutations) and circular shift | §2.12, §3.4, §3.7 | Python |
| 06 Colocalization | `06_susie_coloc.R` | coloc.abf at each trait's lead-SNP loci and at the genome-wide-significant loci outside their windows (the outcome of every lead SNP is written to `coloc_scan_locus_status.tsv`); coloc.susie at the lead SNPs with PP.H4 > 0.5 | §2.4, §3.5, Table 3 | R |
| | `06e_susie_credible_sets.R`, `06f_susie_ld_diagnostic.R` (+ `06_ld_helpers.R`) | SuSiE credible sets, coloc.susie for every pair of sets, and the purity of every 95% set; LD-consistency diagnostic. The helper aligns effect alleles to the reference panel, orders the LD matrix, resolves rsIDs listed on more than one row, and runs SuSiE with the purity filter computed from all variants of a set | §2.4, §3.5, Table 3, Table S15 | R |
| | `13a_colocalization.py` (+ `coloc_common.py`) | coloc at nominated loci: gene-centered windows at *ACE* and chr17q21.31, *TMEM106B*, *ERC2* and other candidate regions. The helper holds the GWAS loaders, the variant key and the ABF calculation used by 13a, 13g and 13h | §2.4, §3.5, Table S15 | Python |
| | `13g_coloc_window_sensitivity.py` | chr17q21.31 window-size sensitivity | §2.4, §3.5, Table S15 | Python |
| | `13h_coloc_wightman_sensitivity.py` | coloc with Wightman 2021 at every lead SNP of Table 3 and in the gene-centered chr17q21.31 window (run after 06 and 13k) | §2.12, §3.5, Table 3, Table S15 | Python |
| | `13k_mapt_region_diagnostics.R` | **R1** chr17q21.31 diagnostics: harmonization, 1000G vs UKB LD, coloc with UKB LD, conditioning on the H1/H2 tag | §2.4, §3.5, Table S15, Figure 3B | R |
| | `13k_plot_mapt_region.py` | **R1** regional plots | Figure S2 | Python |
| | `13l_h1h2_tag_vs_strongest_variants.py` | **R1** the most strongly associated chr17q21.31 variants compared with the H1/H2 tag: LD, conditioning in both directions, posterior probability of being the shared variant | §2.4, §3.5, Table S15 | Python, PLINK |
| | `13m_coloc_prior_sensitivity.py` | **R1** PP.H4 at p12 = 10⁻⁶ and 5×10⁻⁵ | §2.4, §3.5 | Python |
| 07 Causal inference | `07_lcm_cause.R`, `07b_cause_extract_q_eta.R` | CAUSE on LD-pruned variants (r² < 0.01; run `07` again with the argument `0.1` for the looser threshold); q/η posteriors | §2.5, §3.6, Table S7 | R |
| | `08_mr.R` | MR: IVW, weighted median, MR-Egger, MR-PRESSO | §2.5, §3.6, Table S7 | R |
| | `08b_mr_sensitivity.R`, `08c_mr_mhc_excluded_sensitivity.R` | Steiger, leave-one-out, instrument flow, AD → SCZ without the Steiger filter; MHC-excluded MR | §2.5, §3.6, Table S7 | R |
| | `08d_mr_revision_presso.R` (+ `08_presso_matrix.R`) | **R1** 95% CIs and MR-PRESSO outlier-corrected estimates (50,000 simulations). The helper does the MR-PRESSO calculation in matrix form for 08c and 08d | §2.5, §3.6, Table S7 | R |
| 12 TWAS / SMR | `12a_twas_spredixcan.py` | S-PrediXcan and S-MultiXcan (GTEx v8 MASHR) | §2.6, §3.7 | Python |
| | `12c_twas_overlap_hypergeometric.py` | TWAS overlap test (S-MultiXcan, and S-PrediXcan with whole blood) | §2.12, §3.7 | Python |
| | `12d_twas_brain_only_sensitivity.py` | S-PrediXcan restricted to the 13 brain tissues: the **reported** 144 shared genes; writes the canonical files (run after 12c) | §2.6, §3.7, Table S2 | Python |
| | `smr_make_gwas_summary.sh` → `run_smr_heidi.sh` → `run_smr_extended.sh` → `summarize_smr_heidi.py` | SMR/HEIDI, Brain Cortex eQTL and sQTL at four of the six colocalization loci (chr17q21.31, chr16p11.2, chr2:97 Mb, chr11:123 Mb; not *ACE* or *ADAM10*) | §2.6, §3.7, Table S8, Figure 3C | WSL2 |
| 13 MiXeR | `mixer_20replicate_official_ref.sh` | MiXeR univariate and bivariate fits, 20 replicates, official reference | §2.7, §3.8, Table S9, Figure S1 | WSL2 (Docker) |
| 10 Cell types | `10b_bryois_full_pipeline.py` (+ `10b_bryois_make_annot.py`, `10c_filter_ldscores_hm3.py`, `run_bryois_pipeline.bat`) | Cell-type S-LDSC, 265 Bryois/Zeisel level-5 cell types. The cell-type test is the one-sided coefficient P (conditional on BaselineLD), with FDR within trait. `--parse-only` rebuilds the summary table from the released `.results` files | §2.8, §3.9, Table S10, Figure 4 | Python |
| | `10b2_bryois_jackknife_delete_values.sh` | **R1** jackknife delete values for 15 cell types | Table S11 | Git Bash |
| | `10d_celltype_tau_star_difference.py` | **R1** τ* AD–SCZ difference: all 265 cell types plus paired block jackknife for 15 (runs from the released files) | §3.9, Tables S11, S16 | Python |
| | `10e_human_celltype_magma.py` | **R1** human single-cell reference (HPA), MAGMA gene-property analysis | §3.9, Table S16 | Python |
| 14 GenomicSEM | `14_multifactor_gsem.R` | Five-trait LDSC covariance and genetic correlations; models M1–M4 | §2.9, §3.1, §3.10, Tables S3, S12 | R |
| | `14b_gsem_model_comparison.R`, `14c_gsem_fit_verify.R`, `14d_gsem_ad_loading_lrt.R`, `14e_gsem_m4_fixed_variance_refit.R`, `14f_gsem_m4_fixed_variance_sensitivity.R`, `14g_gsem_save_all_fits.R` | Model comparison, fit verification, AD-loading Wald and LRT, M4 Heywood-case re-fit and its sensitivity; saved record of all fits, including the model without fixed values (M4 in the code is M3 in Table S12) | §3.1, §3.10, Tables S3, S12 | R |
| | `14c_gsem_nomhc_sensitivity.R` | GenomicSEM with the MHC excluded (additional check) | – | R |
| 16 Figures | `15_make_figures.py` | Figures 2, 4, S1 | Figures 2, 4, S1 | Python |
| | `14b_figure3_R1.py` | **R1** Figure 3 | Figure 3 | Python |
| | `16_readme_overview.py` | Overview picture of the README | – | Python |

Figure 2 was converted from its 300-dpi PNG to TIFF for submission. The other figures are written directly as TIFF: Figure 1 at 300 dpi, Figures 3, 4, S1 and S2 at 600 dpi.

### All of Us individual-level validation

| Order | Script | What it does | Manuscript | Run on |
|---|---|---|---|---|
| 1 | `11a_prep_sumstats_ldpred2.R` | Builds the LDpred2 input from the processed GWAS; upload it to the workspace bucket | §2.11 | local R |
| 2 | `11b_aou_phenotype.py` | EUR cohort; AD/SCZ cases and controls (BigQuery) | §2.11, Table S14 | AoU |
| 3 | `11b2_aou_revision_pheno.py` | **R1** EHR follow-up span, death, narrower case definitions | §2.11, Table S17 | AoU |
| 4 | `11c_aou_genotype.sh` | Array genotype QC, HapMap3+ filtering (plink2) | §2.11 | AoU |
| 5 | `11d_aou_ldpred2.R` | LDpred2-auto PRS (in-sample LD) | §2.11 | AoU |
| 6 | `11e_aou_analysis.R` | Same-trait and cross-trait prediction; age/sex strata; deciles | §3.12, Table S14 | AoU |
| 7 | `11g_aou_survival.R` | Logistic and Cox models (age time scale) | §3.12, Table S14 | AoU |
| 8 | `11h_aou_phewas.R` | PheWAS over three-character diagnosis-code groups (ICD-10-CM, with the V and E codes of ICD-9-CM) | §3.12, Table S14 | AoU |
| 9 | `11i_aou_revision_analyses.R` | **R1** participant characteristics, 95% CIs, sensitivities, delayed-entry Cox with PH checks; writes masked `*_export.tsv` | §2.11, §3.12, Table S17 | AoU |
| 10 | `11j_power_and_relative_risk.py` | **R1** cases needed for the cross-trait prediction, and the relative risk of AD implied by the genetic correlation; reads only the exported aggregate table | §2.12, §3.12, §4 | local Python |
| – | `11h2_phewas_manhattan_from_export.R` | Redraws the PheWAS Manhattan plots locally from the exported aggregate table | Table S14 (PheWAS) | local R |

`config_aou.R` and `config_aou.json` hold the AoU study parameters (same values as `config.R`). Upload them, together with the LDpred2 inputs, to `$WORKSPACE_BUCKET/scripts/` and `$WORKSPACE_BUCKET/sumstats/`.

**Data access.** The analyses used the All of Us Controlled Tier, Curated Data Repository v8 (C2024Q3R9), on the Researcher Workbench. Access requires registration, the required training and a signed Data Use Agreement (https://www.researchallofus.org/). European ancestry was defined as self-reported White, not Hispanic or Latino (`cb_search_person`), **and** genetically inferred EUR in the AoU `ancestry_preds.tsv`.

**Privacy.** Individual-level files (phenotype tables, PRS scores) never leave the workspace. The only outputs exported are aggregate tables, and all of them follow the AoU Data and Statistics Dissemination Policy: no cell describes 1–20 participants, and no such count can be derived from other cells. `11i` writes separate `*_export.tsv` files for this purpose, which mask small groups and contain no participant or event counts. The AD+SCZ comorbid group is below the threshold, so it is never reported.

[← Back to the main README](../README.md)
