# Shared genetic architecture between Alzheimer's disease and schizophrenia: analysis code

Code and aggregate results for:

> Lee D, Lim C, Jo T. *Shared genetic architecture between Alzheimer's disease and schizophrenia.* Alzheimer's & Dementia (manuscript ADJ-D-26-02921, revision R1).

The repository contains every script used for the analyses, tables and figures in the paper. Each one is mapped to the manuscript section, table or figure it supports, to the environment it ran in, and to the files it writes. It also includes the aggregate (summary-level) outputs behind the reported numbers. Individual-level *All of Us* data are not included (see [All of Us](#all-of-us-individual-level-validation)).

## Contents

| Path | What it is |
|---|---|
| `config.R`, `config.sh` | Shared settings: paths, GWAS column names, sample sizes, prevalences and thresholds. Every local R and shell script reads one of these. |
| `scripts/` | All analysis scripts (flat layout; file names start with the pipeline stage number). Each script begins with a standard header giving its stage, manuscript item, run environment and main outputs. |
| `MANIFEST.tsv` | Machine-readable version of the script table below. |
| `results/` | Aggregate outputs behind the reported numbers (about 95 MB; see `results/README.md`). |
| `logs/` | LDSC `munge_sumstats` logs for the comparator GWAS (exact commands used). `logs/R1_rerun/` holds the console output of the scripts that were rerun on 2026-12-15 after the R1 code corrections. |
| `tools/set_project_root.py` | Rewrites the hard-coded project root in all scripts (see [Setup](#setup)). |
| `SOFTWARE_VERSIONS.md` | Software, package and reference-data versions. |
| `requirements.txt` | Python packages for the local analysis scripts, at the versions used. |

## Setup

1. **Project root.** The scripts were run with the repository at `C:/AD_Schizo`, seen as `/c/AD_Schizo` from Git Bash and `/mnt/c/AD_Schizo` from WSL2. To use another location, run:
   ```bash
   python tools/set_project_root.py --root /path/to/this/repo [--wsl-root /mnt/...]
   ```
   Add `--dry-run` to list the changes first. From Git Bash, prefix the command with `MSYS_NO_PATHCONV=1`.
2. **Environment.** `scripts/00_setup_environment.sh` creates the LDSC environment (Python 3.10, using the Python 3 port of LDSC pinned to the commit we used), installs MAGMA and the R packages, and downloads the LDSC/MAGMA reference files. Versions are listed in `SOFTWARE_VERSIONS.md`.
3. **Input data.** All of these are public; place them as follows:

| File (relative to the repository root) | Source |
|---|---|
| `data/raw/bellenguez2022_AD.tsv.gz` | AD GWAS, Bellenguez et al. 2022 (Stage I), GWAS Catalog GCST90027158 |
| `data/raw/pgc3_SCZ.tsv.gz` | SCZ GWAS, Trubetskoy et al. 2022 (PGC3, European ancestry), PGC download page |
| `data/raw/kunkle2019_AD_stage1.txt.gz` | AD GWAS without by-proxy cases, Kunkle et al. 2019, GWAS Catalog GCST007511 (sensitivity, 02c) |
| `data/raw/wightman2021/PGCALZ2_ExcludingUKB_23andMe.txt.gz` | AD GWAS excluding UK Biobank and 23andMe, Wightman et al. 2021, PGC download page (sensitivity, 02d/09j/13h) |
| `data/external_gwas/` | MDD (Wray et al. 2018, excluding 23andMe; GCST005839) and PD (Nalls et al. 2019; GCST009325), downloaded by `13e_extended_rg_compute.py`; ASD (Grove et al. 2019, iPSYCH-PGC) placed manually as `ASD_munge_input.tsv.gz` (columns SNP, A1, A2, OR, P). The munge commands are in `logs/*_munge.log`. |
| `reference/` | LDSC LD scores, HapMap3 SNP list, BaselineLD v2.2, 1000 Genomes Phase 3 EUR PLINK files, MAGMA gene locations, GRCh37 LD blocks (Berisa & Pickrell 2016, EUR) and GENCODE v26 gene models mapped to GRCh37 (00_setup); GTEx v8 MASHR models (12a); Bryois et al. 2020 cell-type annotations (10b); SMR-format GTEx v8 Brain Cortex eQTL/sQTL (SMR website); the MiXeR reference (comorment/mixer); UK Biobank LD reference from Privé et al. (13k). The download step is in the script that uses each one. |

## Pipeline: which script produced what

Scripts are listed in the order to run them within each stage. *Run on* is one of: local Windows (Git Bash, R 4.5.3 or Python); WSL2/Linux (SMR, MiXeR in Docker); or the *All of Us* Researcher Workbench (AoU).

### Summary-statistics analyses

| Stage | Script | What it does | Manuscript | Run on |
|---|---|---|---|---|
| 00 Setup | `00_setup_environment.sh` | Tools, R packages, reference files | – | Git Bash |
| 01 Preprocessing | `01_munge_sumstats.sh` | Harmonizes the AD and SCZ GWAS; LDSC munge | §2.1, Table S1 | Git Bash |
| 02 Genetic correlation | `02_ldsc_rg.sh` | LDSC h² and AD–SCZ rg | §2.2, §3.1, Table S4 | Git Bash |
| | `02b_ldsc_rg_sensitivity.sh` | rg with the MHC excluded; constrained intercepts | §2.13, Table S4 | Git Bash |
| | `02c_ldsc_rg_kunkle_sensitivity.sh` | rg with Kunkle 2019 (no by-proxy cases) | §2.13, Table S4 | Git Bash |
| | `02d_ldsc_rg_wightman_sensitivity.sh` | rg with Wightman 2021 (no UKB/23andMe); builds the rsID map used by 09j/13h | §2.13, Table S4 | Git Bash |
| | `13e_extended_rg_compute.py` | Munges MDD/PD; rg of AD with MDD, PD, ASD | §2.9, §3.1, Table S4 | Python |
| 03 Partitioned h² | `03_s_ldsc.sh` | S-LDSC, 97 BaselineLD v2.2 annotations | §2.2, §3.2, Table S5 | Git Bash |
| | `03b_s_ldsc_nomhc_sensitivity.sh` | S-LDSC with the MHC excluded | §2.13 | Git Bash |
| 05 Local rg | `05_lava_local_rg.R` | LAVA local rg over GRCh37 LD blocks (`LD_BLOCK_FILE` in `config.R`; MHC blocks excluded). Seeded for each block; writes the outcome of every block | §2.2, §3.3, Table 1 | R |
| | `14_lava_manhattan_figure.py` | Figure 1 (PNG and the 300-dpi TIFF used for submission) | Figure 1 | Python |
| 09 MAGMA | `09_magma_fuma.R` | SNP-to-gene annotation (±10 kb); MAGMA gene analysis | §2.3 | R |
| | `09d_fix_magma_underflow.py` | Fixes a legacy proxy column (not used for the reported genes) | – | Python |
| | `09e_magma_postprocess_real.R` | MAGMA gene P values; the 29 shared genes | §3.4, Table 2, Figure 2 | R |
| | `09b_magma_shared_gene_analysis.R` | Annotation and clustering of the 29 genes; over-representation analysis (GO/KEGG/Reactome) | §2.10, §3.4, §3.11, Table S13 | R |
| | `09b2_magma_pathway_nomhc.R` | Over-representation analysis without MHC genes | §2.13, §3.11 | R |
| | `09f_magma_geneset_competitive.R` | MAGMA competitive gene-set test | §2.10, §3.11, Table S13 | R |
| | `09g_gwas_catalog_novelty.py` | GWAS Catalog extraction for prior-evidence tiers; the reported tiers are in `gwas_catalog_novelty_TIERED_2026-07-04.tsv` (manually reviewed) | §2.3, Table 2, Table S6 | Python |
| | `09h_magma_29gene_enrichment.py` | Hypergeometric test of the 29-gene overlap | §3.4 | Python |
| | `09i_block_permutation_enrichment_1M.py` | LD-block permutation test (10⁶ permutations) of the MAGMA and TWAS overlaps; genes are placed in blocks by Entrez ID (MAGMA) or Ensembl ID (TWAS) | §3.4, §3.7 | Python |
| | `09j_magma_wightman_sensitivity.R` | MAGMA overlap with Wightman 2021 | §2.13 | R |
| 06 Colocalization | `06_susie_coloc.R` | coloc.abf at each trait's lead-SNP loci (the outcome of every lead SNP is written to `coloc_scan_locus_status.tsv`); coloc.susie at the lead SNPs with PP.H4 > 0.5 | §2.4, §3.5, Table 3 | R |
| | `06e_susie_credible_sets.R`, `06f_susie_ld_diagnostic.R` (+ `06_ld_helpers.R`) | SuSiE credible sets, coloc.susie for every pair of sets, and the purity of every 95% set; LD-consistency diagnostic. The helper aligns effect alleles to the reference panel, orders the LD matrix, resolves rsIDs listed on more than one row, and runs SuSiE with the purity filter computed from all variants of a set | §2.4, §3.5, Table 3, Table S15 | R |
| | `13a_colocalization.py` (+ `coloc_common.py`) | coloc at MAGMA/TWAS loci (incl. chr17q23/ACE). The helper holds the GWAS loaders, the variant key and the ABF calculation used by 13a, 13g and 13h | §3.5, Table 3 | Python |
| | `13g_coloc_window_sensitivity.py` | chr17q21.31 window-size sensitivity | §2.13, §3.5 | Python |
| | `13h_coloc_wightman_sensitivity.py` | chr17q21.31 coloc with Wightman 2021, in the gene-centered window and in the two lead-SNP windows of Table 3 | §2.13, §3.5, Table S15 | Python |
| | `13k_mapt_region_diagnostics.R` | **R1** chr17q21.31 diagnostics: harmonization, 1000G vs UKB LD, coloc with UKB LD, conditioning on the H1/H2 tag | §2.4, §3.5, Table S15, Figure 3B | R |
| | `13k_plot_mapt_region.py` | **R1** regional plots | Figure S2 | Python |
| 07 Causal inference | `07_lcm_cause.R`, `07b_cause_extract_q_eta.R` | CAUSE; q/η posteriors | §2.5, §3.6, Table S7 | R |
| | `08_mr.R` | MR: IVW, weighted median, MR-Egger, MR-PRESSO | §2.5, §3.6, Table S7 | R |
| | `08b_mr_sensitivity.R`, `08c_mr_mhc_excluded_sensitivity.R` | Steiger, leave-one-out; MHC-excluded MR | §2.13, §3.6 | R |
| | `08d_mr_revision_presso.R` | **R1** 95% CIs and MR-PRESSO outlier-corrected estimates | Table S7 | R |
| 12 TWAS / SMR | `12a_twas_spredixcan.py` | S-PrediXcan and S-MultiXcan (GTEx v8 MASHR) | §2.6, §3.7 | Python |
| | `12c_twas_overlap_hypergeometric.py` | TWAS overlap test (S-MultiXcan row reported) | §3.7 | Python |
| | `12d_twas_brain_only_sensitivity.py` | S-PrediXcan restricted to the 13 brain tissues: the **reported** 105 shared genes; writes the canonical files (run after 12c) | §2.6, §3.7, Table S2 | Python |
| | `smr_make_gwas_summary.sh` → `run_smr_heidi.sh` → `run_smr_extended.sh` → `summarize_smr_heidi.py` | SMR/HEIDI, Brain Cortex eQTL and sQTL at four of the five colocalization loci (chr17q21.31, chr16p11.2, chr2:97 Mb, chr11:123 Mb; not ACE) | §2.6, §3.7, Table 4, Table S8, Figure 3C | WSL2 |
| 13 MiXeR | `mixer_20replicate_official_ref.sh` | MiXeR univariate and bivariate fits, 20 replicates, official reference | §2.7, §3.8, Table S9, Figure S1 | WSL2 (Docker) |
| 10 Cell types | `10b_bryois_full_pipeline.py` (+ `10b_bryois_make_annot.py`, `10c_filter_ldscores_hm3.py`, `run_bryois_pipeline.bat`) | Cell-type S-LDSC, 265 Bryois/Zeisel level-5 cell types. The cell-type test is the one-sided coefficient P (conditional on BaselineLD), with FDR within trait. `--parse-only` rebuilds the summary table from the released `.results` files | §2.8, §3.9, Table S10, Figure 4 | Python |
| | `10b2_bryois_jackknife_delete_values.sh` | **R1** jackknife delete values for 15 cell types | Table S11 | Git Bash |
| | `10d_celltype_tau_star_difference.py` | **R1** τ* AD–SCZ difference: all 265 cell types plus paired block jackknife for 15 (runs from the released files) | §3.9, Tables S11, S16 | Python |
| | `10e_human_celltype_magma.py` | **R1** human single-cell reference (HPA), MAGMA gene-property analysis | §3.9, Table S16 | Python |
| 14 GenomicSEM | `14_multifactor_gsem.R` | Five-trait GenomicSEM, models M1–M4 | §2.9, §3.10, Table S12 | R |
| | `14b_gsem_model_comparison.R`, `14c_gsem_fit_verify.R`, `14d_gsem_ad_loading_lrt.R`, `14e_gsem_m4_fixed_variance_refit.R`, `14f_gsem_m4_fixed_variance_sensitivity.R` | Model comparison, fit verification, AD-loading Wald and LRT, M4 Heywood-case re-fit and its sensitivity | §3.10, Table S12 | R |
| | `14c_gsem_nomhc_sensitivity.R` | GenomicSEM with the MHC excluded | §2.13 | R |
| 15 Drug targets | `13b_drug_targets.py` | Open Targets query for the MAGMA and TWAS shared genes | §2.11, §3.11, Table S3 | Python |
| 16 Figures | `15_make_figures.py` | Figures 2, 4, S1 | Figures 2, 4, S1 | Python |
| | `14b_figure3_R1.py` | **R1** Figure 3 | Figure 3 | Python |

Figures 2, 4 and S1 were converted from the 300-dpi PNGs to TIFF for submission. Figure 1 (300 dpi), Figure 3 and Figure S2 (600 dpi) are written directly as TIFF.

### All of Us individual-level validation

| Order | Script | What it does | Manuscript | Run on |
|---|---|---|---|---|
| 1 | `11a_prep_sumstats_ldpred2.R` | Builds the LDpred2 input from the processed GWAS; upload it to the workspace bucket | §2.12 | local R |
| 2 | `11b_aou_phenotype.py` | EUR cohort; AD/SCZ cases and controls (BigQuery) | §2.12, Table S14 | AoU |
| 3 | `11b2_aou_revision_pheno.py` | **R1** EHR follow-up span, death, narrower case definitions | §2.12, Table S17 | AoU |
| 4 | `11c_aou_genotype.sh` | Array genotype QC, HapMap3+ filtering (plink2) | §2.12 | AoU |
| 5 | `11d_aou_ldpred2.R` | LDpred2-auto PRS (in-sample LD) | §2.12 | AoU |
| 6 | `11e_aou_analysis.R` | Same-trait and cross-trait prediction; age/sex strata; deciles | §3.12, Table S14 | AoU |
| 7 | `11g_aou_survival.R` | Logistic and Cox models (age time scale) | §3.12, Table S14 | AoU |
| 8 | `11h_aou_phewas.R` | PheWAS over ICD-10 3-character codes | §3.12, Table S14 | AoU |
| 9 | `11i_aou_revision_analyses.R` | **R1** participant characteristics, 95% CIs, sensitivities, delayed-entry Cox with PH checks; writes masked `*_export.tsv` | §2.12, §3.12, Table S17 | AoU |
| – | `11h2_phewas_manhattan_from_export.R` | Redraws the PheWAS Manhattan plots locally from the exported aggregate table | Table S14 (PheWAS) | local R |

`config_aou.R` and `config_aou.json` hold the AoU study parameters (same values as `config.R`). Upload them, together with the LDpred2 inputs, to `$WORKSPACE_BUCKET/scripts/` and `$WORKSPACE_BUCKET/sumstats/`.

**Data access.** The analyses used the All of Us Controlled Tier, Curated Data Repository v8 (C2024Q3R9), on the Researcher Workbench. Access requires registration, the required training and a signed Data Use Agreement (https://www.researchallofus.org/). European ancestry was defined as self-reported White, not Hispanic or Latino (`cb_search_person`), **and** genetically inferred EUR in the AoU `ancestry_preds.tsv`.

**Privacy.** Individual-level files (phenotype tables, PRS scores) never leave the workspace. The only outputs exported are aggregate tables, and all of them follow the AoU Data and Statistics Dissemination Policy: no cell describes 1–20 participants, and no such count can be derived from other cells. `11i` writes separate `*_export.tsv` files for this purpose, which mask small groups and contain no participant or event counts. The AD+SCZ comorbid group is below the threshold, so it is never reported.

## Variant harmonization and genome builds

The AD GWAS (Bellenguez et al. 2022, GWAS Catalog harmonized file) is in GRCh38. The SCZ GWAS (PGC3, European ancestry) and the Wightman et al. 2021 AD GWAS are in GRCh37. The 1000 Genomes Phase 3 EUR reference panel, the MAGMA gene locations (NCBI37.3) and the LD blocks are GRCh37. The GTEx v8 expression models are GRCh38. Each analysis handles variants as follows.

| Step | How variants are matched and alleles aligned |
|---|---|
| Stage 01 (`01_munge_sumstats.sh`) | Each GWAS is written as `SNP, A1, A2, BETA, SE, P, N`, keyed by rsID, with A1 the effect allele as given by the study. Variants without an rsID, with SE ≤ 0 or with N < 100 are dropped; SCZ variants with imputation INFO < 0.8 are dropped. No alleles are flipped here. |
| LDSC, S-LDSC, GenomicSEM, MiXeR | LDSC `munge_sumstats.py --merge-alleles w_hm3.snplist`: HapMap3 SNPs, alleles checked against the list. |
| LAVA (`05`) | Matched by rsID to the reference panel; LAVA aligns alleles to the panel and removes variants that it cannot align (including strand-ambiguous ones). Blocks and panel are both GRCh37 (the script checks this). For an rsID listed on more than one row of a GWAS file, LAVA uses the first row; we left this as it is. |
| MAGMA (`09`) | SNP positions taken from the reference panel by rsID (GRCh37); gene windows from NCBI37.3 ±10 kb. The test uses P values, so no allele alignment is needed. |
| coloc.abf, genome-wide scan (`06`) | AD and SCZ merged by rsID within ±500 kb of each lead SNP (positions from the reference panel, GRCh37). An rsID listed on more than one row of a GWAS file (a multi-allelic site) is reduced to the row whose two alleles are those of the reference panel; if no row or more than one row matches, the rsID is removed (`resolve_duplicate_rsids()` in `06_ld_helpers.R`). `coloc.abf` uses effect sizes and standard errors only. It does not use LD and does not depend on which allele is the effect allele. |
| coloc.susie, SuSiE, LD diagnostic (`06`, `06e`, `06f`) | These use an LD matrix, so `06_ld_helpers.R` first flips each effect to the reference panel's A1 allele, drops strand-ambiguous (A/T, C/G) and mismatched variants, and returns the plink LD matrix in the same variant order as the z-scores. SuSiE keeps a 95% credible set when the smallest absolute correlation among its variants (its purity) is at least 0.5; `06` and `06e` compute this value from all variants of a set (`n_purity = Inf`). |
| coloc at nominated loci (`13a`, `13g`) | Done in GRCh38. SCZ positions are lifted from GRCh37 with the UCSC `hg19ToHg38` chain (pyliftover); variants that move to another chromosome are dropped. AD and SCZ are merged on chromosome, position and the unordered allele pair, treating a strand flip as the same pair (`coloc_common.py`). One row is kept per variant. |
| coloc with Wightman 2021 (`13h`) | Same key as above, in GRCh37. |
| chr17q21.31 diagnostics (`13k`) | Explicit checks of allele coding, strand and build; sign-aligned z-scores against 1000G and UK Biobank LD. |
| MR (`08`, `08d`) | Instruments clumped with plink in the reference panel. Palindromic SNPs removed; outcome effects flipped to the exposure effect allele; allele mismatches dropped. |
| CAUSE (`07`) | `cause::gwas_merge`, which aligns alleles between the two studies. |
| S-PrediXcan / S-MultiXcan (`12a`) | Variants keyed by the GTEx v8 `varID` (GRCh38). AD is already GRCh38; SCZ is lifted with the same chain. S-PrediXcan aligns the effect allele to the model. |
| SMR/HEIDI | `.ma` files built from the Stage 01 tables plus effect-allele frequencies from the source GWAS (for SCZ, the mean of case and control frequencies weighted by sample size). |
| All of Us PRS (`11a`, `11d`) | LDpred2 input keyed by rsID and matched to the AoU genotypes by rsID (`join_by_pos = FALSE`), with strand flips and allele reversals handled by `bigsnpr::snp_match`. |

## Notes on reproducing the reported numbers

- **Canonical outputs.** Where an earlier result was superseded before the first submission, the release contains only the version reported in the paper. Examples: TWAS restricted to 13 brain tissues (`12d`) and MiXeR with 20 replicates on the official reference. Result files of the first submission that the R1 corrections replaced are kept in `results/_superseded_first_submission/`, so that the earlier values stay on record (see `results/README.md`).
- **Seeds.** Fixed seeds: CAUSE (`07`; `CAUSE_SEED` = 2024 in `config.R`), MR-PRESSO (`08d`; 20261210), the block-permutation test (`09i`; 20260814), the chr17q21.31 diagnostics (`13k`; 20261210), LDpred2-auto (`11d`, R1 re-run; 20261209), MiXeR (replicate seeds 1001–1020) and LAVA (`05`; `LAVA_SEED` = 20261215 in `config.R`, plus the row number of the block in the block file, set before each bivariate test; LAVA computes the bivariate P values and confidence intervals by simulation, and the runs before R1 were not seeded). SuSiE in `06` and `06e` has no random step: the purity of a credible set is computed from all of its variants. The MR-PRESSO call in `08_mr.R` is not seeded; the reported MR-PRESSO values are those of `08d`. The seeds in `09b` and `11h2` only fix the layout of plots. The released `09i` result was produced with Python 3.13.3 and numpy 2.2.5; another numpy version may draw a different random sequence from the same seed, in which case the P values agree only within the Monte Carlo error (about 0.0003).
- **Corrections made in the R1 code review (2026-12-15).** These change results, unlike the edits listed below.
  - *Cell-type test (`10b`, `15`).* The summary table used the `Enrichment_p` column of the LDSC output, which is not conditional on the BaselineLD model (255 of 265 cell types passed FDR < 5% for AD). The cell-type test is now the one-sided P of the coefficient z-score, as in Finucane et al. 2018 and Bryois et al. 2020, with Benjamini–Hochberg FDR within trait. `bryois_lvl5_all.tsv` and Figure 4 were regenerated.
  - *τ\* jackknife (`10d`).* The delete values were rescaled with h² rounded to four decimals, as printed in the LDSC log. h² is now computed at full precision from the `.results` file. `R1_tau_star_jackknife15.tsv` was regenerated.
  - *Variant merge for coloc (`13a`, `13g`, `13h`).* AD and SCZ were merged on a text key that fixed the allele order, so variants whose two alleles were listed in the opposite order in the two studies were lost (about 45% of the shared variants), and P values were compared as text. The scripts now share `coloc_common.py`. Rerun on 2026-12-15: gene-centered ACE window, PP.H4 0.986 (0.989 before); chr17q21.31 window widths, PP.H4 0.561–0.911 (0.660–0.952 before); gene-centered chr17q21.31 window, PP.H3 0.942 (0.941 before). With the Wightman et al. AD GWAS, PP.H4 in the gene-centered window is 0.396 (0.560 before), below PP.H3 (0.604). `13h` now also tests the two lead-SNP windows of Table 3 (PP.H4 0.259 and 0.317), which are the windows in which the colocalization is reported.
  - *LD matrix order and allele alignment (`06`, `06e`, `06f`).* The plink LD matrix, which is in genomic order, was labelled with an rsID-sorted variant list, and effect alleles were not aligned to the reference panel. This affected coloc.susie, the SuSiE credible sets and the LD diagnostic; coloc.abf does not use LD and is not affected. The scripts now share `06_ld_helpers.R`. Rerun on 2026-12-15: the diagnostic flags 5.4–9.0% of the variants in the seven lead-SNP windows (4.6% is expected when the LD matrix fits the summary statistics exactly), and SuSiE converges for both traits at every lead SNP. The earlier table, with up to 87% of variants flagged, is kept as `results/susie_coloc/susie_ld_diagnostic_UNALIGNED_superseded.tsv`.
  - *Loci missing from the genome-wide scan (`06`).* The AD file lists 3,260 rsIDs on more than one row (multi-allelic sites). `coloc.abf` stops when its input holds such an rsID, and the scan caught that error without a message, so the locus was skipped: 19 of the 62 AD-lead loci and 62 of the 153 SCZ-lead loci outside the MHC were missing from the result files. The first submission attributed untested loci to the minimum number of shared SNPs; no locus was below it. `resolve_duplicate_rsids()` in `06_ld_helpers.R` now keeps the row whose alleles are those of the reference panel, and `coloc_scan_locus_status.tsv` records the outcome of every lead SNP. Rerun on 2026-12-15: all 62 and 153 loci are tested, and the results of the 134 loci tested before are identical. Of the 81 newly tested loci, one has PP.H4 > 0.5: the AD lead SNP rs4292 at ACE (PP.H4 0.986), now a row of Table 3. The earlier `coloc_SCZ_loci.tsv` also held two loci whose windows overlap the MHC; the code excludes such windows, as the manuscript states.
  - *SuSiE purity filter (`06`, `06e`).* susieR keeps a 95% credible set only if the smallest absolute correlation among its variants (its purity) is at least 0.5, and for a set of more than 100 variants it computes that value from a random sample of 100 variants. At chr17q21.31 the sets hold more than 1,200 variants, and whether a set was kept changed from one run to the next. `run_susie_exact_purity()` in `06_ld_helpers.R` calls SuSiE with `n_purity = Inf`, so the value is computed from all variants and the result has no random part. With it, the AD sets at chr17q21.31 are kept (purity 0.58) and the SCZ sets are not (0.40), so coloc.susie gives a result only at ACE and chr16p11.2. `coloc_susie_sets_before_purity_filter.tsv` lists every 95% set with its size and purity, and `coloc_susie_all_pairs.tsv` every pair of sets that coloc.susie tested. `13k` (UK Biobank LD, 285 HapMap3 variants) was not changed; it uses susieR's default under a fixed seed.
  - *LD blocks (`05`, `09i`).* The block file used for LAVA and for the permutation test held the GRCh38 blocks of MacDonald et al. (2022; 1,361 blocks), while the reference panel and gene positions are GRCh37. The default is now the GRCh37 map of Berisa & Pickrell (2016; 1,703 blocks), and both scripts stop if the block file is not GRCh37. Both analyses have been rerun with this map (next item). The LAVA result changed: one block is now significant (chr6:112.3–114.2 Mb), and none of the five blocks reported in the first submission is. `results/README.md` gives the numbers.
  - *Gene identifiers in the permutation test (`09i`).* Genes were placed in blocks by gene symbol, so genes whose symbol differed between sources were permuted as single-gene units. They are now placed by Entrez ID (MAGMA) or Ensembl ID (TWAS), and the output reports the number of single-gene units. Rerun on 2026-12-15 with the same seed: the 18,160 MAGMA genes fall in 1,566 blocks (2,852 units before), and the 16,648 TWAS genes form 1,568 units (1,554 blocks and 14 genes without a GRCh37 position; 4,049 units before). The empirical P values are 0.054 for the MAGMA overlap (0.051 before), 0.066 for S-PrediXcan (0.062) and 0.083 for S-MultiXcan (0.078); none reaches 0.05, as before. `block_permutation_enrichment_1M.tsv` was regenerated.
  - *GenomicSEM sensitivity (`14f`).* The script printed the seven fits without saving them; it now writes them to `m4_fixed_variance_sensitivity.tsv`. This changes no estimate, and the script was not rerun for R1, so that file is not in the release. The values in Table S12 are those printed by the original run.
  - *Figure 3, panel B (`14b`).* The third bar was labelled "UKB LD (HapMap3)". coloc.abf does not use LD, so that bar differs from the first two in the variant set (HapMap3 variants harmonized against the UK Biobank reference), not in the LD reference; the label now reads "HapMap3 variants". The first two bars are read from `results/susie_coloc/coloc_H4_candidates.tsv`; the values plotted did not change.
  - *Reruns.* Scripts `05`, `06`, `06e`, `06f`, `09i`, `13a`, `13g` and `13h` were rerun on 2026-12-15 with the corrected code, from the public summary statistics, on a second Windows machine (versions in `SOFTWARE_VERSIONS.md`); the LAVA run (`05`) ended on 2026-12-16. Their console output is in `logs/R1_rerun/`, except for `09i`, whose console output was not saved. `results/README.md` lists the regenerated files and the first-submission files that are kept in `results/_superseded_first_submission/`.
- **Changes from the run versions.** These are the edits made for this release; none changes any reported number:
  - All comments and console messages are in English, and references to internal working documents were removed.
  - Category and model labels in the AoU scripts are in English. The exported AoU tables in `results/aou/` were relabelled with the same exact string map; no numbers changed.
  - `05_lava_local_rg.R` writes to `results/lava/` (the run version wrote to `results/rho_hess/`, and the files were copied).
  - `12d` writes the canonical TWAS files itself (verified byte-identical to the files used for the paper).
  - `11i`'s masking threshold reads `<= 20` (policy: 1–20); the run version used `< 20`. `11i` also no longer exports any participant or event counts, because differences between counts in different rows (for example, cases before and after an exclusion) could reveal groups of 1–20. The released `rev_*_export.tsv` files were produced from the run exports by deleting their count columns; no other value changed.
  - `00_setup_environment.sh` clones the Python 3 LDSC port that was actually used.
  - `10b2_bryois_jackknife_delete_values.sh` and `11h2_phewas_manhattan_from_export.R` were added. The first reproduces the logged jackknife commands; the second redraws the PheWAS figure.
  - `09i` reads MAGMA gene positions from `results/magma/*_genes.genes.out.txt`, so the permutation test can be rerun from the released results alone, without any GWAS summary statistics: the MAGMA part needs only the LD-block file, and the TWAS part also needs the GENCODE file.
  - `13e` verifies server certificates when it downloads the MDD and PD summary statistics (the run version had switched verification off), and a fallback path to a file outside the project was removed.
- **Not included.** Exploratory scripts whose results are not reported. Large intermediate files that the included scripts can regenerate: MAGMA SNP annotations, LDpred2 inputs, MiXeR test-mode JSONs, and per-run SMR logs. The KEGG gene-set file used by `09f` (`kegg_genesets_magma.txt`; 353 human pathways with at least five genes, retrieved through the KEGG REST API on 2026-06-22) is also not included, because KEGG data may not be redistributed. `09f` rebuilds it; pathway membership may have changed since that date, so gene-set results can differ slightly. The per-pathway results of the reported run are in `results/magma/geneset_competitive/`.

## Citation and license

See `CITATION.cff`. Code is released under the MIT License (`LICENSE`). The third-party data and software each keep their own licenses.

Contact: Taeho Jo (corresponding author), Indiana University School of Medicine.
