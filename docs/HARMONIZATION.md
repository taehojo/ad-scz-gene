# Variant harmonization and genome builds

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

[← Back to the main README](../README.md)
