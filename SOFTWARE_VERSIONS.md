# Software and reference-data versions

The versions below are the ones used for the reported analyses. They were collected from the run logs, `sessionInfo()` output and the installed environments. The scripts corrected during the revision were rerun on 2026-12-15, 2026-12-22 and 2026-12-24 on a second Windows machine; the versions of that environment are given in the rows marked "reruns".

## Local analyses (Windows 11; Git Bash; WSL2 Ubuntu for SMR and MiXeR)

| Software | Version | Used in |
|---|---|---|
| R | 4.5.3 (2026-03-11, ucrt) | all local `.R` scripts |
| Python (analysis scripts) | 3.14.5 (numpy 2.4.4, pandas 3.0.3, scipy 1.17.1, statsmodels 0.15.0, matplotlib 3.10.9, Pillow 12.2.0, pyliftover 0.4.1, requests 2.34.2) | local `.py` scripts |
| Python (reruns of 2026-12-15, 2026-12-22 and 2026-12-24) | 3.13.3 (numpy 2.2.5, pandas 2.2.3, scipy 1.15.3, matplotlib 3.10.3, Pillow 11.2.1, pyliftover 0.4.1), Windows 11 | 02e, 09g, 09i, 09k, 11j, 12c, 12d, 13a, 13g, 13h, 13k_plot_mapt_region, 13l, 13m, 14_lava_manhattan_figure, 14b_figure3_R1, 15, 16 |
| Python (rerun of 12a, 2026-12-24) | 3.9.13 (numpy 1.26.4, pandas 2.2.3, scipy 1.12.0); S-MultiXcan needs numpy < 2 | 12a |
| R (reruns of 2026-12-15 and 2026-12-24) | 4.5.3 with coloc 5.2.3, susieR 0.14.2, LAVA 0.1.5 (GitHub `josefin-werme/LAVA`, commit f0f641a), data.table 1.18.6.1 and R.utils 2.13.0; PLINK v1.90b7.2 called with `--memory 2000`; Windows 11 | 05, 06, 06e, 06f |
| R (reruns of 2026-12-22) | 4.5.3 with cause 1.3.0 (mrcieu.r-universe.dev), data.table 1.18.6.1; Windows 11 | 07, 07b |
| R (rerun of 2026-12-24) | 4.5.3 with MendelianRandomization 0.10.0, MRPRESSO 1.0 (GitHub `rondolab/MR-PRESSO`, commit 3e3c92d), data.table 1.18.6.1; PLINK v1.90b7.2; Windows 11 | 08b, 08c, 08d |
| R (rerun of 2026-12-24) | 4.5.3 with GenomicSEM 0.0.5 (GitHub `GenomicSEM/GenomicSEM`, commit 0a63ac0ea01b) and lavaan 0.6-21; munging with CBIIT/ldsc commit 9c781563; Windows 11 | 14, 14b–14g |
| LDSC | Python 3 port, CBIIT/ldsc commit 9c781563 (log banner "Version 3.0.1"), in a Python 3.10 conda env | 01, 02*, 03*, 10b*, 13e |
| MAGMA | v1.10 (Windows) | 09, 09f, 09j, 10e |
| PLINK | v1.90b7.2 (64-bit, 11 Dec 2023) | LD calculations, clumping |
| MetaXcan (S-PrediXcan / S-MultiXcan) | 0.7.5 (hakyimlab/MetaXcan commit fc735bf0) | 12a |
| SMR | 1.4.1 (Linux) | run_smr_* |
| MiXeR | 2.2.1 (Docker image `ghcr.io/precimed/gsa-mixer:2.2.1`) | mixer_20replicate_official_ref.sh |

R packages: coloc 5.2.3, susieR 0.14.2, LAVA 0.1.5, cause 1.2.0.335 (first submission; the reported CAUSE results are from the rerun with 1.3.0), TwoSampleMR 0.7.4, MendelianRandomization 0.10.0, MRPRESSO 1.0, ieugwasr 1.1.0, GenomicSEM 0.0.5, lavaan 0.6.21, clusterProfiler 4.18.4, org.Hs.eg.db 3.22.0, STRINGdb 2.22.0, biomaRt 2.66.2, bigsnpr 1.12.21, bigstatsr 1.6.2, data.table 1.18.4, Matrix 1.7.4, ggplot2 4.0.3, httr 1.4.8, jsonlite 2.0.0, survival 3.8.6. The full `sessionInfo()` for the chr17q21.31 diagnostics is in `results/mapt_r1/sessionInfo.txt`.

## All of Us Researcher Workbench

- Controlled Tier, Curated Data Repository v8 (C2024Q3R9); array genotypes from the CDR microarray PLINK files.
- R 4.5.3 (x86_64-conda-linux-gnu, Ubuntu 24.04.5), data.table 1.18.6.1, survival 3.8-12 (full `sessionInfo()` in `results/aou/rev_sessionInfo.txt`); bigsnpr/bigstatsr from CRAN at run time (installed by `11d` if missing); plink2 from the Workbench image or bioconda.
- Python with `google-cloud-bigquery` and `pandas` from the Workbench image.

## Reference data

| Resource | Version / source |
|---|---|
| LD scores, HapMap3 SNP list, regression weights, allele frequencies | LDSC `eur_w_ld_chr`, `w_hm3.snplist`, `1000G_Phase3_weights_hm3_no_MHC`, `1000G_Phase3_frq` (Broad Institute / Alkes Price group). `02e` and the rerun of 14, 14b–14g used the copy of `eur_w_ld_chr` in Zenodo record 8182036 |
| Functional annotations | BaselineLD v2.2 (97 annotations) |
| LD reference panel | 1000 Genomes Phase 3, European (n=489), GRCh37 |
| MAGMA gene locations | NCBI37.3 |
| LD blocks (LAVA, block-permutation test) | Berisa & Pickrell 2016, European, GRCh37: ldetect-data `EUR/fourier_ls-all.bed` (1,703 autosomal blocks). The first-submission runs used the GRCh38 blocks of MacDonald et al. 2022 (1,361 blocks); see "Corrections" in `docs/REPRODUCIBILITY_NOTES.md` |
| Gene positions of TWAS genes (block-permutation test) | GENCODE v26 mapped to GRCh37 (`gencode.v26lift37.annotation.gtf.gz`) |
| KEGG pathways (09f) | KEGG REST API through KEGGREST, retrieved 2026-06-22 (353 human pathways with at least five genes) |
| TWAS models | GTEx v8 MASHR eQTL models (Zenodo record 3518299), 13 brain tissues |
| SMR QTL data | GTEx v8 Brain Cortex eQTL and sQTL in SMR (BESD) format |
| Cell-type annotations | Bryois et al. 2020 (jbryois/scRNA_disease), Zeisel et al. 2018 level-5 (265 cell types), ±100 kb gene windows, top-10% specificity |
| Human cell-type reference (R1) | Human Protein Atlas single-cell-type atlas (`rna_single_cell_type.tsv`) |
| UK Biobank LD reference (R1, 13k) | Privé et al., bigsnpr HapMap3+ LD matrices (European, n=362,320) |
| HapMap3+ variant map (AoU PRS) | Privé et al., figshare 10.6084/m9.figshare.21305061 |
| MiXeR reference | Official comorment/mixer 1000 Genomes Phase 3 EUR reference |
| GWAS Catalog | Full associations download, 2026-06-22 release (09g) |
