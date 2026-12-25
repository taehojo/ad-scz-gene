# Setup and input data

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
| `reference/gwas_catalog/` | GWAS Catalog, all associations v1.0, release 2026-06-22 (09g; address and checksum in the script) |
| `data/external_gwas/` | MDD (Wray et al. 2018, excluding 23andMe; GCST005839) and PD (Nalls et al. 2019, excluding 23andMe; GCST009325), downloaded by `13e_extended_rg_compute.py`; ASD (Grove et al. 2019, iPSYCH-PGC; doi:10.6084/m9.figshare.14671989) placed manually as `ASD_munge_input.tsv.gz` (columns SNP, A1, A2, OR, P). The munge commands are in `logs/*_munge.log`. |
| `reference/` | LDSC LD scores, HapMap3 SNP list, BaselineLD v2.2, 1000 Genomes Phase 3 EUR PLINK files, MAGMA gene locations, GRCh37 LD blocks (Berisa & Pickrell 2016, EUR) and GENCODE v26 gene models mapped to GRCh37 (00_setup); GTEx v8 MASHR models (12a); Bryois et al. 2020 cell-type annotations (10b); SMR-format GTEx v8 Brain Cortex eQTL/sQTL (SMR website); the MiXeR reference (comorment/mixer); UK Biobank LD reference from Privé et al. (13k). The download step is in the script that uses each one. |

[← Back to the main README](../README.md)
