# Shared genetic architecture between Alzheimer's disease and schizophrenia

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![R 4.5.3](https://img.shields.io/badge/R-4.5.3-276DC3)
![Python 3](https://img.shields.io/badge/Python-3-3776AB)
![Status](https://img.shields.io/badge/manuscript-in%20revision-orange)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25307235.svg)](https://doi.org/10.5281/zenodo.25307235)

Analysis code and summary-level results for:

> Lee D, Lim C, Jo T. **Shared genetic architecture between Alzheimer's disease and schizophrenia.** *Alzheimer's & Dementia* (in revision).

Do Alzheimer's disease (AD) and schizophrenia (SCZ) share genetic risk, and if so, where in the genome and through which genes? We combined 12 types of analysis of public GWAS summary statistics (AD, N = 487,511; SCZ, N = 130,644) and tested the resulting polygenic scores in the *All of Us* Research Program (N = 208,862).

The results, tables and figures of the paper can be traced to a script and a result file in this repository. Not in the result files are the number of SNPs in each polygenic score and some numbers of participants in the *All of Us* analyses. The matched-tissue columns of Table S2 follow from `results/twas/spredixcan_all.tsv.gz` by the rule given in Section 2.6 of the paper.

## Results at a glance

![Summary of three main results](docs/img/overview.png)

**A.** Genes significant in both disorders (blue) compared with the primary permutation null, which resamples whole LD blocks (gray bar: up to the 95th percentile; tick: mean). **B.** Colocalization at chr17q21.31 before and after conditioning on the H1/H2 inversion tag rs8070723. **C.** Each polygenic score predicts its own disorder but not the other.

| Question | Answer | Results |
|---|---|---|
| Are AD and SCZ genetically correlated? | Modestly: r<sub>g</sub> = 0.078 (P = 0.006) | [`ldsc`](results/ldsc) |
| Do they share genes? | 29 genes at 4 loci are significant in both. Whether that is more than chance depends on how gene clusters are treated: P = 0.054 in the primary LD-block test, P = 0.029 and 0.004 in two tests that keep the observed clusters. By predicted expression in brain tissues, 144 genes are significant in both (P = 0.049 in the primary test) | [`magma`](results/magma), [`twas`](results/twas) |
| Where is sharing strongest? | *ACE* (PP.H4 = 0.99), *ADAM10* (0.95) and chr17q21.31 (0.88–0.93), all reported before. The chr17q21.31 signal is closely linked to the H1/H2 inversion and cannot be assigned to one haplotype, gene or variant. With a partially independent AD GWAS, *ACE* and *ADAM10* were reproduced, and chr17q21.31 only near *NSF* | [`susie_coloc`](results/susie_coloc), [`coloc`](results/coloc), [`mapt_r1`](results/mapt_r1) |
| Is sharing concentrated in a few loci? | These data cannot tell. One of 994 LD blocks passes correction for local genetic correlation, and only narrowly; 39 pass at FDR < 5% | [`lava`](results/lava) |
| Does one disorder cause the other? | No clear evidence. A small SCZ → AD estimate from Mendelian randomization is borderline after outlier correction (P = 0.053), and CAUSE does not clearly prefer a causal model (P = 0.09) | [`mr`](results/mr), [`lcm`](results/lcm) |
| Which cell types? | SCZ: neurons. AD: microglia, significant only in a human reference | [`sc_ldsc`](results/sc_ldsc) |
| Do the scores predict across disorders? | Not detected. Each score predicts its own disorder, but the test across disorders has little power (AD score for SCZ, 25–61%; SCZ score for AD, 6–9%) | [`aou`](results/aou) |

## How the analyses fit together

```mermaid
flowchart LR
    G["GWAS summary statistics<br/>AD: Bellenguez 2022<br/>SCZ: PGC3, Trubetskoy 2022"] --> P["Harmonize"]
    P --> A["Genome-wide<br/>LDSC · S-LDSC<br/>MiXeR · GenomicSEM"]
    P --> B["Regional<br/>LAVA · Colocalization<br/>chr17q21.31 diagnostics"]
    P --> C["Gene level<br/>MAGMA · TWAS · SMR/HEIDI"]
    P --> D["Direction<br/>CAUSE · Mendelian randomization"]
    P --> E["Biology<br/>Cell types · Pathways"]
    P --> F["Polygenic scores<br/>in All of Us"]
```

## What is in the repository

```
ad-scz-gene/
├── scripts/                 81 analysis scripts, named by pipeline stage
├── results/                 summary-level outputs behind the reported numbers
├── docs/                    setup, pipeline, harmonization and reproducibility notes
├── logs/                    console output of the reruns and munge commands
├── config.R, config.sh      shared settings (paths, sample sizes, thresholds, seeds)
├── MANIFEST.tsv             script → manuscript item → output files
├── SOFTWARE_VERSIONS.md     software, package and reference-data versions
└── requirements.txt         Python packages
```

| Analysis | Method | Scripts | Results |
|---|---|---|---|
| Genome-wide genetic correlation | LDSC | `02*` | `ldsc` |
| Partitioned heritability | S-LDSC | `03*` | `s_ldsc` |
| Local genetic correlation | LAVA | `05`, `14_lava_manhattan_figure` | `lava` |
| Colocalization | coloc, coloc.susie | `06*`, `13a`, `13g`, `13h`, `13k*`, `13l`, `13m` | `coloc`, `susie_coloc`, `mapt_r1` |
| Causal inference | CAUSE, two-sample MR | `07*`, `08*` | `lcm`, `mr` |
| Gene-based association | MAGMA, permutation tests that respect LD | `09*` | `magma` |
| Cell-type heritability | S-LDSC, MAGMA gene-property | `10*` | `sc_ldsc` |
| Polygenic scores | LDpred2 in *All of Us* | `11*` | `aou` |
| Transcriptome-wide association | S-PrediXcan, S-MultiXcan | `12*` | `twas` |
| QTL pleiotropy | SMR/HEIDI | `run_smr_*`, `summarize_smr_heidi` | `smr_heidi` |
| Polygenic overlap | MiXeR | `mixer_20replicate_official_ref` | `mixer` |
| Multi-trait structure | GenomicSEM | `14*_gsem*`, `14_multifactor_gsem` | `genomic_sem` |
| Pathways | clusterProfiler, MAGMA gene sets | `09b*`, `09f` | `magma` |

Each script starts with a header that gives its stage, the manuscript item it supports, where it ran and what it writes.

## Reproducing the analyses

```bash
git clone https://github.com/taehojo/ad-scz-gene.git
cd ad-scz-gene
python tools/set_project_root.py --root "$(pwd)"   # point the scripts at this folder
bash scripts/00_setup_environment.sh               # tools, R packages, reference files
```

Then download the GWAS summary statistics listed in [docs/SETUP.md](docs/SETUP.md) and run the scripts in the order given in [docs/PIPELINE.md](docs/PIPELINE.md). Analyses that use random numbers have fixed seeds.

| Document | Contents |
|---|---|
| [docs/SETUP.md](docs/SETUP.md) | Environment, and where each input file comes from |
| [docs/PIPELINE.md](docs/PIPELINE.md) | Every script, in run order, with its manuscript item |
| [docs/HARMONIZATION.md](docs/HARMONIZATION.md) | How variants are matched and alleles aligned in each analysis; genome builds |
| [docs/REPRODUCIBILITY_NOTES.md](docs/REPRODUCIBILITY_NOTES.md) | Seeds, corrections made during the revision, and what is not included |
| [results/README.md](results/README.md) | What each result file is and which script wrote it |
| [SOFTWARE_VERSIONS.md](SOFTWARE_VERSIONS.md) | Versions of all software and reference data |

## Data

- **GWAS summary statistics** are public and are not copied here. Sources and download locations are in [docs/SETUP.md](docs/SETUP.md). Variant-level files derived from them are also left out, because the terms of use of the source data do not allow re-posting; the scripts write them again.
- ***All of Us*** individual-level data are available to registered researchers through the [Researcher Workbench](https://www.researchallofus.org/). This repository holds only aggregate results that follow the *All of Us* Data and Statistics Dissemination Policy.

## Citation

If you use this code or these results, please cite the article. Citation details are in [`CITATION.cff`](CITATION.cff) ("Cite this repository" on GitHub).

All releases are archived on Zenodo. The concept DOI [10.5281/zenodo.25307235](https://doi.org/10.5281/zenodo.25307235) always resolves to the latest release. The version that accompanies the first revision of the manuscript is release v1.1.0: [doi:10.5281/zenodo.25619939](https://doi.org/10.5281/zenodo.25619939). The changes since release v1.0.1 ([doi:10.5281/zenodo.25503936](https://doi.org/10.5281/zenodo.25503936)) are listed in the [reproducibility notes](docs/REPRODUCIBILITY_NOTES.md).

## License and contact

Code is released under the [MIT License](LICENSE). Third-party data and software keep their own licenses.

Contact: Taeho Jo, Indiana University School of Medicine.
