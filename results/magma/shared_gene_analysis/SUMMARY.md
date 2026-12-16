# MAGMA shared-gene follow-up analysis: summary
Generated: 2026-06-17 19:04:23 (by 09b_magma_shared_gene_analysis.R; translated to English for the code release)

## Input
- Shared genes: **29** (significant for both AD and SCZ in MAGMA, P < 2.5×10⁻⁶)
- coloc H4 loci: 6

## 1. Regional clusters
- **chr16p11.2** (14 genes): ALDOA, ASPHD1, DOC2A, FIMP1, GDPD3, HIRIP3, INO80E, KCTD13, PPP4C, TAOK2, TBX6, TLCD3B, TMEM219, YPEL3
- **chr17q** (9 genes): ARL17B, CRHR1, KANSL1, LRRC37A, MAPT, NSF, SPPL2C, STH, WNT3
- **MHC (chr6)** (5 genes): BTNL2, HLA-DQB1, HLA-DRA, TSBP1, TSBP1-AS1
- **chr8** (1 gene): CLU

Top 5 genes by priority score: DOC2A, INO80E, TMEM219, HIRIP3, TAOK2
→ 01_shared_genes_annotated.tsv

## 2. Cross-check against coloc H4 loci
- H4 locus chromosomes: 2, 11, 16, 17
- Shared genes on the same chromosome: 23
→ 02_coloc_gene_overlap.tsv | 02_coloc_chr_overlap.tsv

## 3. Pathway enrichment (clusterProfiler)
→ 03_enrich_GO_BP/GO_MF/KEGG/Reactome.tsv

## 4. PPI network (STRINGdb v12; not reported in the paper)
→ 04_string_interactions.tsv | 04_string_communities.tsv

## 5. Drug targets (DGIdb) -- not run (httr failed to load); see 13b instead
The drug-target analysis reported in the paper is `scripts/13b_drug_targets.py` (Open Targets + curation):
→ `results/drug_targets/drug_target_raw.tsv` | `drug_targets_summary.tsv` (ACE, MAPT, CRHR1)
