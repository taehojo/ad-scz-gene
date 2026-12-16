# MAGMA Competitive Gene-Set Analysis (KEGG, 2026-06-22)

New analysis added by a process audit that found no competitive gene-set test
existed anywhere in this project — only post-hoc over-representation analysis
(ORA) on the small (29-gene) shared-gene subset. ORA has low power over a
tiny selected list; this test uses MAGMA's `--gene-set` mode directly on the
**full per-gene Z-statistics** for all ~18,000 tested genes per trait (no
significance-subset selection), against 353 KEGG human pathways (gene sets
with <5 genes excluded).

## Method
- Gene-set file: `kegg_genesets_magma.txt` (KEGG human pathways, Entrez IDs, via KEGGREST)
- Input: `AD_genes.genes.raw` / `SCZ_genes.genes.raw` (already-computed MAGMA gene-level Z-stats — no SNP-level rerun needed)
- MAGMA `--set-annot` mode, one-sided positive test (sets) per KEGG pathway
- Bonferroni threshold: 0.05 / 353 = 1.42e-4

## Results

**AD: 2 Bonferroni-significant KEGG pathways**
| Pathway | KEGG ID | N genes | BETA | P |
|---|---|---|---|---|
| Cholesterol metabolism | hsa04979 | 52 | 0.545 | 2.13e-5 |
| Hematopoietic cell lineage | hsa04640 | 91 | 0.382 | 1.40e-4 |

**SCZ: 0 Bonferroni-significant KEGG pathways** (top hit: hsa04010 MAPK signaling pathway, P=0.0014, not significant)

**Shared significant pathways (both traits): 0**

## Interpretation

This is a genuinely different and more statistically powerful test than the
ORA results elsewhere in this project (`results/magma/shared_gene_analysis/`,
`results/magma/shared_gene_analysis_nomhc/`) — and it converges on the same
qualitative conclusion via an independent route: **no shared canonical KEGG
pathway between AD and SCZ at genome-wide-corrected significance**, even
with full statistical power (not limited to a small selected gene list).

The AD-specific hit (Cholesterol metabolism, hsa04979) is independently
consistent with well-established AD biology (APOE/lipid metabolism pathway)
and was not detectable via the ORA route at all (the 29/24-gene shared-gene
lists don't include enough cholesterol-pathway genes to reach ORA
significance) — this is the one place in the whole pipeline where the
competitive test surfaces something ORA structurally could not.

SCZ's complete absence of any Bonferroni-significant KEGG pathway (even
its own non-shared signal) is consistent with the MiXeR finding elsewhere
in this project that SCZ is vastly more polygenic than AD (~33,429 vs ~880
estimated causal variants) — SCZ's genetic signal is too diffuse across the
genome to concentrate into any single canonical KEGG pathway at this gene-set
size, while AD's much more concentrated polygenicity does locate to specific
pathways.

## Files
- `AD_geneset_results.tsv` / `SCZ_geneset_results.tsv` — full 353-pathway results, both traits
- `AD_geneset.gsa.out.txt` / `SCZ_geneset.gsa.out.txt` — raw MAGMA output
- `kegg_genesets_magma.txt` — the KEGG gene-set definitions used
