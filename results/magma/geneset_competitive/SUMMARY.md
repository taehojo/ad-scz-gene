# MAGMA competitive gene-set test (KEGG)

Results of `scripts/09f_magma_geneset_competitive.R` (Sections 2.10 and 3.11; Table S13, part B). The test uses the gene-level Z-statistics of all genes tested by MAGMA: 18,298 for AD and 18,167 for SCZ. The over-representation analysis of the 29 shared genes (Table S13, part A) is in `../shared_gene_analysis/`.

## Method

- Gene sets: 353 KEGG human pathways with at least five genes, retrieved with KEGGREST on 2026-06-22
- Input: the MAGMA gene-level results `AD_genes.genes.raw` and `SCZ_genes.genes.raw`
- Test: MAGMA v1.10, `--gene-results` with `--set-annot`; one-sided, separately for each trait
- Significance: Bonferroni, P < 0.05/353 = 1.42 × 10⁻⁴

## Results

AD: two significant pathways.

| Pathway | KEGG ID | Genes | Beta | P |
|---|---|---|---|---|
| Cholesterol metabolism | hsa04979 | 52 | 0.545 | 2.13 × 10⁻⁵ |
| Hematopoietic cell lineage | hsa04640 | 91 | 0.382 | 1.40 × 10⁻⁴ |

SCZ: no significant pathway. The lowest P value is that of the MAPK signaling pathway (hsa04010; 287 genes, beta 0.197, P = 0.0014).

No pathway is significant in both disorders.

## Files

- `AD_geneset_results.tsv`, `SCZ_geneset_results.tsv`: results for all 353 pathways
- `AD_geneset.gsa.out.txt`, `SCZ_geneset.gsa.out.txt`: MAGMA output
- `AD_geneset.gsa.genes.out.txt`, `AD_geneset.gsa.sets.genes.out.txt`: gene-level output (AD only)
- `AD_geneset.log`, `SCZ_geneset.log`: MAGMA logs

The KEGG gene-set file (`kegg_genesets_magma.txt`) is not included, because KEGG data may not be redistributed. `09f` builds it again; pathway membership may have changed since the retrieval date.
