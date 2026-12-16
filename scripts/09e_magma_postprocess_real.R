# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): Collects the MAGMA gene results and defines the 29 genes significant for both traits
# Manuscript: Sec 3.4; Table 2; Figure 2
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/magma/{AD,SCZ}_gene_pval.tsv, shared_genes.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 09e_magma_postprocess_real.R
# Picks up the REAL MAGMA .genes.out.txt files (AD_genes.genes.out.txt /
# SCZ_genes.genes.out.txt) that 09_magma_fuma.R's run_magma_gene() actually
# produced successfully but then mis-reported as "failed" due to a filename
# suffix bug (MAGMA v1.10 appends .txt; the wrapper checked for the name
# without .txt -- now fixed in 09_magma_fuma.R for future runs, but this
# script avoids re-running the ~30-40 min MAGMA computation a third time).

library(data.table)
source("C:/AD_Schizo/config.R")
res_dir <- file.path(RES_DIR, "magma")

id2sym <- fread(file.path(REF_DIR, "Homo_sapiens.gene_info.gz"),
                 select = c("GeneID","Symbol"), colClasses = list(character = "GeneID"))

load_real_magma <- function(label) {
  f <- file.path(res_dir, paste0(label, "_genes.genes.out.txt"))
  result <- fread(f)
  setnames(result, names(result), toupper(names(result)))
  result[, GENE := as.character(GENE)]
  result <- merge(result, id2sym, by.x = "GENE", by.y = "GeneID", all.x = TRUE)
  n_unmapped <- sum(is.na(result$Symbol))
  cat(label, ":", nrow(result), "genes,", n_unmapped, "unmapped Entrez IDs (kept as-is)\n")
  result[is.na(Symbol), Symbol := GENE]
  result_std <- result[, .(
    gene = Symbol, ensembl = GENE, chr = CHR,
    n_snps = NSNPS, min_snp_p = NA_real_, gene_p = P, method = "MAGMA"
  )]
  result_std[order(gene_p)]
}

ad_genes  <- load_real_magma("AD")
scz_genes <- load_real_magma("SCZ")

fwrite(ad_genes,  file.path(res_dir, "AD_gene_pval.tsv"),  sep = "\t")
fwrite(scz_genes, file.path(res_dir, "SCZ_gene_pval.tsv"), sep = "\t")
cat("Saved AD_gene_pval.tsv / SCZ_gene_pval.tsv (real MAGMA, snp-wise=mean)\n")

p_thresh <- PVAL_MAGMA
sig_ad  <- ad_genes[gene_p  < p_thresh]
sig_scz <- scz_genes[gene_p < p_thresh]
cat("AD significant genes (P <", p_thresh, "):", nrow(sig_ad), "\n")
cat("SCZ significant genes (P <", p_thresh, "):", nrow(sig_scz), "\n")

shared <- intersect(
  sig_ad$gene[!is.na(sig_ad$gene)   & sig_ad$gene  != ""],
  sig_scz$gene[!is.na(sig_scz$gene) & sig_scz$gene != ""]
)
cat("Shared genes (significant in both, real MAGMA):", length(shared), "\n")
if (length(shared) > 0) cat(" ", paste(sort(shared), collapse = ", "), "\n")

ad_uniq  <- ad_genes[gene %in% shared][order(gene_p)][!duplicated(gene),
              .(gene, ensembl, chr, n_snps_ad=n_snps, gene_p_ad=gene_p)]
scz_uniq <- scz_genes[gene %in% shared][order(gene_p)][!duplicated(gene),
              .(gene, n_snps_scz=n_snps, gene_p_scz=gene_p)]
shared_dt <- merge(ad_uniq, scz_uniq, by = "gene")
fwrite(shared_dt, file.path(res_dir, "shared_genes.tsv"), sep = "\t")
cat("Saved shared_genes.tsv (", nrow(shared_dt), "genes )\n")

# Comparison against the old Sidak-proxy shared gene list (the 36 genes used
# throughout the rest of the project / presentation up to now)
old_shared <- fread(file.path(res_dir, "shared_gene_analysis", "01_shared_genes_annotated.tsv"))$gene
cat("\n=== Comparison: Sidak-proxy 36 genes vs real MAGMA", length(shared), "genes ===\n")
cat("In both:        ", length(intersect(old_shared, shared)), "\n")
cat("Sidak-only (lost):", length(setdiff(old_shared, shared)), "->", paste(setdiff(old_shared, shared), collapse=", "), "\n")
cat("MAGMA-only (new): ", length(setdiff(shared, old_shared)), "->", paste(setdiff(shared, old_shared), collapse=", "), "\n")
