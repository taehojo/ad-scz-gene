#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): Over-representation analysis after removing MHC genes
# Manuscript: additional check, not reported in the manuscript
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/magma/shared_gene_analysis/ (noMHC files)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 09b2_magma_pathway_nomhc.R
# MHC-exclusion sensitivity: remove the chr6 HLA genes from the shared genes (shared_genes.tsv, 29 genes from real MAGMA)
# and re-run the GO/KEGG enrichment -> compare with the original result
#
# Run: Rscript C:/AD_Schizo/scripts/09b2_magma_pathway_nomhc.R

suppressPackageStartupMessages({
  library(data.table)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

source("C:/AD_Schizo/config.R")
out_dir <- file.path(RES_DIR, "magma", "shared_gene_analysis_nomhc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== [09b2] MHC-excluded pathway enrichment start:", format(Sys.time()), "===\n\n")

# ── Load the gene list ──────────────────────────────────────────────────────────
shared <- fread(file.path(RES_DIR, "magma", "shared_genes.tsv"))
cat(sprintf("All shared genes: %d\n", nrow(shared)))

mhc_genes  <- shared[chr == 6, gene]
nomhc_genes <- shared[chr != 6, gene]
cat(sprintf("MHC (chr6) removed: %s\n", paste(mhc_genes, collapse = ", ")))
cat(sprintf("Genes analysed: %d\n\n", length(nomhc_genes)))
cat("Gene list:", paste(nomhc_genes, collapse = ", "), "\n\n")

# ── Entrez ID conversion ────────────────────────────────────────────────────────
entrez_map <- bitr(nomhc_genes, fromType = "SYMBOL", toType = "ENTREZID",
                   OrgDb = org.Hs.eg.db)
cat(sprintf("Entrez ID conversion: %d/%d genes mapped\n\n",
            nrow(entrez_map), length(nomhc_genes)))
entrez_ids <- entrez_map$ENTREZID

# ── Background genes (all genes tested by MAGMA) ───────────────────────────────
# use all MAGMA-tested genes as the background (more conservative enrichment)
bg_file_ad  <- file.path(RES_DIR, "magma", "AD_gene_pval.tsv")
bg_file_scz <- file.path(RES_DIR, "magma", "SCZ_gene_pval.tsv")

if (file.exists(bg_file_ad)) {
  bg_ad  <- fread(bg_file_ad)
  bg_scz <- fread(bg_file_scz)
  bg_genes <- union(bg_ad[[1]], bg_scz[[1]])
  bg_entrez <- bitr(bg_genes, fromType = "SYMBOL", toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db, drop = TRUE)$ENTREZID
  cat(sprintf("Background genes: %d (all MAGMA-tested genes)\n\n", length(bg_entrez)))
} else {
  bg_entrez <- NULL
  cat("Background genes: NULL (default whole-genome background)\n\n")
}

run_enrich <- function(entrez, bg, label, pcut = 0.05) {
  cat(sprintf("[%s]\n", label))

  # GO Biological Process
  go_bp <- tryCatch(
    enrichGO(gene          = entrez,
             universe      = bg,
             OrgDb         = org.Hs.eg.db,
             ont           = "BP",
             pAdjustMethod = "BH",
             pvalueCutoff  = pcut,
             qvalueCutoff  = 0.2,
             readable      = TRUE),
    error = function(e) { cat("  GO BP error:", conditionMessage(e), "\n"); NULL }
  )

  # GO Molecular Function
  go_mf <- tryCatch(
    enrichGO(gene          = entrez,
             universe      = bg,
             OrgDb         = org.Hs.eg.db,
             ont           = "MF",
             pAdjustMethod = "BH",
             pvalueCutoff  = pcut,
             qvalueCutoff  = 0.2,
             readable      = TRUE),
    error = function(e) NULL
  )

  # KEGG
  kegg <- tryCatch(
    enrichKEGG(gene         = entrez,
               universe     = bg,
               organism     = "hsa",
               pAdjustMethod = "BH",
               pvalueCutoff  = pcut),
    error = function(e) { cat("  KEGG error:", conditionMessage(e), "\n"); NULL }
  )

  list(GO_BP = go_bp, GO_MF = go_mf, KEGG = kegg)
}

# ── MHC-excluded enrichment ─────────────────────────────────────────────────────
res_nomhc <- run_enrich(entrez_ids, bg_entrez, sprintf("MHC excluded (%d genes)", length(nomhc_genes)))

# ── Original result (all shared genes) ──────────────────────────────────────────
entrez_all <- bitr(shared$gene, fromType = "SYMBOL", toType = "ENTREZID",
                   OrgDb = org.Hs.eg.db)$ENTREZID
res_full   <- run_enrich(entrez_all, bg_entrez, sprintf("All %d genes (MHC included)", nrow(shared)))

# ── Print comparison ────────────────────────────────────────────────────────────
compare_results <- function(res_full, res_nomhc, type = "GO_BP") {
  cat(sprintf("\n── %s comparison ──\n", type))
  full_dt  <- if (!is.null(res_full[[type]]))  as.data.table(res_full[[type]]@result)  else data.table()
  nomhc_dt <- if (!is.null(res_nomhc[[type]])) as.data.table(res_nomhc[[type]]@result) else data.table()

  full_sig  <- if (nrow(full_dt)  > 0) full_dt[p.adjust  < 0.05]  else data.table()
  nomhc_sig <- if (nrow(nomhc_dt) > 0) nomhc_dt[p.adjust < 0.05] else data.table()

  cat(sprintf("  All %d genes: %d significant (BH p<0.05)\n", nrow(shared), nrow(full_sig)))
  cat(sprintf("  MHC excluded: %d significant (BH p<0.05)\n", nrow(nomhc_sig)))

  if (nrow(nomhc_sig) > 0) {
    cat("  MHC-excluded significant terms (top 15):\n")
    cols <- intersect(c("Description", "GeneRatio", "p.adjust", "geneID"), names(nomhc_sig))
    print(head(nomhc_sig[, ..cols], 15))
  } else {
    cat("  No significant terms after MHC exclusion\n")
  }
}

compare_results(res_full, res_nomhc, "GO_BP")
compare_results(res_full, res_nomhc, "GO_MF")
compare_results(res_full, res_nomhc, "KEGG")

# ── Save results ────────────────────────────────────────────────────────────────
# Always delete files from a previous run first: if a new run has zero significant terms,
# fwrite() is never called, and an old result file (built from a different gene list)
# would otherwise remain and look current (the same bug was first found and fixed in
# 09b_magma_shared_gene_analysis.R and propagated here on 2026-06-22).
for (nm in c("nomhc_GO_BP", "nomhc_GO_MF", "nomhc_KEGG")) {
  old_f <- file.path(out_dir, paste0(nm, ".tsv"))
  if (file.exists(old_f)) file.remove(old_f)
}

save_if_not_null <- function(res, name) {
  if (!is.null(res) && nrow(res@result) > 0) {
    dt <- as.data.table(res@result)
    fwrite(dt, file.path(out_dir, paste0(name, ".tsv")), sep = "\t")
    cat(sprintf("  saved: %s.tsv (%d terms)\n", name, nrow(dt)))
  } else {
    cat(sprintf("  %s: no significant terms (no file written; files from earlier runs deleted)\n", name))
  }
}

cat("\n── Saving files ──\n")
save_if_not_null(res_nomhc$GO_BP, "nomhc_GO_BP")
save_if_not_null(res_nomhc$GO_MF, "nomhc_GO_MF")
save_if_not_null(res_nomhc$KEGG,  "nomhc_KEGG")

# also save the gene list
fwrite(data.table(gene = nomhc_genes, chr = shared[chr != 6, chr]),
       file.path(out_dir, "nomhc_gene_list.tsv"), sep = "\t")

cat(sprintf("\n=== [09b2] done: %s ===\n", format(Sys.time())))
