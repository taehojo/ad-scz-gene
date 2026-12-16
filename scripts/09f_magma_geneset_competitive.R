# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): MAGMA competitive gene-set analysis
# Manuscript: Sec 2.10, 3.11; Table S13
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/magma/geneset_competitive/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 09f_magma_geneset_competitive.R
# Competitive MAGMA gene-set analysis (--gene-set) against full per-gene
# Z-statistics, as opposed to post-hoc ORA on the small (29-gene) significant
# subset (09b_magma_shared_gene_analysis.R). ORA only has power over a tiny
# selected gene list; a competitive test uses every gene's association
# strength directly and isn't limited by that selection step. This was a
# genuine gap identified by a 2026-06-22 process audit -- no script in this
# project previously ran MAGMA's own --gene-set mode.
#
# Builds a KEGG gene-set file (Entrez ID per line, MAGMA's required format)
# from KEGGREST/org.Hs.eg.db (already installed; no new downloads needed
# beyond what KEGGREST fetches live from KEGG's REST API), runs MAGMA
# --gene-set on AD and SCZ separately using the already-computed
# AD_genes.genes.raw / SCZ_genes.genes.raw (no need to redo the SNP-level
# gene test), then intersects the two gene-set result tables to ask: which
# KEGG pathways are independently competitive-test significant in BOTH AD
# and SCZ -- a higher-powered, selection-bias-free analogue to the ORA-based
# "shared pathway" claims elsewhere in this project.

source("C:/AD_Schizo/config.R")
library(data.table)

res_dir <- file.path(RES_DIR, "magma", "geneset_competitive")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== [09f] MAGMA competitive gene-set analysis start:", format(Sys.time()), "===\n")

# ---- 1. Build KEGG gene-set file in MAGMA format ----
# Format: one line per set: "<SetID> <Entrez1> <Entrez2> ..."
geneset_file <- file.path(res_dir, "kegg_genesets_magma.txt")

if (!file.exists(geneset_file)) {
  suppressPackageStartupMessages({
    library(KEGGREST)
    library(org.Hs.eg.db)
    library(AnnotationDbi)
  })
  cat("[1/3] Fetching KEGG human pathways via KEGGREST...\n")
  paths <- keggList("pathway", "hsa")
  path_ids <- sub("^path:", "", names(paths))
  cat("  ", length(path_ids), "KEGG human pathways found\n")

  lines <- character(0)
  n_ok <- 0
  for (pid in path_ids) {
    pinfo <- tryCatch(keggGet(pid), error = function(e) NULL)
    if (is.null(pinfo) || is.null(pinfo[[1]]$GENE)) next
    raw <- pinfo[[1]]$GENE
    # KEGG GENE field alternates EntrezID, "Description;...": take odd indices
    entrez <- raw[seq(1, length(raw), by = 2)]
    entrez <- entrez[grepl("^[0-9]+$", entrez)]
    if (length(entrez) < 5) next  # MAGMA needs a minimum set size to be meaningful
    lines <- c(lines, paste(pid, paste(unique(entrez), collapse = " ")))
    n_ok <- n_ok + 1
    if (n_ok %% 20 == 0) cat("   ", n_ok, "pathways processed...\n")
  }
  writeLines(lines, geneset_file)
  cat("  Saved", length(lines), "gene sets to", geneset_file, "\n")
} else {
  cat("[1/3] Reusing existing gene-set file:", geneset_file, "\n")
}

# ---- 2. Run MAGMA --gene-set for AD and SCZ ----
run_geneset <- function(label) {
  cat(sprintf("[2/3] Running MAGMA --gene-set for %s...\n", label))
  genes_raw <- file.path(RES_DIR, "magma", paste0(label, "_genes.genes.raw"))
  out_prefix <- file.path(res_dir, paste0(label, "_geneset"))
  system2(MAGMA_BIN, args = c(
    "--gene-results", genes_raw,
    "--set-annot", geneset_file,
    "--out", out_prefix
  ))
  out_file <- paste0(out_prefix, ".gsa.out")
  if (!file.exists(out_file)) {
    cat("  WARNING: no output produced for", label, "\n")
    return(NULL)
  }
  dt <- fread(out_file, skip = "VARIABLE")
  dt[, trait := label]
  dt
}

ad_gs  <- run_geneset("AD")
scz_gs <- run_geneset("SCZ")

if (is.null(ad_gs) || is.null(scz_gs)) {
  cat("=== [09f] aborted: MAGMA --gene-set did not produce output for one or both traits ===\n")
  quit(save = "no", status = 1)
}

fwrite(ad_gs,  file.path(res_dir, "AD_geneset_results.tsv"),  sep = "\t")
fwrite(scz_gs, file.path(res_dir, "SCZ_geneset_results.tsv"), sep = "\t")

# ---- 3. Intersect: pathways competitive-significant in BOTH traits ----
cat("[3/3] Intersecting significant gene sets...\n")
n_sets <- nrow(ad_gs)
p_thresh <- 0.05 / n_sets
cat(sprintf("  Bonferroni threshold: 0.05 / %d sets = %.3e\n", n_sets, p_thresh))

ad_sig  <- ad_gs[P < p_thresh]
scz_sig <- scz_gs[P < p_thresh]
shared_sets <- intersect(ad_sig$VARIABLE, scz_sig$VARIABLE)

cat(sprintf("  AD significant sets: %d\n", nrow(ad_sig)))
cat(sprintf("  SCZ significant sets: %d\n", nrow(scz_sig)))
cat(sprintf("  Shared significant sets (both traits, competitive test): %d\n", length(shared_sets)))
if (nrow(ad_sig) > 0) { cat("  AD hits:\n"); print(ad_sig[order(P)]) }
if (nrow(scz_sig) > 0) { cat("  SCZ hits:\n"); print(scz_sig[order(P)]) }
if (length(shared_sets) > 0) {
  shared_dt <- merge(
    ad_gs[VARIABLE %in% shared_sets, .(VARIABLE, NGENES, BETA_AD = BETA, P_AD = P)],
    scz_gs[VARIABLE %in% shared_sets, .(VARIABLE, BETA_SCZ = BETA, P_SCZ = P)],
    by = "VARIABLE"
  )
  fwrite(shared_dt, file.path(res_dir, "shared_significant_genesets.tsv"), sep = "\t")
  print(shared_dt)
} else {
  cat("  No KEGG pathway reaches Bonferroni significance in BOTH traits.\n")
}

fwrite(ad_gs,  file.path(res_dir, "AD_geneset_results.tsv"),  sep = "\t")
fwrite(scz_gs, file.path(res_dir, "SCZ_geneset_results.tsv"), sep = "\t")

cat("\n=== [09f] done:", format(Sys.time()), "===\n")
cat("Results in:", res_dir, "\n")
