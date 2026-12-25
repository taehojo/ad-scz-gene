# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): MAGMA overlap with the Wightman 2021 AD GWAS
# Manuscript: Sec 2.12, 3.4
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/magma/wightman_sensitivity/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 09j_magma_wightman_sensitivity.R
#
# Independent-AD-GWAS sensitivity: MAGMA 29-shared-gene overlap re-analysis using
# Wightman et al. 2021 (excl. UKB + 23andMe) as an independent AD GWAS, instead
# of Bellenguez 2022 -- reuses this study's existing, unchanged SCZ MAGMA result
# (Trubetskoy 2022, results/magma/SCZ_gene_pval.tsv) since only the AD side
# needs replacing for this specific sensitivity check.
#
# Input: data/processed/AD_wightman2021_prep.tsv.gz (SNP/A1/A2/BETA/SE/P/N,
# rsIDs already recovered from chr:pos via 1000G lookup -- see 02d).

library(data.table)
source("C:/AD_Schizo/config.R")

res_dir <- file.path(RES_DIR, "magma")
out_dir <- file.path(res_dir, "wightman_sensitivity")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== [09j] MAGMA Wightman-2021-AD sensitivity start:", format(Sys.time()), "===\n")

# ── 1. Load Wightman prep file + CHR/BP via 1000G merged bim ────────────────
cat("[1/4] Loading Wightman 2021 sumstats + CHR/BP...\n")
bim <- fread(paste0(MERGED_PLINK, ".bim"),
             col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2"))[, .(SNP, CHR, BP)]

wightman <- fread("C:/AD_Schizo/data/processed/AD_wightman2021_prep.tsv.gz")
wightman <- merge(wightman, bim, by = "SNP")
cat("  Wightman 2021:", nrow(wightman), "SNPs with CHR/BP\n")

# ── 2. Run real MAGMA (same invocation pattern as 09_magma_fuma.R) ──────────
cat("[2/4] Running MAGMA gene-based test...\n")
snp_file  <- file.path(out_dir, "wightman_snps.txt")
annot_pfx <- file.path(out_dir, "wightman_annot")
gene_pfx  <- file.path(out_dir, "wightman_genes")

fwrite(wightman[, .(SNP, CHR, BP, P, N)], snp_file, sep = "\t")

ret_annot <- system2(MAGMA_BIN, args = c(
  "--annotate", paste0("window=", MAGMA_WINDOW_KB, ",", MAGMA_WINDOW_KB),
  "--snp-loc", snp_file,
  "--gene-loc", MAGMA_GENE_LOC,
  "--out", annot_pfx
), stdout = FALSE, stderr = FALSE)

annot_file <- paste0(annot_pfx, ".genes.annot")
if (!file.exists(annot_file)) annot_file <- paste0(annot_pfx, ".genes.annot.txt")
if (ret_annot != 0 || !file.exists(annot_file)) stop("MAGMA annotate failed")

ret_gene <- system2(MAGMA_BIN, args = c(
  "--bfile", MAGMA_BFILE,
  "--gene-annot", annot_file,
  "--pval", snp_file, "use=SNP,P", "ncol=N",
  "--gene-model", "snp-wise=mean",
  "--out", gene_pfx
), stdout = FALSE, stderr = FALSE)

gene_out <- paste0(gene_pfx, ".genes.out")
if (!file.exists(gene_out)) gene_out <- paste0(gene_pfx, ".genes.out.txt")
if (ret_gene != 0 || !file.exists(gene_out)) stop("MAGMA gene analysis failed")

result <- fread(gene_out)
setnames(result, names(result), toupper(names(result)))
cat("  MAGMA genes tested:", nrow(result), "\n")

# Map Entrez ID -> HGNC symbol (same as 09_magma_fuma.R)
gi_file <- file.path(REF_DIR, "Homo_sapiens.gene_info.gz")
id2sym <- fread(gi_file, select = c("GeneID", "Symbol"), colClasses = list(character = "GeneID"))
result[, GENE := as.character(GENE)]
result <- merge(result, id2sym, by.x = "GENE", by.y = "GeneID", all.x = TRUE)
result[is.na(Symbol), Symbol := GENE]

wightman_genes <- result[, .(gene = Symbol, ensembl = GENE, chr = CHR,
                              n_snps = NSNPS, gene_p = P)]
fwrite(wightman_genes, file.path(out_dir, "AD_wightman2021_gene_pval.tsv"), sep = "\t")

# ── 3. Intersect with the EXISTING (unchanged) SCZ MAGMA result ─────────────
cat("[3/4] Comparing against existing SCZ MAGMA result...\n")
scz_genes <- fread(file.path(res_dir, "SCZ_gene_pval.tsv"))

P_THRESH <- PVAL_MAGMA
universe <- intersect(wightman_genes$gene, scz_genes$gene)
ad_sig   <- intersect(wightman_genes[gene_p < P_THRESH, gene], universe)
scz_sig  <- intersect(scz_genes[gene_p < P_THRESH, gene], universe)
shared   <- intersect(ad_sig, scz_sig)

cat("  Universe (tested in both):", length(universe), "\n")
cat("  Wightman-AD significant (P<", P_THRESH, "):", length(ad_sig), "\n")
cat("  SCZ significant (P<", P_THRESH, "):", length(scz_sig), "\n")
cat("  Shared:", length(shared), "\n")
if (length(shared) > 0) cat(" ", paste(sort(shared), collapse = ", "), "\n")

# ── 4. Compare against the original 29 (Bellenguez-based) shared genes ──────
cat("\n[4/4] Comparison against original Bellenguez-based 29-gene set...\n")
orig29 <- fread(file.path(res_dir, "shared_gene_analysis", "01_shared_genes_annotated.tsv"))
orig29_genes <- unique(orig29$gene)
cat("  Original 29 (Bellenguez):", paste(sort(orig29_genes), collapse = ", "), "\n")
still_sig <- intersect(orig29_genes, wightman_genes[gene_p < P_THRESH, gene])
cat("\n  Of the original 29, how many are AD-significant (P<", P_THRESH, ") using Wightman 2021 too:",
    length(still_sig), "/", length(orig29_genes), "\n")
if (length(still_sig) > 0) cat("  ", paste(sort(still_sig), collapse = ", "), "\n")

# per-gene P for the 3 headline chr17q21.31 genes specifically
headline <- c("MAPT", "KANSL1", "CRHR1")
cat("\n  Headline chr17q21.31 genes, Wightman-2021 AD gene_p:\n")
print(wightman_genes[gene %in% headline, .(gene, n_snps, gene_p)])

out <- list(
  universe_n = length(universe), ad_sig_n = length(ad_sig), scz_sig_n = length(scz_sig),
  shared_n = length(shared), shared_genes = paste(sort(shared), collapse = ";"),
  orig29_still_sig_n = length(still_sig),
  orig29_still_sig_genes = paste(sort(still_sig), collapse = ";")
)
fwrite(as.data.table(out), file.path(out_dir, "wightman_sensitivity_summary.tsv"), sep = "\t")
cat("\nSaved:", file.path(out_dir, "wightman_sensitivity_summary.tsv"), "\n")
cat("=== [09j] done:", format(Sys.time()), "===\n")
