# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): SNP-to-gene annotation (+/-10 kb) and MAGMA gene analysis for AD and SCZ
# Manuscript: Sec 2.3
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/magma/{AD,SCZ}_genes.genes.out.txt, *.genes.raw, *_annot*
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 09_magma_fuma.R
# Gene-level and pathway enrichment analysis for AD-SCZ shared genetics
# Uses data.table foverlaps for O(N log G) range joins instead of O(N*G) lapply

library(data.table)
suppressPackageStartupMessages(library(biomaRt))
suppressPackageStartupMessages(library(jsonlite))

source("C:/AD_Schizo/config.R")
ref_dir <- REF_DIR
res_dir <- file.path(RES_DIR, "magma")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== [09] MAGMA/gene enrichment start:", format(Sys.time()), "===\n")

# MAGMA_BIN, MAGMA_BFILE, MAGMA_GENE_LOC from config.R
magma_ok <- file.exists(MAGMA_BIN) && file.info(MAGMA_BIN)$size > 1e5 &&
            !is.null(MAGMA_GENE_LOC) &&
            file.exists(paste0(MAGMA_BFILE, ".bim"))
if (magma_ok) {
  cat("  MAGMA binary found:", MAGMA_BIN, "\n  Gene loc:", MAGMA_GENE_LOC, "\n")
  if (grepl("NCBI38", MAGMA_GENE_LOC, ignore.case = TRUE))
    cat("  WARNING: NCBI38 gene.loc detected but reference panel is GRCh37.",
        "Gene-body annotation positions will not match. Use NCBI37.gene.loc.\n")
} else {
  cat("  MAGMA not available — will use Sidak proxy\n")
}

# ── 1. Load sumstats with CHR/BP ──────────────────────────────────────────────
cat("[1/5] Loading sumstats...\n")

bim <- fread(paste0(MERGED_PLINK, ".bim"),
             col.names = c("CHR","SNP","CM","BP","A1","A2"))[, .(SNP, CHR, BP)]

load_ss <- function(gz, label) {
  dt <- fread(gz)
  dt <- merge(dt, bim, by = "SNP")
  cat("  ", label, ":", nrow(dt), "SNPs with CHR/BP\n")
  dt
}

ad  <- load_ss(AD_PREP_GZ,  "AD")
scz <- load_ss(SCZ_PREP_GZ, "SCZ")

# ── 2. Gene boundaries (biomaRt or cache) ─────────────────────────────────────
cat("[2/5] Getting gene boundaries...\n")

gene_cache <- file.path(res_dir, "gene_boundaries_grch37.rds")
if (file.exists(gene_cache)) {
  genes <- readRDS(gene_cache)
  cat("  Loaded", nrow(genes), "gene boundaries from cache\n")
} else {
  cat("  Fetching gene boundaries from Ensembl (GRCh37)...\n")
  # Try GRCh37 host, then mirrors, then useEnsembl mirror approach
  mart <- NULL
  for (host_url in c("https://grch37.ensembl.org",
                     "https://useast.ensembl.org",
                     "https://asia.ensembl.org",
                     "https://www.ensembl.org")) {
    mart <- tryCatch({
      m <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host = host_url)
      cat("  Connected to:", host_url, "\n"); m
    }, error = function(e) { cat("  Failed:", host_url, "\n"); NULL })
    if (!is.null(mart)) break
  }
  # Last resort: useEnsembl with mirror
  if (is.null(mart)) {
    mart <- tryCatch(
      useEnsembl("ensembl", dataset = "hsapiens_gene_ensembl",
                 mirror = "useast", GRCh = 37),
      error = function(e) {
        tryCatch(
          useEnsembl("ensembl", dataset = "hsapiens_gene_ensembl", mirror = "asia"),
          error = function(e2) NULL
        )
      }
    )
  }

  use_geneloc_fallback <- function() {
    cat("  WARNING: Ensembl unavailable — building gene table from MAGMA gene.loc\n")
    if (!is.null(MAGMA_GENE_LOC) && file.exists(MAGMA_GENE_LOC)) {
      loc <- fread(MAGMA_GENE_LOC, header = FALSE,
                   col.names = c("ensembl_gene_id","chromosome_name","start_position",
                                 "end_position","strand","hgnc_symbol"))
      g <- loc[, .(hgnc_symbol, ensembl_gene_id,
                   chromosome_name = as.integer(chromosome_name),
                   start_position, end_position,
                   gene_biotype = "protein_coding")]
      g <- g[!is.na(chromosome_name) & chromosome_name %in% 1:22]
      cat("  Gene.loc fallback:", nrow(g), "genes\n")
      return(g)
    }
    # Last resort: UCSC REST API (hg19 ncbiRefSeq, protein_coding only)
    cat("  Trying UCSC REST API for hg19 gene coordinates...\n")
    all_genes <- list()
    for (chr_n in 1:22) {
      chr_str <- paste0("chr", chr_n)
      url <- paste0("https://api.genome.ucsc.edu/getData/track?genome=hg19&track=ncbiRefSeq&chrom=", chr_str)
      d <- tryCatch({
        con <- url(url, open = "r")
        raw <- paste(readLines(con, warn = FALSE), collapse = "")
        close(con)
        jsonlite::fromJSON(raw)
      }, error = function(e) NULL)
      if (is.null(d) || is.null(d$ncbiRefSeq)) next
      tr <- as.data.table(d$ncbiRefSeq)
      # Keep protein-coding (NM_ prefixed transcripts = mRNA)
      tr <- tr[grepl("^NM_", name)]
      if (nrow(tr) == 0) next
      # One row per gene symbol: take union of start/end across transcripts
      tr[, gene_start := chromStart]
      tr[, gene_end   := chromEnd]
      g <- tr[, .(start_position = min(gene_start),
                  end_position   = max(gene_end)), by = .(hgnc_symbol = name2)]
      g[, chromosome_name := chr_n]
      g[, ensembl_gene_id := hgnc_symbol]
      g[, gene_biotype    := "protein_coding"]
      all_genes[[chr_n]] <- g
      if (chr_n %% 5 == 0) cat("  Chr", chr_n, "done:", nrow(g), "genes\n")
    }
    if (length(all_genes) == 0)
      stop("Cannot obtain gene boundaries: Ensembl and UCSC both unavailable")
    g_all <- rbindlist(all_genes, fill = TRUE)
    # Remove duplicate symbols (keep first occurrence by chr/start)
    g_all <- g_all[!duplicated(hgnc_symbol)]
    cat("  UCSC fallback: ", nrow(g_all), "protein-coding genes\n")
    g_all
  }

  if (is.null(mart)) {
    genes <- use_geneloc_fallback()
  } else {
    genes <- tryCatch({
      g <- getBM(
        attributes = c("hgnc_symbol","ensembl_gene_id","chromosome_name",
                       "start_position","end_position","gene_biotype"),
        filters = c("biotype","chromosome_name"),
        values  = list("protein_coding", as.character(1:22)),
        mart = mart
      )
      g <- as.data.table(g)
      g[, chromosome_name := as.integer(chromosome_name)]
      g <- g[!is.na(chromosome_name)]
      cat("  Fetched", nrow(g), "protein-coding genes\n")
      g
    }, error = function(e) {
      cat("  getBM failed:", conditionMessage(e), "\n")
      use_geneloc_fallback()
    })
  }
  saveRDS(genes, gene_cache)
}

# ── 3. Assign SNPs to genes via foverlaps (O(N log G)) ───────────────────────
cat("[3/5] Assigning SNPs to genes (foverlaps range join)...\n")
window_kb <- MAGMA_WINDOW_KB

assign_to_genes_fast <- function(ss_dt, genes_dt, label = "") {
  cat("  Processing", nrow(ss_dt), label, "SNPs x", nrow(genes_dt), "genes...\n")

  # Build gene windows table
  gwin <- genes_dt[, .(
    gene    = hgnc_symbol,
    ensembl = ensembl_gene_id,
    chr     = chromosome_name,
    g_start = start_position - window_kb * 1000L,
    g_end   = end_position   + window_kb * 1000L
  )]
  setkey(gwin, chr, g_start, g_end)

  # SNP table with single-point intervals
  snps <- ss_dt[, .(SNP, CHR, BP, P)]
  snps[, BP2 := BP]
  setnames(snps, c("CHR","BP","BP2"), c("chr","snp_start","snp_end"))
  setkey(snps, chr, snp_start, snp_end)

  # Range join
  hits <- foverlaps(snps, gwin, by.x = c("chr","snp_start","snp_end"),
                              by.y = c("chr","g_start","g_end"),
                              nomatch = 0L)

  # Aggregate per gene: n_snps, min_p, Sidak-corrected gene p
  # NOTE: Sidak assumes SNP independence within the gene window.
  # SNPs in LD will cause gene_p to be over-conservative (effective N < n_snps).
  # Real MAGMA uses LD-aware regression; this is an approximation.
  result <- hits[, .(
    n_snps    = .N,
    min_snp_p = min(P),
    gene_p    = 1 - (1 - min(P))^.N,
    method    = "Sidak_proxy"
  ), by = .(gene, ensembl, chr)]

  result <- result[order(gene_p)]
  cat("  Genes tested:", nrow(result), "\n")
  result
}

# ── Run gene analysis: real MAGMA if available, else Sidak proxy ──────────────
run_magma_gene <- function(ss_dt, label) {
  cat("  Running real MAGMA for", label, "...\n")
  snp_file    <- file.path(res_dir, paste0(label, "_snps.txt"))
  annot_pfx   <- file.path(res_dir, paste0(label, "_annot"))
  gene_pfx    <- file.path(res_dir, paste0(label, "_genes"))

  # Write SNP file: SNP first (MAGMA --snp-loc expects col1=SNP col2=CHR col3=BP by default)
  # --pval use=SNP,P ncol=N finds columns by name, so order doesn't matter for that step.
  fwrite(ss_dt[, .(SNP, CHR, BP, P, N)], snp_file, sep = "\t")

  # Annotate SNPs to genes (MAGMA_WINDOW_KB upstream, MAGMA_WINDOW_KB downstream)
  ret_annot <- system2(MAGMA_BIN, args = c(
    "--annotate", paste0("window=", MAGMA_WINDOW_KB, ",", MAGMA_WINDOW_KB),
    "--snp-loc", snp_file,
    "--gene-loc", MAGMA_GENE_LOC,
    "--out", annot_pfx
  ), stdout = FALSE, stderr = FALSE)

  annot_file <- paste0(annot_pfx, ".genes.annot")
  if (!file.exists(annot_file)) annot_file <- paste0(annot_pfx, ".genes.annot.txt")  # MAGMA v1.10 appends .txt
  if (ret_annot != 0 || !file.exists(annot_file)) {
    cat("  MAGMA annotate failed — falling back to Sidak proxy\n")
    return(NULL)
  }

  # Gene-based analysis
  ret_gene <- system2(MAGMA_BIN, args = c(
    "--bfile", MAGMA_BFILE,
    "--gene-annot", annot_file,
    "--pval", snp_file, "use=SNP,P", "ncol=N",
    "--gene-model", "snp-wise=mean",
    "--out", gene_pfx
  ), stdout = FALSE, stderr = FALSE)

  gene_out <- paste0(gene_pfx, ".genes.out")
  if (!file.exists(gene_out)) gene_out <- paste0(gene_pfx, ".genes.out.txt")  # MAGMA v1.10 appends .txt
  if (ret_gene != 0 || !file.exists(gene_out)) {
    cat("  MAGMA gene analysis failed — falling back to Sidak proxy\n")
    return(NULL)
  }

  result <- fread(gene_out)
  # MAGMA v1.10 .genes.out columns: GENE CHR START STOP NSNPS NPARAM N ZSTAT P
  if (length(intersect(toupper(names(result)), c("GENE","P"))) < 2) {
    cat("  MAGMA output missing required columns — falling back to Sidak proxy\n")
    return(NULL)
  }
  # Normalize column names to uppercase for consistent access
  setnames(result, names(result), toupper(names(result)))

  # MAGMA's GENE column is an Entrez ID -- map to HGNC symbol so downstream
  # scripts (09b, TWAS overlap, drug-target lookup, presentation) that key on
  # gene SYMBOL keep working unchanged.
  gi_file <- file.path(REF_DIR, "Homo_sapiens.gene_info.gz")
  id2sym <- fread(gi_file, select = c("GeneID","Symbol"), colClasses = list(character = "GeneID"))
  result[, GENE := as.character(GENE)]
  result <- merge(result, id2sym, by.x = "GENE", by.y = "GeneID", all.x = TRUE)
  n_unmapped <- sum(is.na(result$Symbol))
  if (n_unmapped > 0) cat("  ", n_unmapped, "/", nrow(result), "Entrez IDs had no Symbol mapping (kept as Entrez ID)\n")
  result[is.na(Symbol), Symbol := GENE]

  result_std <- result[, .(
    gene      = Symbol,
    ensembl   = GENE,  # Entrez ID (MAGMA's native gene identifier; not actually Ensembl, kept for column compatibility)
    chr       = CHR,
    n_snps    = NSNPS,
    min_snp_p = NA_real_,
    gene_p    = P,
    method    = "MAGMA"
  )]
  result_std[order(gene_p)]
}

if (magma_ok) {
  ad_genes  <- run_magma_gene(ad,  "AD")
  scz_genes <- run_magma_gene(scz, "SCZ")
  # Fall back to Sidak if MAGMA failed
  if (is.null(ad_genes))  ad_genes  <- assign_to_genes_fast(ad,  genes, label = "AD")
  if (is.null(scz_genes)) scz_genes <- assign_to_genes_fast(scz, genes, label = "SCZ")
} else {
  ad_genes  <- assign_to_genes_fast(ad,  genes, label = "AD")
  scz_genes <- assign_to_genes_fast(scz, genes, label = "SCZ")
}

fwrite(ad_genes,  file.path(res_dir, "AD_gene_pval.tsv"),  sep = "\t")
fwrite(scz_genes, file.path(res_dir, "SCZ_gene_pval.tsv"), sep = "\t")
cat("  Gene-level p-values saved\n")

# ── 4. Top genes and shared hits ──────────────────────────────────────────────
cat("[4/5] Top gene-level results...\n")

p_thresh <- PVAL_MAGMA

sig_ad  <- ad_genes[gene_p  < p_thresh]
sig_scz <- scz_genes[gene_p < p_thresh]
cat("  AD significant genes (P <", p_thresh, "):", nrow(sig_ad), "\n")
if (nrow(sig_ad) > 0) print(head(sig_ad, 20))
cat("  SCZ significant genes (P <", p_thresh, "):", nrow(sig_scz), "\n")
if (nrow(sig_scz) > 0) print(head(sig_scz, 20))

cat("[5/5] Shared significant genes...\n")
# Exclude empty/NA gene symbols (unnamed Ensembl entries without HGNC symbol)
shared <- intersect(
  sig_ad$gene[!is.na(sig_ad$gene)  & sig_ad$gene  != ""],
  sig_scz$gene[!is.na(sig_scz$gene) & sig_scz$gene != ""]
)
cat("  Shared genes (significant in both):", length(shared), "\n")
if (length(shared) > 0) cat(" ", paste(shared, collapse = ", "), "\n")

# Save shared genes table
if (length(shared) > 0) {
  # Deduplicate by gene (take row with minimum gene_p) before merging
  # to avoid Cartesian join from duplicate gene symbols across overlapping windows
  ad_uniq  <- ad_genes[gene %in% shared][order(gene_p)][!duplicated(gene),
                .(gene, ensembl, chr, n_snps_ad=n_snps, gene_p_ad=gene_p)]
  scz_uniq <- scz_genes[gene %in% shared][order(gene_p)][!duplicated(gene),
                .(gene, n_snps_scz=n_snps, gene_p_scz=gene_p)]
  shared_dt <- merge(ad_uniq, scz_uniq, by = "gene")
  fwrite(shared_dt, file.path(res_dir, "shared_genes.tsv"), sep = "\t")
  cat("  Shared gene table saved (", nrow(shared_dt), "genes )\n")
  cat("\nTop shared genes:\n")
  print(shared_dt[order(pmin(gene_p_ad, gene_p_scz))][1:min(20, .N)])
}

cat("\n=== [09] Gene analysis done:", format(Sys.time()), "===\n")
