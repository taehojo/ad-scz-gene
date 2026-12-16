#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): Annotation and regional clustering of the 29 shared genes; cross-check with colocalization; GO/KEGG/Reactome over-representation analysis
# Manuscript: Sec 2.10, 3.4, 3.11; Table S13
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/magma/shared_gene_analysis/01_*, 02_*, 03_*
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 09b_magma_shared_gene_analysis.R
# Follow-up analyses of the AD-SCZ MAGMA shared genes (29 genes from the real MAGMA re-test; not the earlier 36-gene Sidak proxy)
#   1. regional cluster classification + annotation
#   2. cross-check against coloc H4 loci
#   3. GO / KEGG / Reactome pathway enrichment (clusterProfiler)
#   4. PPI network (STRINGdb v12 + igraph)
#   5. drug targets (DGIdb API) -- always empty because httr failed to load; the reported
#      drug-target results come from scripts/13b_drug_targets.py -> results/drug_targets/ (Open Targets + curation)
#   6. summary report
#
# Run: Rscript scripts/09b_magma_shared_gene_analysis.R
# Output: results/magma/shared_gene_analysis/

source("C:/AD_Schizo/config.R")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ── Package check/installation helper ───────────────────────────────────────────
check_pkg <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("  [install] %s...\n", pkg))
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos = "https://cran.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE, quiet = TRUE)
    } else {
      install.packages(pkg, repos = "https://cran.r-project.org", quiet = TRUE)
    }
  }
  requireNamespace(pkg, quietly = TRUE)
}

cat("Checking packages...\n")
HAS_CP       <- check_pkg("clusterProfiler", bioc = TRUE)
HAS_ORGHS    <- check_pkg("org.Hs.eg.db",   bioc = TRUE)
HAS_REACTOME <- check_pkg("ReactomePA",      bioc = TRUE)
HAS_STRING   <- check_pkg("STRINGdb",        bioc = TRUE)
HAS_IGRAPH   <- check_pkg("igraph")
HAS_HTTR     <- check_pkg("httr")
HAS_JSONLITE <- check_pkg("jsonlite")
HAS_GGRAPH   <- check_pkg("ggraph")
HAS_GGREPEL  <- check_pkg("ggrepel")

OUT_DIR <- file.path(RES_DIR, "magma", "shared_gene_analysis")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("\n=== [09b] shared-gene follow-up analysis start: %s ===\n\n", format(Sys.time())))

# ── Load data ───────────────────────────────────────────────────────────────────
shared   <- fread(file.path(RES_DIR, "magma", "shared_genes.tsv"))
coloc_h4 <- fread(file.path(RES_DIR, "susie_coloc", "coloc_H4_candidates.tsv"))
ad_all   <- fread(file.path(RES_DIR, "magma", "AD_gene_pval.tsv"))
scz_all  <- fread(file.path(RES_DIR, "magma", "SCZ_gene_pval.tsv"))

# gene_boundaries_hg38.rds -- flexible column-name handling
gb_raw <- readRDS(file.path(RES_DIR, "magma", "gene_boundaries_hg38.rds"))
gb     <- as.data.table(gb_raw)

normalize_col <- function(dt, candidates, target) {
  for (cn in candidates) {
    if (cn %in% names(dt) && !target %in% names(dt)) {
      setnames(dt, cn, target); return(invisible(dt))
    }
  }
}
normalize_col(gb, c("hgnc_symbol","gene_name","symbol","SYMBOL","gene"), "gene")
normalize_col(gb, c("chromosome_name","seqnames","CHR","chrom"), "chr")
normalize_col(gb, c("start_position","txStart","gene_start","chromStart"), "start")
normalize_col(gb, c("end_position","txEnd","gene_end","chromEnd"), "end")
gb <- gb[!is.na(gene) & gene != ""]

cat(sprintf("Data loaded: shared=%d, H4=%d loci, gene boundaries=%d\n",
            nrow(shared), nrow(coloc_h4), nrow(gb)))

# ─────────────────────────────────────────────────────────────────────────────
#  1. Regional cluster classification
# ─────────────────────────────────────────────────────────────────────────────
cat("\n━━━ [1/5] Regional cluster classification ━━━\n")

region_label <- function(chr) {
  fcase(
    chr == 6L,  "MHC (chr6)",
    chr == 8L,  "chr8",
    chr == 11L, "chr11",
    chr == 16L, "chr16p11.2",
    chr == 17L, "chr17q",
    default     = sprintf("chr%d", chr)
  )
}
shared[, region := region_label(chr)]

region_sum <- shared[, .(.N, genes = paste(sort(gene), collapse = ", ")), by = region
                     ][order(-N)]
cat("  Shared genes by region:\n")
for (i in seq_len(nrow(region_sum))) {
  cat(sprintf("    %-18s %2d  %s\n",
              region_sum$region[i], region_sum$N[i], region_sum$genes[i]))
}

# per-gene log10 p-value (mean of the two traits) -- priority score
shared[, logp_ad  := -log10(pmax(gene_p_ad,  1e-300))]
shared[, logp_scz := -log10(pmax(gene_p_scz, 1e-300))]
shared[, priority_score := (logp_ad + logp_scz) / 2]
shared_out <- shared[order(-priority_score)]

fwrite(shared_out, file.path(OUT_DIR, "01_shared_genes_annotated.tsv"), sep = "\t")
cat(sprintf("  saved: 01_shared_genes_annotated.tsv\n"))

# priority-score plot
p_priority <- ggplot(shared_out, aes(x = reorder(gene, priority_score),
                                     y = priority_score, fill = region)) +
  geom_col() +
  coord_flip() +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "AD-SCZ shared genes: priority score",
       subtitle = "(-log10(p_AD) + -log10(p_SCZ)) / 2",
       x = NULL, y = "Priority score", fill = "Region") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "01_priority_barplot.pdf"),
       p_priority, width = 8, height = 10)

# ─────────────────────────────────────────────────────────────────────────────
#  2. Cross-check against coloc H4 loci
# ─────────────────────────────────────────────────────────────────────────────
cat("\n━━━ [2/5] Cross-check against coloc H4 loci ━━━\n")
# H4 locus coordinates are hg19; gene_boundaries is hg38
# hg19->hg38 coordinate shifts in these regions:
#   chr2, chr11: shifts of a few hundred kb or less
#   chr16p11.2: <50kb shift
#   chr17q21: ~0-2 Mb shift (variable)
# -> a +/-1.5 Mb window covers all loci

LOCUS_HALF_WIN <- COLOC_GENE_WINDOW_BP

has_pos <- all(c("start", "end") %in% names(gb))

if (has_pos) {
  gb_shared <- gb[gene %in% shared$gene, .(gene, chr, start, end)]
  gb_shared[, chr_int := suppressWarnings(as.integer(chr))]
  gb_shared[, gene_mid := (start + end) / 2]

  overlap_list <- lapply(seq_len(nrow(coloc_h4)), function(i) {
    locus <- coloc_h4[i]
    locus_mid <- (locus$locus_start + locus$locus_stop) / 2
    hits <- gb_shared[
      chr_int == locus$chr &
      gene_mid >= (locus_mid - LOCUS_HALF_WIN) &
      gene_mid <= (locus_mid + LOCUS_HALF_WIN)
    ]
    if (nrow(hits) == 0) return(NULL)
    data.table(
      lead_snp  = locus$lead_snp,
      locus_chr = locus$chr,
      locus_hg19 = sprintf("%d–%d Mb", locus$locus_start %/% 1e6, locus$locus_stop %/% 1e6),
      H4        = round(locus$H4, 3),
      source    = locus$source,
      gene      = hits$gene,
      gene_pos_hg38 = sprintf("%.2f Mb", hits$gene_mid / 1e6)
    )
  })

  overlap_dt <- rbindlist(Filter(Negate(is.null), overlap_list))

  if (nrow(overlap_dt) > 0) {
    cat("  Shared genes within H4 loci (+/-1.5 Mb window, hg19 coordinates):\n")
    print(overlap_dt[order(locus_chr, gene)])
    fwrite(overlap_dt, file.path(OUT_DIR, "02_coloc_gene_overlap.tsv"), sep = "\t")
    cat(sprintf("  saved: 02_coloc_gene_overlap.tsv (%d rows)\n", nrow(overlap_dt)))
  } else {
    cat("  No position-based overlap -- printing chromosome-based results\n")
  }
} else {
  cat("  gene_boundaries has no start/end columns -- using chromosome-based overlap\n")
}

# chromosome-based overlap (always printed)
chr_overlap <- shared[chr %in% coloc_h4$chr,
                      .(gene, chr, region, logp_ad, logp_scz, priority_score)]
cat("  Shared genes on the same chromosome as a coloc H4 locus:\n")
print(chr_overlap[order(chr, -priority_score)])
fwrite(chr_overlap, file.path(OUT_DIR, "02_coloc_chr_overlap.tsv"), sep = "\t")


# ─────────────────────────────────────────────────────────────────────────────
#  3. GO / KEGG / Reactome pathway enrichment
# ─────────────────────────────────────────────────────────────────────────────
cat("\n━━━ [3/5] Pathway enrichment ━━━\n")

if (HAS_CP && HAS_ORGHS) {
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Hs.eg.db)
    if (HAS_REACTOME) library(ReactomePA)
  })

  # background: all genes tested by MAGMA (union)
  bg_symbol <- union(ad_all$gene, scz_all$gene)
  bg_symbol  <- bg_symbol[!is.na(bg_symbol) & bg_symbol != ""]

  target_entrez <- bitr(shared$gene, fromType = "SYMBOL",
                        toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  bg_entrez     <- bitr(bg_symbol, fromType = "SYMBOL",
                        toType = "ENTREZID", OrgDb = org.Hs.eg.db)

  cat(sprintf("  target: %d/%d genes mapped to Entrez\n", nrow(target_entrez), nrow(shared)))
  cat(sprintf("  background: %d/%d genes mapped\n", nrow(bg_entrez), length(bg_symbol)))

  run_enrich <- function(fn, label, ...) {
    tryCatch(
      fn(...),
      error = function(e) {
        cat(sprintf("  [%s] error: %s\n", label, conditionMessage(e)))
        NULL
      }
    )
  }

  # GO BP
  go_bp <- run_enrich(enrichGO, "GO_BP",
    gene = target_entrez$ENTREZID, universe = bg_entrez$ENTREZID,
    OrgDb = org.Hs.eg.db, ont = "BP",
    pAdjustMethod = "BH", pvalueCutoff = ENRICH_PVAL, qvalueCutoff = ENRICH_QVAL,
    readable = TRUE, minGSSize = ENRICH_MIN_GS, maxGSSize = ENRICH_MAX_GS)

  # GO MF
  go_mf <- run_enrich(enrichGO, "GO_MF",
    gene = target_entrez$ENTREZID, universe = bg_entrez$ENTREZID,
    OrgDb = org.Hs.eg.db, ont = "MF",
    pAdjustMethod = "BH", pvalueCutoff = ENRICH_PVAL, qvalueCutoff = ENRICH_QVAL,
    readable = TRUE, minGSSize = ENRICH_MIN_GS, maxGSSize = ENRICH_MAX_GS)

  # KEGG
  go_kegg <- run_enrich(enrichKEGG, "KEGG",
    gene = target_entrez$ENTREZID, universe = bg_entrez$ENTREZID,
    organism = "hsa", pAdjustMethod = "BH",
    pvalueCutoff = ENRICH_PVAL, qvalueCutoff = ENRICH_QVAL,
    minGSSize = ENRICH_MIN_GS, maxGSSize = ENRICH_MAX_GS)

  # Reactome
  go_reactome <- if (HAS_REACTOME)
    run_enrich(ReactomePA::enrichPathway, "Reactome",
      gene = target_entrez$ENTREZID, universe = bg_entrez$ENTREZID,
      organism = "human", pAdjustMethod = "BH",
      pvalueCutoff = ENRICH_PVAL, qvalueCutoff = ENRICH_QVAL,
      readable = TRUE, minGSSize = ENRICH_MIN_GS, maxGSSize = ENRICH_MAX_GS)
  else NULL

  enrich_list <- list(GO_BP = go_bp, GO_MF = go_mf,
                      KEGG = go_kegg, Reactome = go_reactome)

  # Remove any stale 03_enrich_<label>.tsv from a previous run before this
  # loop runs -- a "no significant term" result below skips fwrite(), which
  # otherwise leaves an old file (possibly from a completely different gene
  # list) on disk looking like current output.
  for (nm in names(enrich_list)) {
    old_f <- file.path(OUT_DIR, sprintf("03_enrich_%s.tsv", nm))
    if (file.exists(old_f)) file.remove(old_f)
  }

  pdf(file.path(OUT_DIR, "03_enrichment_dotplot.pdf"), width = 10, height = 7)
  for (nm in names(enrich_list)) {
    res <- enrich_list[[nm]]
    if (is.null(res)) next
    dt_res <- as.data.table(res)
    if (nrow(dt_res) == 0) {
      cat(sprintf("  [%s] no significant terms\n", nm)); next
    }
    fwrite(dt_res, file.path(OUT_DIR, sprintf("03_enrich_%s.tsv", nm)), sep = "\t")
    cat(sprintf("  [%s] significant terms: %d (top: %s)\n",
                nm, nrow(dt_res), dt_res$Description[1]))
    p <- dotplot(res, showCategory = min(20, nrow(dt_res)),
                 title = sprintf("AD-SCZ shared genes: %s enrichment", nm))
    print(p)
  }
  dev.off()
  cat("  saved: 03_enrichment_dotplot.pdf\n")

} else {
  cat("  clusterProfiler or org.Hs.eg.db not available -- skipping enrichment\n")
  cat("  install: BiocManager::install(c('clusterProfiler','org.Hs.eg.db','ReactomePA'))\n")
}


# ─────────────────────────────────────────────────────────────────────────────
#  4. PPI network (STRINGdb v12)
# ─────────────────────────────────────────────────────────────────────────────
cat("\n━━━ [4/5] PPI network (STRINGdb) ━━━\n")

if (HAS_STRING && HAS_IGRAPH) {
  suppressPackageStartupMessages({
    library(STRINGdb)
    library(igraph)
  })

  str_cache <- file.path(OUT_DIR, "string_cache")
  dir.create(str_cache, showWarnings = FALSE)

  string_db <- tryCatch(
    STRINGdb$new(version = STRING_VERSION, species = 9606,
                 score_threshold = STRING_SCORE_MIN, network_type = "full",
                 input_directory = str_cache),
    error = function(e) {
      cat("  STRINGdb initialisation failed:", conditionMessage(e), "\n"); NULL
    }
  )

  if (!is.null(string_db)) {
    gene_df <- data.frame(gene = shared$gene, stringsAsFactors = FALSE)

    mapped <- tryCatch(
      string_db$map(gene_df, "gene", removeUnmappedRows = TRUE),
      error = function(e) { cat("  mapping failed:", conditionMessage(e), "\n"); NULL }
    )

    if (!is.null(mapped) && nrow(mapped) > 0) {
      cat(sprintf("  STRING mapping: %d/%d genes\n", nrow(mapped), nrow(shared)))

      interactions <- tryCatch(
        string_db$get_interactions(mapped$STRING_id),
        error = function(e) { cat("  interaction query failed:", conditionMessage(e), "\n"); NULL }
      )

      if (!is.null(interactions) && nrow(interactions) > 0) {
        # STRINGdb::get_interactions() returns each edge duplicated (same
        # from/to/score row twice) -- confirmed 2026-06-19, every row in a
        # prior run appeared exactly twice. Dedupe before saving so downstream
        # interaction/degree counts aren't silently inflated 2x.
        interactions <- unique(as.data.table(interactions))
        fwrite(interactions,
               file.path(OUT_DIR, "04_string_interactions.tsv"), sep = "\t")
        cat(sprintf("  interactions: %d pairs (combined_score >= 400, deduplicated)\n", nrow(interactions)))
        cat("  interactions columns:", paste(names(interactions), collapse=", "), "\n")

        # STRINGdb package version differences: older versions name endpoint
        # columns protein1/protein2, newer ones from/to. Detect whichever exists.
        p1_col <- intersect(c("protein1","from"), names(interactions))[1]
        p2_col <- intersect(c("protein2","to"),   names(interactions))[1]
        sc_col <- intersect(c("combined_score","score"), names(interactions))[1]

        # build the igraph object (standardise column names to match the combined_score references below)
        edge_df <- interactions[, c(p1_col, p2_col, sc_col)]
        names(edge_df) <- c("protein1", "protein2", "combined_score")
        g <- graph_from_data_frame(
          d        = edge_df,
          directed = FALSE,
          vertices = data.frame(name = mapped$STRING_id, gene = mapped$gene,
                                stringsAsFactors = FALSE)
        )
        V(g)$label <- V(g)$gene

        # add region information
        gene_region <- shared[, .(gene, region)]
        V(g)$region <- gene_region$region[match(V(g)$gene, gene_region$gene)]

        # Louvain community detection
        comm <- cluster_louvain(g, weights = E(g)$combined_score)
        V(g)$community <- membership(comm)

        comm_dt <- data.table(
          gene      = V(g)$gene,
          STRING_id = V(g)$name,
          community = V(g)$community,
          region    = V(g)$region,
          degree    = degree(g)
        )[order(community, -degree)]
        fwrite(comm_dt, file.path(OUT_DIR, "04_string_communities.tsv"), sep = "\t")

        cat("  communities (Louvain):\n")
        for (cid in sort(unique(comm_dt$community))) {
          genes_in <- comm_dt[community == cid, gene]
          cat(sprintf("    Community %d (%d genes): %s\n",
                      cid, length(genes_in), paste(genes_in, collapse = ", ")))
        }

        # basic igraph plot
        n_comm   <- max(V(g)$community)
        pal      <- rainbow(n_comm, alpha = 0.8)
        v_colors <- pal[V(g)$community]
        v_sizes  <- pmax(degree(g) * 3, 8)

        pdf(file.path(OUT_DIR, "04_string_network_igraph.pdf"), width = 14, height = 12)
        set.seed(42)
        lay <- layout_with_fr(g)
        plot(g,
             layout         = lay,
             vertex.color   = v_colors,
             vertex.size    = v_sizes,
             vertex.label   = V(g)$label,
             vertex.label.cex = 0.65,
             vertex.label.color = "black",
             vertex.frame.color = "white",
             edge.width     = E(g)$combined_score / 300,
             edge.color     = adjustcolor("steelblue", 0.4),
             main           = "AD-SCZ shared-gene PPI network",
             sub            = "STRINGdb v12 | combined_score ≥ 400 | Louvain communities")
        legend("bottomleft",
               legend  = paste("Community", seq_len(n_comm)),
               col     = pal,
               pch     = 19,
               cex     = 0.8,
               bty     = "n")
        dev.off()
        cat("  saved: 04_string_network_igraph.pdf\n")

        # ggraph network (if installed) -- supplementary plot; a failure does not affect the analysis
        if (HAS_GGRAPH && HAS_GGREPEL) {
          tryCatch({
            suppressPackageStartupMessages({ library(ggraph); library(ggrepel) })
            set.seed(42)
            V(g)$deg <- degree(g)
            p_net <- ggraph(g, layout = "fr") +
              geom_edge_link(aes(width = combined_score / 1000,
                                 alpha = combined_score / 1000),
                             colour = "grey50") +
              geom_node_point(aes(colour = factor(community),
                                  size   = deg + 2)) +
              geom_node_text(aes(label = gene, colour = factor(community)),
                             size = 3, repel = TRUE, max.overlaps = 40,
                             fontface = "bold") +
              scale_edge_width(range = c(0.3, 1.8), guide = "none") +
              scale_edge_alpha(range = c(0.15, 0.55), guide = "none") +
              scale_size(range = c(3, 9), guide = "none") +
              scale_colour_brewer(palette = "Set1", name = "Community") +
              labs(title    = "AD-SCZ shared-gene PPI network",
                   subtitle = "STRINGdb v12 (combined score >= 400) | color: Louvain community") +
              theme_graph(base_family = "sans") +
              theme(legend.position = "right",
                    plot.title    = element_text(face = "bold"),
                    plot.subtitle = element_text(colour = "grey40"))
            ggsave(file.path(OUT_DIR, "04_string_network_ggraph.pdf"),
                   p_net, width = 14, height = 11)
            cat("  saved: 04_string_network_ggraph.pdf\n")
          }, error = function(e) cat("  ggraph plot failed (skipped):", conditionMessage(e), "\n"))
        }
      } else {
        cat("  no interaction data (possibly none with score >= 400)\n")
      }
    }
  }
} else {
  cat("  STRINGdb / igraph not available -- skipping the PPI network\n")
  cat("  install: BiocManager::install('STRINGdb'); install.packages('igraph')\n")
}


# ─────────────────────────────────────────────────────────────────────────────
#  5. Drug targets (DGIdb API v2) -- not used in the paper (see header)
# ─────────────────────────────────────────────────────────────────────────────
cat("\n━━━ [5/5] Drug targets (DGIdb) ━━━\n")

if (HAS_HTTR && HAS_JSONLITE) {
  library(httr)
  library(jsonlite)

  # DGIdb v2 API: requests in batches of DGIDB_BATCH_SIZE genes (avoids URL-length limits)
  genes_all  <- shared$gene
  # DGIDB_BATCH_SIZE comes from config.R
  drug_list  <- list()

  for (batch_start in seq(1, length(genes_all), by = DGIDB_BATCH_SIZE)) {
    batch <- genes_all[batch_start:min(batch_start + DGIDB_BATCH_SIZE - 1, length(genes_all))]
    url   <- paste0("https://www.dgidb.org/api/v2/interactions.json?genes=",
                    paste(batch, collapse = ","))

    resp <- tryCatch(
      GET(url, timeout(30), add_headers(Accept = "application/json")),
      error = function(e) {
        cat(sprintf("  API connection failed (batch %d): %s\n",
                    batch_start, conditionMessage(e))); NULL
      }
    )
    if (is.null(resp) || status_code(resp) != 200) next

    parsed <- tryCatch(
      fromJSON(rawToChar(resp$content), simplifyDataFrame = FALSE),
      error = function(e) NULL
    )
    if (is.null(parsed) || is.null(parsed$matchedTerms)) next

    for (term in parsed$matchedTerms) {
      if (length(term$interactions) == 0) next
      for (ix in term$interactions) {
        null_to_na <- function(x, default = NA_character_) if (is.null(x)) default else x
        drug_list[[length(drug_list) + 1]] <- data.table(
          gene         = term$geneName,
          drug         = null_to_na(ix$drugName),
          drug_chembl  = null_to_na(ix$drugChemblId),
          approved     = identical(ix$approved, TRUE),
          int_type     = paste(unlist(ix$interactionTypes), collapse = ";"),
          sources      = paste(unlist(ix$sources), collapse = ";"),
          score        = null_to_na(ix$score, NA_real_)
        )
      }
    }
    Sys.sleep(0.3)  # API rate limiting
  }

  if (length(drug_list) > 0) {
    drug_dt <- rbindlist(drug_list)
    fwrite(drug_dt, file.path(OUT_DIR, "05_drug_targets_all.tsv"), sep = "\t")
    cat(sprintf("  all drug interactions: %d (%d genes)\n",
                nrow(drug_dt), drug_dt[, uniqueN(gene)]))

    fda_dt <- drug_dt[approved == TRUE]
    if (nrow(fda_dt) > 0) {
      fwrite(fda_dt, file.path(OUT_DIR, "05_drug_targets_fda.tsv"), sep = "\t")
      cat(sprintf("  FDA-approved drugs: %d (%d genes)\n",
                  nrow(fda_dt), fda_dt[, uniqueN(gene)]))
      cat("  FDA-approved drugs per gene:\n")
      print(fda_dt[, .(n_drugs = uniqueN(drug)), by = gene][order(-n_drugs)])
    } else {
      cat("  no FDA-approved drugs\n")
    }

    # bar chart of drug counts (top 20)
    gene_ndrug <- drug_dt[, .(n_drugs = uniqueN(drug)), by = gene][order(-n_drugs)]
    top_n      <- min(20L, nrow(gene_ndrug[n_drugs > 0]))
    if (top_n > 0) {
      p_drug <- ggplot(gene_ndrug[1:top_n],
                       aes(x = reorder(gene, n_drugs), y = n_drugs,
                           fill = (gene %in% fda_dt$gene))) +
        geom_col() +
        coord_flip() +
        scale_fill_manual(values = c("TRUE" = "#2563eb", "FALSE" = "#93c5fd"),
                          labels = c("TRUE" = "includes FDA-approved", "FALSE" = "non-approved only"),
                          name   = "Drug status") +
        labs(title = "AD-SCZ shared genes: number of DGIdb drugs",
             x = NULL, y = "Number of drugs") +
        theme_minimal(base_size = 11) +
        theme(legend.position = "bottom")
      ggsave(file.path(OUT_DIR, "05_drug_barplot.pdf"),
             p_drug, width = 8, height = 5)
      cat("  saved: 05_drug_barplot.pdf\n")
    }
  } else {
    cat("  no DGIdb drug data (API unreachable or no response)\n")
    cat("  check the URL: https://www.dgidb.org/api/v2/interactions.json?genes=MAPK3\n")
  }
} else {
  cat("  httr / jsonlite not available -- skipping DGIdb\n")
  cat("  install: install.packages(c('httr','jsonlite'))\n")
}


# ─────────────────────────────────────────────────────────────────────────────
#  6. Summary report
# ─────────────────────────────────────────────────────────────────────────────
cat("\n━━━ Writing the summary report ━━━\n")

top5 <- shared_out[1:min(5, .N), gene]
summary_md <- c(
  "# MAGMA shared-gene follow-up analysis: summary",
  sprintf("Generated: %s", format(Sys.time())),
  "",
  "## Input",
  sprintf("- Shared genes: **%d** (significant for both AD and SCZ in MAGMA, P < 2.5×10⁻⁶)", nrow(shared)),
  sprintf("- coloc H4 loci: %d", nrow(coloc_h4)),
  "",
  "## 1. Regional clusters",
  apply(region_sum, 1, function(r) sprintf("- **%s** (%s genes): %s", r[1], r[2], r[3])),
  "",
  sprintf("Top 5 genes by priority score: %s", paste(top5, collapse = ", ")),
  "→ 01_shared_genes_annotated.tsv | 01_priority_barplot.pdf",
  "",
  "## 2. Cross-check against coloc H4 loci",
  sprintf("- H4 locus chromosomes: %s",
          paste(sort(unique(coloc_h4$chr)), collapse = ", ")),
  sprintf("- Shared genes on the same chromosome: %d",
          nrow(shared[chr %in% coloc_h4$chr])),
  "→ 02_coloc_gene_overlap.tsv | 02_coloc_chr_overlap.tsv",
  "",
  "## 3. Pathway Enrichment (clusterProfiler)",
  if (HAS_CP && HAS_ORGHS) "→ 03_enrich_GO_BP/GO_MF/KEGG/Reactome.tsv | 03_enrichment_dotplot.pdf"
  else "  (package not available -- not run)",
  "",
  "## 4. PPI network (STRINGdb v12)",
  if (HAS_STRING) "→ 04_string_interactions.tsv | 04_string_communities.tsv | 04_string_network_ggraph.pdf"
  else "  (package not available -- not run)",
  "",
  "## 5. Drug targets (DGIdb)",
  if (HAS_HTTR) "→ 05_drug_targets_all.tsv | 05_drug_targets_fda.tsv | 05_drug_barplot.pdf"
  else "  (package not available -- not run)"
)

writeLines(summary_md, file.path(OUT_DIR, "SUMMARY.md"))

cat(sprintf("\n=== [09b] done: %s ===\n", format(Sys.time())))
cat(sprintf("Output directory: %s\n\n", OUT_DIR))

# list of output files
cat("Files written:\n")
out_files <- list.files(OUT_DIR, recursive = FALSE, full.names = FALSE)
for (f in sort(out_files)) cat(sprintf("  %s\n", f))
