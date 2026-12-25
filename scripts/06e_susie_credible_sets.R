# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): SuSiE credible sets at the PP.H4 candidate loci
# Manuscript: Sec 3.5
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/susie_coloc/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 06e_susie_credible_sets.R
# Re-extracts SuSiE credible-set count/size for each H4 candidate locus
# (06_susie_coloc.R computes coloc.susie() but never saved susie_get_cs()
# output, so single- vs multi-causal-variant interpretation wasn't directly
# checkable from saved files). Reuses the already-saved locus list
# (coloc_H4_candidates.tsv) instead of redoing GWAS-significant-locus
# discovery/clumping.
#
# Outputs (results/susie_coloc/):
#   coloc_susie_credible_sets.tsv   one row per lead SNP and trait: number and sizes of the
#                                   credible sets that SuSiE kept (purity >= 0.5, computed from all
#                                   variants of a set; see run_susie_exact_purity in 06_ld_helpers.R),
#                                   and the highest coloc.susie PP.H4 of the locus
#   coloc_susie_sets_before_purity_filter.tsv
#                                   one row per 95% set of each fit before the purity filter: number
#                                   of variants, smallest, mean and median absolute correlation among
#                                   them, whether SuSiE kept the set, and whether it holds the lead SNP
#                                   (added 2026-12-15, R1)
#   coloc_susie_all_pairs.tsv       one row per pair of credible sets (AD set x SCZ set) with all
#                                   five posterior probabilities, the size of each set and whether
#                                   the lead SNP of the window is in it (added 2026-12-15, R1)

library(coloc)
library(susieR)
library(data.table)

source("C:/AD_Schizo/config.R")
source(file.path(BASE_DIR, "scripts/06_ld_helpers.R"))   # compute_ld_matrix(), align_to_reference()
res_dir <- file.path(RES_DIR, "susie_coloc")

cat("=== [06e] SuSiE credible-set extraction start:", format(Sys.time()), "===\n")

# Only the variants of the candidate windows are needed. The panel (10 million variants) and the
# AD file (21 million rows) are read in blocks of rows, as in 06_susie_coloc.R; read at once they
# need about 5 GB of memory.
BIM_TYPES  <- c(CHR = "integer", SNP = "character", CM = "numeric", BP = "integer",
                REF_A1 = "character", REF_A2 = "character")
GWAS_TYPES <- c(SNP = "character", A1 = "character", A2 = "character", BETA = "numeric",
                SE = "numeric", P = "numeric", N = "numeric")
read_rows <- function(file, types, keep, header = TRUE, block_rows = 1000000L) {
  con <- gzfile(file, "rt")
  on.exit(close(con))
  if (header) stopifnot(identical(strsplit(readLines(con, 1L), "\t")[[1]], names(types)))
  out <- list()
  repeat {
    lines <- readLines(con, block_rows)
    if (length(lines) == 0) break
    dt <- fread(text = lines, sep = "\t", header = FALSE, colClasses = unname(types), col.names = names(types))
    out[[length(out) + 1L]] <- dt[which(keep(dt))]
  }
  rbindlist(out)
}
all_h4 <- fread(file.path(res_dir, "coloc_H4_candidates.tsv"))
bim <- read_rows(paste0(MERGED_PLINK, ".bim"), BIM_TYPES, header = FALSE, keep = function(d)
  !is.na(all_h4[d, on = .(chr = CHR, locus_start <= BP, locus_stop >= BP), mult = "first", which = TRUE]))
bim <- bim[, .(SNP, CHR, BP, REF_A1, REF_A2)]

load_sumstats <- function(gz_file, label) {
  dt <- read_rows(gz_file, GWAS_TYPES, keep = function(d) d$SNP %chin% bim$SNP)
  dt <- merge(dt, bim, by = "SNP", all.x = FALSE)
  cat("  ", label, "SNPs in the candidate windows:", nrow(dt), "\n")
  dt
}
# R1 correction (2026-12-15): effects aligned to the LD panel's A1 allele, and the LD matrix
# returned in the order of the requested SNPs (see 06_ld_helpers.R).
# rsIDs on more than one row are resolved first, as in 06_susie_coloc.R (see 06_ld_helpers.R)
ad  <- align_to_reference(resolve_duplicate_rsids(load_sumstats(AD_PREP_GZ,  "AD"),  "AD"),  "AD")
scz <- align_to_reference(resolve_duplicate_rsids(load_sumstats(SCZ_PREP_GZ, "SCZ"), "SCZ"), "SCZ")

cat("Loci to re-examine:", nrow(all_h4), "\n")

pairs_list <- list()        # coloc.susie result of every pair of credible sets, filled by run_one()
sets_list  <- list()        # every 95% set of every fit, before the purity filter, filled by run_one()

cs_summary <- function(susie_fit, label) {
  if (is.null(susie_fit$sets) || is.null(susie_fit$sets$cs) || length(susie_fit$sets$cs) == 0) {
    return(data.table(trait = label, n_cs = 0L, cs_sizes = NA_character_, purity_min = NA_real_))
  }
  sizes <- sapply(susie_fit$sets$cs, length)
  purity <- if (!is.null(susie_fit$sets$purity)) min(susie_fit$sets$purity[, 1]) else NA_real_
  data.table(trait = label, n_cs = length(susie_fit$sets$cs),
             cs_sizes = paste(sizes, collapse = ","), purity_min = purity)
}

run_one <- function(lead_snp, locus_chr, locus_start, locus_stop) {
  if (MHC_EXCLUDE && locus_chr == MHC_CHR && locus_start < MHC_BP_END && locus_stop > MHC_BP_START) {
    cat("  ", lead_snp, ": MHC, excluded\n"); return(NULL)
  }
  ad_reg  <- ad[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  scz_reg <- scz[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  common  <- intersect(ad_reg$SNP, scz_reg$SNP)
  if (length(common) < COLOC_MIN_SNPS) { cat("  ", lead_snp, ": too few common SNPs\n"); return(NULL) }

  ld <- compute_ld_matrix(common, MERGED_PLINK)
  if (is.null(ld)) { cat("  ", lead_snp, ": LD unavailable\n"); return(NULL) }
  common <- rownames(ld)                      # polymorphic in the panel, in the order of the LD matrix

  ad_sub  <- ad_reg[match(common, ad_reg$SNP)]
  scz_sub <- scz_reg[match(common, scz_reg$SNP)]
  stopifnot(identical(ad_sub$SNP, common), identical(scz_sub$SNP, common))

  ds1 <- list(beta = ad_sub$BETA,  varbeta = ad_sub$SE^2,
              N = N_AD,  s = S_AD,  type = "cc", snp = ad_sub$SNP, LD = ld)
  ds2 <- list(beta = scz_sub$BETA, varbeta = scz_sub$SE^2,
              N = N_SCZ, s = S_SCZ, type = "cc", snp = scz_sub$SNP, LD = ld)

  tryCatch({
    s1 <- run_susie_exact_purity(ds1)     # purity from all variants of a set (06_ld_helpers.R)
    s2 <- run_susie_exact_purity(ds2)
    res <- coloc.susie(s1, s2)
    # Every 95% set before the purity filter, with its exact purity (smallest, mean and median
    # absolute correlation among its variants). SuSiE keeps a set only if the smallest value is at
    # least 0.5; coloc.susie uses the sets that were kept. The rows go to
    # coloc_susie_sets_before_purity_filter.tsv and to the log.
    for (tr in list(list(s1, "AD"), list(s2, "SCZ"))) {
      a <- susieR::susie_get_cs(tr[[1]], Xcorr = ld, min_abs_corr = 0, n_purity = Inf)
      if (length(a$cs) == 0) { cat(sprintf("    %s: no 95%% set\n", tr[[2]])); next }
      kept <- names(a$cs) %in% names(tr[[1]]$sets$cs)
      stopifnot(identical(kept, a$purity[, 1] >= 0.5))       # the sets kept are those with purity >= 0.5
      sets_list[[paste(lead_snp, tr[[2]])]] <<- data.table(
        lead_snp = lead_snp, chr = locus_chr, n_snps = length(common), trait = tr[[2]],
        effect = names(a$cs), n_variants = sapply(a$cs, length),
        min_abs_r = a$purity[, 1], mean_abs_r = a$purity[, 2], median_abs_r = a$purity[, 3],
        kept = kept, contains_lead_snp = sapply(a$cs, function(ix) lead_snp %in% common[ix]))
      cat(sprintf("    %s, 95%% sets before the purity filter (variants: min/mean/median |r|, * = kept): %s\n", tr[[2]],
                  paste(sprintf("%d: %.3f/%.3f/%.3f%s", sapply(a$cs, length), a$purity[, 1], a$purity[, 2],
                                a$purity[, 3], ifelse(kept, "*", "")), collapse = "; ")))
    }
    # the table of all pairs is extra output: a failure here must not change the main result
    tryCatch({
      if (!is.null(res$summary) && nrow(res$summary) > 0) {
        sm <- as.data.table(res$summary)
        # idx1 and idx2 are the rows of the single-effect matrices; the credible sets are named L<row>
        cs_of <- function(fit, idx) fit$sets$cs[[paste0("L", idx)]]
        stopifnot(all(paste0("L", sm$idx1) %in% names(s1$sets$cs)), all(paste0("L", sm$idx2) %in% names(s2$sets$cs)))
        pairs_list[[lead_snp]] <<- data.table(
          lead_snp = lead_snp, chr = locus_chr, n_snps = length(common),
          cs_AD = sm$idx1, cs_SCZ = sm$idx2,
          cs_AD_size  = sapply(sm$idx1, function(i) length(cs_of(s1, i))),
          cs_SCZ_size = sapply(sm$idx2, function(i) length(cs_of(s2, i))),
          lead_in_cs_AD  = sapply(sm$idx1, function(i) lead_snp %in% common[cs_of(s1, i)]),
          lead_in_cs_SCZ = sapply(sm$idx2, function(i) lead_snp %in% common[cs_of(s2, i)]),
          top_snp_AD = sm$hit1, top_snp_SCZ = sm$hit2,
          PP.H0 = sm$PP.H0.abf, PP.H1 = sm$PP.H1.abf, PP.H2 = sm$PP.H2.abf,
          PP.H3 = sm$PP.H3.abf, PP.H4 = sm$PP.H4.abf)
      }
    }, error = function(e) cat("  ", lead_snp, ": table of credible-set pairs not written -", conditionMessage(e), "\n"))
    best_h4 <- if (!is.null(res$summary) && nrow(res$summary) > 0) max(res$summary$PP.H4.abf) else NA_real_
    best_h3 <- if (!is.na(best_h4)) res$summary$PP.H3.abf[which.max(res$summary$PP.H4.abf)] else NA_real_
    rbind(
      data.table(lead_snp = lead_snp, chr = locus_chr, n_snps = length(common),
                 susie_converged = isTRUE(s1$converged), best_susie_H4 = best_h4, susie_H3_at_best = best_h3,
                 cs_summary(s1, "AD")),
      data.table(lead_snp = lead_snp, chr = locus_chr, n_snps = length(common),
                 susie_converged = isTRUE(s2$converged), best_susie_H4 = best_h4, susie_H3_at_best = best_h3,
                 cs_summary(s2, "SCZ"))
    )
  }, error = function(e) {
    cat("  ", lead_snp, ": error -", conditionMessage(e), "\n")
    # keep a row for loci where SuSiE fails, so that the failure is on record
    data.table(lead_snp = lead_snp, chr = locus_chr, n_snps = length(common),
               susie_converged = FALSE, best_susie_H4 = NA_real_, susie_H3_at_best = NA_real_,
               trait = NA_character_, n_cs = NA_integer_, cs_sizes = NA_character_,
               purity_min = NA_real_, error = conditionMessage(e))
  })
}

out <- rbindlist(lapply(seq_len(nrow(all_h4)), function(i) {
  row <- all_h4[i]
  cat("[", i, "/", nrow(all_h4), "]", row$lead_snp, "chr", row$chr, "\n")
  run_one(row$lead_snp, row$chr, row$locus_start, row$locus_stop)
}), fill = TRUE)

if (nrow(out) > 0) {
  fwrite(out, file.path(res_dir, "coloc_susie_credible_sets.tsv"), sep = "\t")
  if (length(sets_list) > 0)
    fwrite(rbindlist(sets_list), file.path(res_dir, "coloc_susie_sets_before_purity_filter.tsv"), sep = "\t")
  cat("\n=== Credible set summary ===\n")
  print(out)
  pairs <- rbindlist(pairs_list, fill = TRUE)
  if (nrow(pairs) > 0) {
    fwrite(pairs, file.path(res_dir, "coloc_susie_all_pairs.tsv"), sep = "\t")
    cat("\n=== coloc.susie, every pair of credible sets ===\n")
    print(pairs)
  }
} else {
  cat("No credible-set results produced (all loci skipped/errored).\n")
}

cat("\n=== [06e] done:", format(Sys.time()), "===\n")
