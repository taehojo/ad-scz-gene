# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): LD-consistency diagnostic (susieR::kriging_rss) at the candidate lead SNPs
# Manuscript: Sec 3.5
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/susie_coloc/susie_ld_diagnostic.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 06f_susie_ld_diagnostic.R
# LD-consistency diagnostic for the PP.H4 candidate lead SNPs. susieR::kriging_rss() flags
# variants whose observed z-score differs from the value the LD matrix predicts from the
# other variants' z-scores. A high percentage means that the LD matrix does not fit the
# summary statistics, either because the reference panel differs from the GWAS samples or
# because the variants are not harmonized.
#
# R1 correction (2026-12-15). The earlier version of this script labelled the plink LD
# matrix (genomic order) with an rsID-sorted SNP list and did not align the effect alleles
# to the panel, so its percentages (71.8-87.3% at chr17q21.31) measured that mismatch and
# not the reference panel. The matrix order and the allele alignment are now handled by
# 06_ld_helpers.R; strand-ambiguous variants are dropped. This version writes the corrected
# table and keeps the earlier one as susie_ld_diagnostic_UNALIGNED_superseded.tsv.
suppressPackageStartupMessages({
  library(susieR)
  library(data.table)
})

source("C:/AD_Schizo/config.R")
source(file.path(BASE_DIR, "scripts/06_ld_helpers.R"))   # compute_ld_matrix(), align_to_reference()
res_dir <- file.path(RES_DIR, "susie_coloc")

cat("=== [06f] SuSiE LD diagnostic start:", format(Sys.time()), "===\n")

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
# rsIDs on more than one row are resolved first, as in 06_susie_coloc.R (see 06_ld_helpers.R)
ad  <- align_to_reference(resolve_duplicate_rsids(load_sumstats(AD_PREP_GZ,  "AD"),  "AD"),  "AD")
scz <- align_to_reference(resolve_duplicate_rsids(load_sumstats(SCZ_PREP_GZ, "SCZ"), "SCZ"), "SCZ")

cat("Loci to diagnose:", nrow(all_h4), "\n")

diagnose_one <- function(lead_snp, locus_chr, locus_start, locus_stop, trait_label, n) {
  src <- if (trait_label == "AD") ad else scz
  reg <- src[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  other <- if (trait_label == "AD") scz else ad
  other_reg <- other[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  common <- intersect(reg$SNP, other_reg$SNP)  # SNPs shared by AD and SCZ only, as in 06e
  if (length(common) < COLOC_MIN_SNPS) {
    cat("  ", lead_snp, trait_label, ": too few shared SNPs, skipping\n"); return(NULL)
  }
  ld <- compute_ld_matrix(common, MERGED_PLINK)
  if (is.null(ld)) { cat("  ", lead_snp, trait_label, ": LD computation failed\n"); return(NULL) }
  common <- rownames(ld)                      # polymorphic in the panel, in the order of the LD matrix

  sub <- reg[match(common, reg$SNP)]
  stopifnot(identical(sub$SNP, common))
  z <- sub$BETA / sub$SE                      # BETA refers to the panel's A1 allele

  kr <- tryCatch(kriging_rss(z, ld, n = n), error = function(e) {
    cat("  ", lead_snp, trait_label, ": kriging_rss error -", conditionMessage(e), "\n"); NULL
  })
  if (is.null(kr)) return(NULL)

  cd <- kr$conditional_dist
  cd$snp <- common
  n_flagged_2 <- sum(abs(cd$z_std_diff) > 2, na.rm = TRUE)
  n_flagged_3 <- sum(abs(cd$z_std_diff) > 3, na.rm = TRUE)
  worst <- cd[order(-abs(cd$z_std_diff)), ][1:min(3, nrow(cd)), ]

  cat(sprintf("  %s %s: of %d SNPs, |z_std_diff|>2: %d (%.1f%%), >3: %d (%.1f%%)\n",
              lead_snp, trait_label, nrow(cd),
              n_flagged_2, 100*n_flagged_2/nrow(cd),
              n_flagged_3, 100*n_flagged_3/nrow(cd)))
  cat(sprintf("    worst SNP: %s\n",
              paste(sprintf("%s(z_std_diff=%.2f)", worst$snp, worst$z_std_diff), collapse=", ")))

  data.table(lead_snp = lead_snp, chr = locus_chr, trait = trait_label,
             n_snp = nrow(cd), n_flagged_2 = n_flagged_2, n_flagged_3 = n_flagged_3,
             pct_flagged_2 = round(100*n_flagged_2/nrow(cd), 1),
             pct_flagged_3 = round(100*n_flagged_3/nrow(cd), 1))
}

out <- rbindlist(lapply(seq_len(nrow(all_h4)), function(i) {
  row <- all_h4[i]
  if (MHC_EXCLUDE && row$chr == MHC_CHR && row$locus_start < MHC_BP_END && row$locus_stop > MHC_BP_START) {
    cat("[", i, "/", nrow(all_h4), "]", row$lead_snp, ": MHC, excluded\n"); return(NULL)
  }
  cat("[", i, "/", nrow(all_h4), "]", row$lead_snp, "chr", row$chr, "\n")
  rbind(
    diagnose_one(row$lead_snp, row$chr, row$locus_start, row$locus_stop, "AD",  N_AD),
    diagnose_one(row$lead_snp, row$chr, row$locus_start, row$locus_stop, "SCZ", N_SCZ)
  )
}), fill = TRUE)

if (nrow(out) > 0) {
  old_f <- file.path(res_dir, "susie_ld_diagnostic.tsv")
  keep_f <- file.path(res_dir, "susie_ld_diagnostic_UNALIGNED_superseded.tsv")
  if (file.exists(old_f) && !file.exists(keep_f)) file.rename(old_f, keep_f)
  fwrite(out, file.path(res_dir, "susie_ld_diagnostic.tsv"), sep = "\t")
  cat("\n=== Summary ===\n")
  print(out)
  cat(sprintf("\nSaved: %s\n", file.path(res_dir, "susie_ld_diagnostic.tsv")))
} else {
  cat("No diagnostic results (all loci skipped/failed).\n")
}

cat("\n=== [06f] done:", format(Sys.time()), "===\n")
