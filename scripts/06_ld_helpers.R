# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): LD-matrix and allele-alignment functions shared by 06, 06e and 06f
# Manuscript: Sec 2.4, 3.5
# Run on: sourced by 06_susie_coloc.R, 06e_susie_credible_sets.R, 06f_susie_ld_diagnostic.R
# Main outputs: none (helper functions)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 06_ld_helpers.R
#
# R1 correction (2026-12-15). The three scripts that use a reference LD matrix (coloc.susie
# in 06 and 06e, the kriging_rss diagnostic in 06f) each built the matrix with
#     plink --bfile <1000G EUR> --extract <snps> --r square
# and then labelled its rows and columns with the SNP list that was passed to --extract.
# Two things were wrong with that:
#
#   1. Order. plink writes the matrix in the order of the variants in the .bim file
#      (genomic position). The SNP list came from merge(..., by = "SNP") followed by
#      intersect(), so it was in alphabetical rsID order. Row i of the LD matrix was
#      therefore not the variant in position i of the summary statistics.
#   2. Sign. The correlation r is signed with respect to the reference panel's A1 allele,
#      while the z-scores were signed with respect to each GWAS's own effect allele.
#
# With either problem the LD matrix does not describe the summary statistics: SuSiE cannot
# fit them, and kriging_rss flags many variants wherever LD is strong. The earlier
# non-convergence of coloc.susie and the earlier "LD-discrepant" percentages
# (results/susie_coloc/susie_ld_diagnostic.tsv before this correction) were obtained under
# these two problems and must not be read as a property of the 1000 Genomes panel. The
# chr17q21.31 diagnostics in 13k_mapt_region_diagnostics.R already ordered and aligned the
# matrix correctly. The functions below fix both points for 06, 06e and 06f:
#
#   compute_ld_matrix()   returns the matrix in the order of the SNPs that were asked for,
#                         using the variant order plink itself reports (--write-snplist),
#                         with alleles kept as in the .bim (--keep-allele-order);
#   align_to_reference()  flips BETA so that it refers to the .bim A1 allele, and drops
#                         variants whose alleles do not match the panel or are
#                         strand-ambiguous (A/T, C/G).
#
# coloc.abf does not use LD or effect direction, so the Table 3 results of the loci that were
# tested are not affected by these two points. A third correction, resolve_duplicate_rsids()
# below, concerns the loci that the scan had left untested.

.comp <- c(A = "T", C = "G", G = "C", T = "A")

# Class of each GWAS variant relative to the reference alleles.
#   a1, a2: GWAS effect allele and other allele;  r1, r2: A1 and A2 of the reference .bim
allele_class <- function(a1, a2, r1, r2) {
  a1 <- toupper(a1); a2 <- toupper(a2); r1 <- toupper(r1); r2 <- toupper(r2)
  c1 <- unname(.comp[a1]); c2 <- unname(.comp[a2])        # NA for anything but A/C/G/T
  snv <- !is.na(c1) & !is.na(c2)
  out <- rep("mismatch", length(a1))
  out[snv & c1 == r1 & c2 == r2] <- "flip_same"
  out[snv & c1 == r2 & c2 == r1] <- "flip_swapped"
  out[a1 == r2 & a2 == r1] <- "swapped"
  out[a1 == r1 & a2 == r2] <- "same"
  out[paste0(a1, a2) %in% c("AT", "TA", "CG", "GC")] <- "ambiguous"
  out
}

# Keeps the variants that can be matched to the reference panel and makes BETA refer to the
# panel's A1 allele. `dt` needs the columns A1, A2, BETA, REF_A1, REF_A2.
align_to_reference <- function(dt, label = "") {
  cls <- allele_class(dt$A1, dt$A2, dt$REF_A1, dt$REF_A2)
  keep <- cls %in% c("same", "swapped", "flip_same", "flip_swapped")
  sgn <- ifelse(cls %in% c("swapped", "flip_swapped"), -1, 1)
  out <- dt[keep, ]
  out$BETA <- out$BETA * sgn[keep]
  cat(sprintf("  %s allele alignment to the LD panel: %d same, %d swapped, %d strand-flipped, %d ambiguous (dropped), %d mismatched (dropped)\n",
              label, sum(cls == "same"), sum(cls == "swapped"),
              sum(cls %in% c("flip_same", "flip_swapped")), sum(cls == "ambiguous"),
              sum(cls == "mismatch")))
  out
}

# TRUE when the two GWAS alleles are the two alleles of the reference variant, in either order
# and on either strand. Used to decide which row of a repeated rsID is the panel's variant.
same_variant_as_reference <- function(a1, a2, r1, r2) {
  a1 <- toupper(a1); a2 <- toupper(a2); r1 <- toupper(r1); r2 <- toupper(r2)
  c1 <- unname(.comp[a1]); c2 <- unname(.comp[a2])        # NA for anything but A/C/G/T
  direct  <- (a1 == r1 & a2 == r2) | (a1 == r2 & a2 == r1)
  flipped <- !is.na(c1) & !is.na(c2) & ((c1 == r1 & c2 == r2) | (c1 == r2 & c2 == r1))
  direct | flipped
}

# R1 correction (2026-12-15). An rsID can be on more than one row of a GWAS file: a
# multi-allelic site has one row for each alternative allele. coloc.abf stops with
# "duplicated snps found" when such an rsID lies in the window, and the scan in
# 06_susie_coloc.R caught that error without a message, so the locus was not tested and was
# missing from the result files (19 of the 62 AD-lead loci and 62 of the 153 SCZ-lead loci
# outside the MHC). The text of the first submission attributed the untested loci to the
# minimum number of shared SNPs; no locus was below that minimum.
#
# For an rsID with more than one row, this function keeps the row whose two alleles are the
# alleles of the reference panel, which is the variant that the rsID, the position and the LD
# refer to. If no row or more than one row matches, all rows of that rsID are removed. rsIDs
# that occur once are not touched, so the loci that were tested before give the same result.
# `dt` needs the columns SNP, A1, A2, REF_A1, REF_A2.
resolve_duplicate_rsids <- function(dt, label = "") {
  dup_rows <- which(dt$SNP %in% unique(dt$SNP[duplicated(dt$SNP)]))
  if (length(dup_rows) == 0) {
    cat(sprintf("  %s: no rsID occurs more than once\n", label))
    return(dt)
  }
  ok <- same_variant_as_reference(dt$A1[dup_rows], dt$A2[dup_rows], dt$REF_A1[dup_rows], dt$REF_A2[dup_rows])
  n_match <- tapply(ok, dt$SNP[dup_rows], sum)             # matching rows of each repeated rsID
  keep_id <- names(n_match)[n_match == 1]
  keep_row <- dup_rows[ok & dt$SNP[dup_rows] %in% keep_id]
  drop_row <- setdiff(dup_rows, keep_row)
  cat(sprintf("  %s: %d rsIDs on more than one row (%d rows); for %d the row with the panel's alleles was kept, %d rsIDs were removed (no row or several rows matched); %d rows removed\n",
              label, length(n_match), length(dup_rows), length(keep_id), length(n_match) - length(keep_id), length(drop_row)))
  out <- dt[-drop_row, ]
  stopifnot(!anyDuplicated(out$SNP))
  out
}

find_plink <- function() {
  p <- unname(Sys.which("plink"))
  if (nzchar(p)) return(p)
  if (exists("PLINK_BIN") && file.exists(PLINK_BIN)) return(PLINK_BIN)
  ""
}

# Reads <prefix>.ld (square matrix) and <prefix>.snplist (the variant order plink used) and
# returns the matrix for `snps`, in the order of `snps`. Variants that are monomorphic in the
# panel (plink writes "nan") or missing from it are left out, so callers must restrict their
# summary statistics to rownames() of the result.
read_plink_ld <- function(prefix, snps) {
  ld_file <- paste0(prefix, ".ld"); sl_file <- paste0(prefix, ".snplist")
  if (!file.exists(ld_file) || !file.exists(sl_file)) return(NULL)
  ord <- readLines(sl_file)
  v <- scan(ld_file, what = numeric(), na.strings = c("nan", "-nan", "NA"), quiet = TRUE)
  if (length(v) != length(ord)^2)
    stop(sprintf("LD matrix has %d values but the SNP list has %d variants", length(v), length(ord)))
  m <- matrix(v, nrow = length(ord), byrow = TRUE)
  first <- !duplicated(ord)                               # an rsID listed twice in the .bim
  m <- m[first, first, drop = FALSE]; ord <- ord[first]
  dimnames(m) <- list(ord, ord)
  keep <- snps[snps %in% ord]
  m <- m[keep, keep, drop = FALSE]
  ok <- !is.na(diag(m))
  m <- m[ok, ok, drop = FALSE]
  ok <- rowSums(is.na(m)) == 0
  m[ok, ok, drop = FALSE]
}

compute_ld_matrix <- function(snps, bfile) {
  plink_bin <- find_plink()
  if (!nzchar(plink_bin)) return(NULL)
  snp_file <- tempfile(fileext = ".txt")
  tmp_out  <- tempfile()
  writeLines(snps, snp_file)
  system2(plink_bin, args = c(
    "--bfile", bfile, "--extract", snp_file,
    "--r", "square", "--keep-allele-order", "--write-snplist",
    "--out", tmp_out, "--silent"
  ), stdout = FALSE, stderr = FALSE)
  m <- read_plink_ld(tmp_out, snps)
  unlink(c(snp_file, paste0(tmp_out, c(".ld", ".snplist", ".log", ".nosex"))))
  if (is.null(m) || nrow(m) == 0) return(NULL)
  m
}


# SuSiE with an exact purity filter (R1, 2026-12-15).
# SuSiE keeps a credible set only if the smallest absolute correlation among its variants (its
# "purity") is at least 0.5. For a set of more than 100 variants, susieR by default computes this
# value from a random sample of 100 of them (argument n_purity), so the value, and with it the
# decision to keep or drop a large set, can differ from run to run. The credible sets at
# chr17q21.31 hold more than 1,200 variants. n_purity = Inf uses all variants of a set, which
# makes the filter exact and the result repeatable. runsusie() passes the argument on to susieR.
run_susie_exact_purity <- function(dataset) coloc::runsusie(dataset, n_purity = Inf)
