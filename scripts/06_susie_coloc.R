# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): Genome-wide coloc.abf at each trait's lead-SNP loci (coloc.susie attempted)
# Manuscript: Sec 2.4, 3.5; Table 3
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/susie_coloc/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 06_susie_coloc.R
# Colocalization analysis: AD vs SCZ using coloc.abf
# Identifies loci with shared causal variants (H4) or independent signals (H3)
#
# The loci are defined in two steps (column scan_step of the result files):
#   1  lead SNPs of each trait from LD clumping (P < 5e-8, r2 < 0.001, 10 Mb), window +-500 kb;
#   2  every genome-wide-significant variant of either trait that lies in none of the tested
#      windows starts a new window, strongest first, until none is left (R1, 2026-12-24).
# Clumping puts a variant into the clump of a stronger lead SNP when r2 > 0.001 within 10 Mb.
# A separate locus several Mb from that lead SNP can therefore be outside its +-500 kb window,
# and before step 2 was added such a locus was not tested. ADAM10 was one of them (in the clump
# of the APH1B lead SNP, 4.5 Mb away). The loci of step 1 and their results have not changed.

library(coloc)
library(susieR)
library(data.table)

source("C:/AD_Schizo/config.R")
source(file.path(BASE_DIR, "scripts/06_ld_helpers.R"))   # compute_ld_matrix(), align_to_reference()
ref_dir <- REF_DIR
res_dir <- file.path(RES_DIR, "susie_coloc")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== [06] SuSiE-coloc start:", format(Sys.time()), "===\n")

# ── 1. Genome-wide-significant variants with CHR/BP ───────────────────────────
cat("[1/5] Loading the genome-wide-significant variants...\n")

BIM_FILE   <- paste0(MERGED_PLINK, ".bim")
BIM_TYPES  <- c(CHR = "integer", SNP = "character", CM = "numeric", BP = "integer",
                REF_A1 = "character", REF_A2 = "character")
GWAS_TYPES <- c(SNP = "character", A1 = "character", A2 = "character", BETA = "numeric",
                SE = "numeric", P = "numeric", N = "numeric")

# Reads a table without quotes (plain or .gz) in blocks of rows and returns the rows for which
# keep(block) is TRUE. The AD file has 21 million rows and the panel 10 million; read at once
# they need about 5 GB of memory.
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

# Rows of the panel's .bim file. REF_A1/REF_A2 are kept for the LD-based step 6 only;
# coloc.abf (steps 3-5) does not use them.
read_panel <- function(keep)
  read_rows(BIM_FILE, BIM_TYPES, keep, header = FALSE)[, .(SNP, CHR, BP, REF_A1, REF_A2)]

ad_gws  <- read_rows(AD_PREP_GZ,  GWAS_TYPES, function(d) d$P < PVAL_GWAS)
scz_gws <- read_rows(SCZ_PREP_GZ, GWAS_TYPES, function(d) d$P < PVAL_GWAS)
panel   <- read_panel(function(d) d$SNP %chin% c(ad_gws$SNP, scz_gws$SNP))
cat("  Rows with P < 5e-8: AD", nrow(ad_gws), ", SCZ", nrow(scz_gws), "\n")
ad_gws  <- merge(ad_gws,  panel, by = "SNP")
scz_gws <- merge(scz_gws, panel, by = "SNP")
cat("  With a position in the panel: AD", nrow(ad_gws), ", SCZ", nrow(scz_gws), "\n")

# ── 2. Define GWAS significant loci ──────────────────────────────────────────
cat("[2/5] Defining genome-wide significant loci (P < 5e-8)...\n")

# plink LD clumping for locus definition (r2 < 0.001). Only genome-wide-significant variants can
# become lead SNPs, so the table of these variants is enough as input.
no_clump <- data.table(clump_lead = character(), SNP = character())
clump_of <- list(AD = no_clump, SCZ = no_clump)   # lead SNP of the clump of every clumped variant
plink_clump_loci <- function(label, dt, bfile, p_thresh = PVAL_GWAS, r2 = LD_CLUMP_R2, kb = LD_CLUMP_KB, window_kb = COLOC_WINDOW_KB) {
  plink_bin <- Sys.which("plink")
  if (plink_bin == "") {
    for (p in c(PLINK_BIN, "plink2")) {
      if (file.exists(p)) { plink_bin <- p; break }
    }
  }

  if (plink_bin == "") {
    cat("  WARNING: plink not found — using distance-based locus definition\n")
    return(NULL)
  }

  tmp_in  <- tempfile(fileext = ".tsv")
  tmp_out <- tempfile()
  fwrite(dt[, .(SNP, P)], tmp_in, sep = "\t")
  system2(plink_bin, args = c(
    "--bfile", bfile,
    "--clump", tmp_in,
    "--clump-snp-field", "SNP", "--clump-field", "P",
    "--clump-p1", p_thresh, "--clump-r2", r2, "--clump-kb", kb,
    "--out", tmp_out, "--silent"
  ), stdout = FALSE, stderr = FALSE)

  clump_file <- paste0(tmp_out, ".clumped")
  if (!file.exists(clump_file)) { cat("  plink clump failed — fallback to distance\n"); return(NULL) }

  clumped <- fread(clump_file)
  clump_of[[label]] <<- clumped[SP2 != "NONE", .(SNP = sub("\\(.*$", "", unlist(strsplit(SP2, ",", fixed = TRUE)))),
                                by = .(clump_lead = SNP)]
  leads <- dt[SNP %in% clumped$SNP][order(CHR, BP)]
  leads[, `:=`(locus_start = BP - window_kb*1000L, locus_stop = BP + window_kb*1000L)]
  cat("  Loci (plink LD r2<", r2, "):", nrow(leads), "\n")
  leads
}

define_loci <- function(label, dt, window_kb = COLOC_WINDOW_KB) {
  bfile <- MERGED_PLINK
  loci_dt <- plink_clump_loci(label, dt, bfile, window_kb = window_kb)

  if (is.null(loci_dt)) {
    # Fallback: greedy distance-based clumping
    sig <- dt[P < PVAL_GWAS][order(CHR, P)]
    if (nrow(sig) == 0) { cat("  No GWS SNPs\n"); return(data.table()) }
    loci <- list()
    remaining <- copy(sig)
    while (nrow(remaining) > 0) {
      lead <- remaining[1]
      loci[[length(loci) + 1]] <- lead
      remaining <- remaining[!(CHR == lead$CHR & BP >= lead$BP - window_kb*1000 & BP <= lead$BP + window_kb*1000)]
    }
    loci_dt <- rbindlist(loci)
    loci_dt[, `:=`(locus_start = BP - window_kb*1000, locus_stop = BP + window_kb*1000)]
    cat("  Loci (distance fallback):", nrow(loci_dt), "\n")
  }
  loci_dt
}

ad_loci  <- define_loci("AD",  ad_gws)[,  scan_step := 1L]
scz_loci <- define_loci("SCZ", scz_gws)[, scan_step := 1L]

# TRUE for windows that overlap the MHC. These are not tested (complex LD, see step 3).
overlaps_mhc <- function(chr, start, stop)
  MHC_EXCLUDE & chr == MHC_CHR & start < MHC_BP_END & stop > MHC_BP_START

# TRUE for each position that lies in one of the windows `win`
in_windows <- function(chr, bp, win)
  !is.na(win[data.table(CHR = chr, BP = bp), on = .(CHR, locus_start <= BP, locus_stop >= BP),
             mult = "first", which = TRUE])

# Step 2: genome-wide-significant variants of both traits that lie in none of the windows above
window_bp <- COLOC_WINDOW_KB * 1000L
rest <- rbind(ad_gws[, .(SNP, CHR, BP, P, trait = "AD")], scz_gws[, .(SNP, CHR, BP, P, trait = "SCZ")])
rest[, mhc := overlaps_mhc(CHR, BP - window_bp, BP + window_bp)]
cat("  Genome-wide-significant variants whose window overlaps the MHC (left out):", sum(rest$mhc), "\n")
win_1 <- rbind(ad_loci, scz_loci)[!overlaps_mhc(CHR, locus_start, locus_stop)]
rest  <- rest[!mhc & !in_windows(CHR, BP, win_1)]
cat("  Other genome-wide-significant variants outside the windows of step 1:", nrow(rest), "\n")
setorder(rest, P, CHR, BP, trait)
added <- rest[0]
while (nrow(rest) > 0) {
  lead  <- rest[1]
  added <- rbind(added, lead)
  rest  <- rest[!(CHR == lead$CHR & BP >= lead$BP - window_bp & BP <= lead$BP + window_bp)]
}
add_loci <- function(loci, gws, label) {
  new <- gws[SNP %in% added[trait == label, SNP]][order(CHR, BP)]
  new[, `:=`(locus_start = BP - window_bp, locus_stop = BP + window_bp, scan_step = 2L)]
  cat("  ", label, "loci added in step 2:", nrow(new), "\n")
  rbind(loci, new)
}
ad_loci  <- add_loci(ad_loci,  ad_gws,  "AD")
scz_loci <- add_loci(scz_loci, scz_gws, "SCZ")

# The variants of all windows, from both GWAS files, sorted by rsID
all_win <- rbind(ad_loci, scz_loci)
panel <- read_panel(function(d) in_windows(d$CHR, d$BP, all_win))
in_panel <- function(d) d$SNP %chin% panel$SNP
ad  <- merge(read_rows(AD_PREP_GZ,  GWAS_TYPES, in_panel), panel, by = "SNP")
scz <- merge(read_rows(SCZ_PREP_GZ, GWAS_TYPES, in_panel), panel, by = "SNP")
cat("  Panel variants in the windows:", nrow(panel), "; rows of AD", nrow(ad), ", SCZ", nrow(scz), "\n")

# R1 correction (2026-12-15): rsIDs that occur on more than one row of a GWAS (multi-allelic
# sites). The loci were defined above from the tables as they were, so the lead SNPs are the
# same as before; the repeated rsIDs are resolved here, before any colocalization (see
# resolve_duplicate_rsids() in 06_ld_helpers.R).
ad  <- resolve_duplicate_rsids(ad,  "AD")
scz <- resolve_duplicate_rsids(scz, "SCZ")

# ── 3. Run coloc.abf for each AD locus ───────────────────────────────────────
cat("[3/5] Running coloc.abf at AD loci vs SCZ...\n")

# N, s values from config.R
P12_DEFAULT     <- COLOC_P12
P12_SENSITIVITY <- COLOC_P12_SENS

run_coloc_locus <- function(lead_snp, locus_chr, locus_start, locus_stop, ad_dt, scz_dt,
                            n_ad, n_scz, s_ad, s_scz, min_snps = COLOC_MIN_SNPS) {
  # A locus that is not tested returns a row without posterior probabilities and with the
  # reason in `status`, so that every lead SNP is accounted for (coloc_scan_locus_status.tsv).
  not_tested <- function(reason, n = NA_integer_)
    data.table(lead_snp = lead_snp, chr = locus_chr, locus_start = locus_start, locus_stop = locus_stop,
               nsnps = n, status = reason)
  # Exclude MHC: complex LD structure violates coloc.abf independence assumption
  if (overlaps_mhc(locus_chr, locus_start, locus_stop)) {
    cat("  Skipping MHC locus (", paste0("chr", MHC_CHR), ":", locus_start, "-", locus_stop, ")\n")
    return(not_tested("not tested: window overlaps the MHC"))
  }
  ad_reg  <- ad_dt[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  scz_reg <- scz_dt[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  common  <- intersect(ad_reg$SNP, scz_reg$SNP)
  if (length(common) < min_snps) return(not_tested("not tested: fewer shared SNPs than COLOC_MIN_SNPS", length(common)))

  ad_sub  <- ad_reg[SNP  %in% common]
  scz_sub <- scz_reg[SNP %in% common]
  # Align order
  setkey(ad_sub,  SNP); setkey(scz_sub, SNP)
  ad_sub  <- ad_sub[common];  scz_sub <- scz_sub[common]

  ds1 <- list(beta = ad_sub$BETA,  varbeta = ad_sub$SE^2,
               N = n_ad,  s = s_ad,  type = "cc", snp = ad_sub$SNP)
  ds2 <- list(beta = scz_sub$BETA, varbeta = scz_sub$SE^2,
               N = n_scz, s = s_scz, type = "cc", snp = scz_sub$SNP)

  tryCatch({
    res_def  <- coloc.abf(ds1, ds2, p12 = P12_DEFAULT)$summary
    res_sens <- coloc.abf(ds1, ds2, p12 = P12_SENSITIVITY)$summary
    data.table(lead_snp = lead_snp, chr = locus_chr,
               locus_start = locus_start, locus_stop = locus_stop,
               nsnps = length(common),
               H0 = res_def["PP.H0.abf"], H1 = res_def["PP.H1.abf"],
               H2 = res_def["PP.H2.abf"], H3 = res_def["PP.H3.abf"],
               H4 = res_def["PP.H4.abf"],
               H4_sens = res_sens["PP.H4.abf"],   # sensitivity: p12=5e-5
               H4_delta = res_sens["PP.H4.abf"] - res_def["PP.H4.abf"],
               status = "tested")
  }, error = function(e) {
    # R1 correction: an error is reported and recorded; the earlier version returned NULL here
    cat("  coloc.abf error at", lead_snp, ":", conditionMessage(e), "\n")
    not_tested(paste("not tested: coloc.abf error:", conditionMessage(e)), length(common))
  })
}

# Splits the rows of one scan into the tested loci (written to coloc_<trait>_loci.tsv) and the
# status of every lead SNP. For the loci of step 2 the status table also gives the lead SNP of
# the clump that held the new lead SNP (clump_lead) and its distance in kb.
scan_status <- list()
tested_only <- function(res, set_label, loci, gws, trait) {
  res[, scan_step := loci$scan_step]           # one row per locus, in the same order
  st <- res[, .(set = set_label, lead_snp, chr, locus_start, locus_stop, nsnps, status, scan_step)]
  st[scan_step == 2L, clump_lead := clump_of[[trait]]$clump_lead[match(lead_snp, clump_of[[trait]]$SNP)]]
  st[, clump_lead_kb := round(abs(gws$BP[match(clump_lead, gws$SNP)] - (locus_start + locus_stop) / 2) / 1000)]
  scan_status[[set_label]] <<- st
  out <- res[status == "tested"][, status := NULL]
  setcolorder(out, c("lead_snp", "chr", "locus_start", "locus_stop", "nsnps",
                     "H0", "H1", "H2", "H3", "H4", "H4_sens", "H4_delta", "scan_step"))
  out
}

if (nrow(ad_loci) > 0) {
  coloc_ad_results <- rbindlist(lapply(seq_len(nrow(ad_loci)), function(i) {
    row <- ad_loci[i]
    run_coloc_locus(row$SNP, row$CHR, row$locus_start, row$locus_stop,
                    ad, scz, N_AD, N_SCZ, S_AD, S_SCZ)
  }), fill = TRUE)
  coloc_ad_results <- tested_only(coloc_ad_results, "AD_loci", ad_loci, ad_gws, "AD")

  fwrite(coloc_ad_results, file.path(res_dir, "coloc_AD_loci.tsv"), sep = "\t")
  cat("  AD loci tested:", nrow(coloc_ad_results), "\n")

  h4_ad <- coloc_ad_results[H4 > COLOC_H4_THRESH]
  h3_ad <- coloc_ad_results[H3 > COLOC_H4_THRESH]
  cat("  H4 (shared causal, PP >", COLOC_H4_THRESH, "):", nrow(h4_ad), "\n")
  cat("  H3 (independent signals, PP >", COLOC_H4_THRESH, "):", nrow(h3_ad), "\n")
  if (nrow(h4_ad) > 0) { cat("  H4 loci:\n"); print(h4_ad[, .(lead_snp, chr, H3, H4)]) }
} else {
  cat("  No AD GWS loci to test\n")
  coloc_ad_results <- data.table()
}

# ── 4. Run coloc.abf for each SCZ locus ──────────────────────────────────────
cat("[4/5] Running coloc.abf at SCZ loci vs AD...\n")

if (nrow(scz_loci) > 0) {
  coloc_scz_results <- rbindlist(lapply(seq_len(nrow(scz_loci)), function(i) {
    row <- scz_loci[i]
    run_coloc_locus(row$SNP, row$CHR, row$locus_start, row$locus_stop,
                    ad, scz, N_AD, N_SCZ, S_AD, S_SCZ)
  }), fill = TRUE)
  coloc_scz_results <- tested_only(coloc_scz_results, "SCZ_loci", scz_loci, scz_gws, "SCZ")

  fwrite(coloc_scz_results, file.path(res_dir, "coloc_SCZ_loci.tsv"), sep = "\t")
  cat("  SCZ loci tested:", nrow(coloc_scz_results), "\n")

  h4_scz <- coloc_scz_results[H4 > COLOC_H4_THRESH]
  h3_scz <- coloc_scz_results[H3 > COLOC_H4_THRESH]
  cat("  H4 (shared causal, PP >", COLOC_H4_THRESH, "):", nrow(h4_scz), "\n")
  cat("  H3 (independent signals, PP >", COLOC_H4_THRESH, "):", nrow(h3_scz), "\n")
  if (nrow(h4_scz) > 0) { cat("  H4 loci:\n"); print(h4_scz[, .(lead_snp, chr, H3, H4)]) }
} else {
  cat("  No SCZ GWS loci to test\n")
  coloc_scz_results <- data.table()
}

# ── 5. Summary ────────────────────────────────────────────────────────────────
cat("[5/5] Summary...\n")

# Every lead SNP with what happened to it
status_all <- rbindlist(scan_status, fill = TRUE)
fwrite(status_all, file.path(res_dir, "coloc_scan_locus_status.tsv"), sep = "\t")
cat("Lead SNPs by outcome:\n")
print(status_all[, .N, by = .(set, scan_step, status)][order(set, scan_step, status)])

all_h4 <- rbind(
  if (nrow(coloc_ad_results) > 0) coloc_ad_results[H4 > COLOC_H4_CANDIDATE_THRESH][, source := "AD_loci"] else data.table(),
  if (nrow(coloc_scz_results) > 0) coloc_scz_results[H4 > COLOC_H4_CANDIDATE_THRESH][, source := "SCZ_loci"] else data.table(),
  fill = TRUE
)
# Keep highest H4 when same locus appears in both AD and SCZ loci sets
all_h4 <- all_h4[all_h4[, .I[which.max(H4)], by = .(chr, locus_start)]$V1]
setcolorder(all_h4, setdiff(names(all_h4), "scan_step"))        # scan_step is the last column

if (nrow(all_h4) > 0) {
  fwrite(all_h4, file.path(res_dir, "coloc_H4_candidates.tsv"), sep = "\t")
  cat("\nH4 candidates (PP.H4 >", COLOC_H4_CANDIDATE_THRESH, "):", nrow(all_h4), "\n")
  print(all_h4[order(-H4), .(lead_snp, chr, source, scan_step, H3, H4)])
} else {
  cat("\nNo coloc H4 loci found (PP.H4 >", COLOC_H4_CANDIDATE_THRESH, ")\n")
}

# ── 6. coloc.susie for high-confidence H4 loci ────────────────────────────────
# SuSiE accounts for multiple causal variants; requires LD matrix from reference panel
cat("[6/6] coloc.susie for H4 >", COLOC_H4_CANDIDATE_THRESH, "candidate loci (multi-causal variant check)...\n")

# R1 correction (2026-12-15): the LD matrix is now returned in the order of the requested
# SNPs and the effects are aligned to the panel's A1 allele (see 06_ld_helpers.R). The
# earlier version labelled the plink matrix (genomic order) with an rsID-sorted SNP list.
ad_ld  <- align_to_reference(ad,  "AD")
scz_ld <- align_to_reference(scz, "SCZ")

run_susie_coloc <- function(lead_snp, locus_chr, locus_start, locus_stop, ad_dt, scz_dt,
                             n_ad, n_scz, s_ad, s_scz, bfile) {
  if (overlaps_mhc(locus_chr, locus_start, locus_stop)) return(NULL)
  ad_reg  <- ad_dt[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  scz_reg <- scz_dt[CHR == locus_chr & BP >= locus_start & BP <= locus_stop]
  common  <- intersect(ad_reg$SNP, scz_reg$SNP)
  if (length(common) < COLOC_MIN_SNPS) return(NULL)

  ld <- compute_ld_matrix(common, bfile)
  if (is.null(ld)) { cat("  LD unavailable for", lead_snp, "— skipping SuSiE\n"); return(NULL) }
  common <- rownames(ld)                      # polymorphic in the panel, in the order of the LD matrix

  ad_sub  <- ad_reg[match(common, ad_reg$SNP)]
  scz_sub <- scz_reg[match(common, scz_reg$SNP)]
  stopifnot(identical(ad_sub$SNP, common), identical(scz_sub$SNP, common))

  ds1 <- list(beta = ad_sub$BETA,  varbeta = ad_sub$SE^2,
               N = n_ad,  s = s_ad,  type = "cc", snp = ad_sub$SNP, LD = ld)
  ds2 <- list(beta = scz_sub$BETA, varbeta = scz_sub$SE^2,
               N = n_scz, s = s_scz, type = "cc", snp = scz_sub$SNP, LD = ld)

  tryCatch({
    s1 <- run_susie_exact_purity(ds1)     # purity from all variants of a set (06_ld_helpers.R)
    s2 <- run_susie_exact_purity(ds2)
    res <- coloc.susie(s1, s2)
    if (is.null(res$summary) || nrow(res$summary) == 0) return(NULL)
    best <- res$summary[which.max(res$summary$PP.H4.abf), ]
    data.table(lead_snp = lead_snp, chr = locus_chr,
               susie_H3 = best$PP.H3.abf, susie_H4 = best$PP.H4.abf,
               susie_idx1 = best$idx1, susie_idx2 = best$idx2)
  }, error = function(e) {
    cat("  coloc.susie error for", lead_snp, ":", conditionMessage(e), "\n")
    NULL
  })
}

if (nrow(all_h4) > 0) {
  susie_results <- rbindlist(lapply(seq_len(nrow(all_h4)), function(i) {
    row <- all_h4[i]
    run_susie_coloc(row$lead_snp, row$chr, row$locus_start, row$locus_stop,
                    ad_ld, scz_ld, N_AD, N_SCZ, S_AD, S_SCZ, MERGED_PLINK)
  }), fill = TRUE)

  if (nrow(susie_results) > 0) {
    fwrite(susie_results, file.path(res_dir, "coloc_susie_H4_verified.tsv"), sep = "\t")
    cat("\ncoloc.susie results for H4 >", COLOC_H4_CANDIDATE_THRESH, "loci:\n")
    print(susie_results[order(-susie_H4)])
  }
} else {
  cat("  No H4 >", COLOC_H4_CANDIDATE_THRESH, "loci to run SuSiE on\n")
}

cat("\n=== [06] SuSiE-coloc done:", format(Sys.time()), "===\n")
cat("Results in:", res_dir, "\n")