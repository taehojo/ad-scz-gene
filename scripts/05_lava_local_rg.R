# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 05 (Local genetic correlation): LAVA univariate and bivariate local rg over LD blocks (MHC blocks excluded)
# R1 note (2026-12-15): the block file is now set in config.R (LD_BLOCK_FILE) and must be
#   GRCh37, the build of the reference panel. The runs reported up to R1 used
#   reference/hess/hess_loci.bed, which holds GRCh38 block boundaries (MacDonald et al. 2022).
# Manuscript: Sec 2.2, 3.3; Table 1
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/lava/LAVA_local_rg_all.tsv, LAVA_univ.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 05_lava_local_rg.R
# Local genetic correlation using LAVA (replaces rho-HESS: Python 2 only, not Windows-compatible)
# LAVA: Local Analysis of [co]Variant Association (Werme et al. 2022)
# ref.prefix must point to a SINGLE merged plink file (LAVA does not support per-chr prefix natively)

library(LAVA)
library(data.table)

source("C:/AD_Schizo/config.R")
ref_dir <- REF_DIR
res_dir <- file.path(RES_DIR, "lava")   # originally "rho_hess" (legacy name); files were then copied to results/lava/
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

cat("=== [05] LAVA local rg start:", format(Sys.time()), "===\n")

# ── 1. Reference panel and loci ───────────────────────────────────────────────
cat("[1/4] Setting up reference panel and loci...\n")

# LAVA requires a single merged plink file (not per-chr prefix)
merged_prefix <- MERGED_PLINK
loci_file     <- LD_BLOCK_FILE   # GRCh37 LD blocks (see config.R)

for (ext in c(".bed", ".bim", ".fam")) {
  if (!file.exists(paste0(merged_prefix, ext)))
    stop("Missing merged plink file: ", merged_prefix, ext)
}
cat("  Merged reference panel OK\n")

# ── 2. Prepare summary statistics (LAVA format) ───────────────────────────────
cat("[2/4] Preparing summary statistics for LAVA...\n")

make_lava_sumstats <- function(prep_gz, trait) {
  out <- file.path(DATA_PROC, paste0(trait, "_lava.txt"))
  if (file.exists(out)) { cat("  Loaded", trait, "LAVA sumstats from cache\n"); return(out) }
  cat("  Building", trait, "LAVA sumstats...\n")
  dt <- fread(prep_gz)
  dt_lava <- dt[, .(SNP, A1, A2, Z = BETA / SE, N)]
  fwrite(dt_lava, out, sep = "\t")
  cat("  Written:", out, "(", nrow(dt_lava), "SNPs)\n")
  out
}

ad_lava  <- make_lava_sumstats(AD_PREP_GZ,  "AD")
scz_lava <- make_lava_sumstats(SCZ_PREP_GZ, "SCZ")

# ── 3. Build LAVA input.info file ─────────────────────────────────────────────
cat("[3/4] Building LAVA input info and loci files...\n")

input_info_df <- data.frame(
  phenotype = c("AD",       "SCZ"),
  filename  = c(ad_lava,    scz_lava),
  cases     = c(N_AD_CASE,  N_SCZ_CASE),
  controls  = c(N_AD_CTRL,  N_SCZ_CTRL)
)
info_file <- file.path(DATA_PROC, "lava_input_info.txt")
fwrite(input_info_df, info_file, sep = "\t")

# Convert the LD-block BED file to LAVA format (LOC, CHR, START, STOP)
if (!file.exists(loci_file)) stop("Missing LD-block file: ", loci_file)
loci_raw <- fread(loci_file, skip = 1, col.names = c("CHR","START","STOP"))
loci_raw[, CHR := suppressWarnings(as.integer(gsub("chr|\\s", "", CHR)))]
loci_raw <- loci_raw[!is.na(CHR) & CHR %in% 1:22]
loci_raw[, `:=`(START = as.integer(START), STOP = as.integer(STOP))]
cat("  Loci:", nrow(loci_raw), "LD blocks from", loci_file, "\n")

# Build check. LAVA assigns SNPs to blocks by the positions in the reference panel (.bim),
# which is GRCh37, so the block boundaries must be GRCh37 as well. A block that ends beyond
# the end of a GRCh37 chromosome shows that the file is in another build.
GRCH37_CHR_LEN <- c(249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
                    159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
                    115169878, 107349540, 102531392,  90354753,  81195210,  78077248,
                     59128983,  63025520,  48129895,  51304566)
beyond <- loci_raw[STOP > GRCH37_CHR_LEN[CHR]]
if (nrow(beyond) > 0) {
  msg <- sprintf("%d block(s) end beyond the GRCh37 chromosome length (e.g. chr%d:%d-%d): %s is not in GRCh37 coordinates.",
                 nrow(beyond), beyond$CHR[1], beyond$START[1], beyond$STOP[1], basename(loci_file))
  if (isTRUE(LD_BLOCK_BUILD_CHECK)) stop(msg) else cat("  WARNING:", msg, "\n")
}

loci_df <- data.frame(
  LOC   = paste0("LOC", seq_len(nrow(loci_raw))),
  CHR   = loci_raw$CHR,
  START = loci_raw$START,
  STOP  = loci_raw$STOP
)
loci_out <- file.path(DATA_PROC, "lava_loci.txt")
fwrite(loci_df, loci_out, sep = "\t")

# ── 4. Run LAVA local genetic correlation ─────────────────────────────────────
cat("[4/4] Running LAVA local rg (univ filter -> bivar)...\n")

# ── Sample overlap correction via LDSC cross-trait intercept ──────────────────
# gcov_int from Step 02 free-intercept rg run = 0.0288 (SE=0.0062)
# LAVA accepts the LDSC cross-trait intercept directly as sample overlap
sample_overlap_file <- NULL
ldsc_free_log <- LDSC_FREE_LOG
if (file.exists(ldsc_free_log)) {
  log_lines <- readLines(ldsc_free_log)
  # The cross-trait intercept is the third "Intercept:" line in the log
  int_lines <- grep("^Intercept: ", log_lines, value = TRUE)
  if (length(int_lines) >= 3) {
    gcov_int <- tryCatch(
      as.numeric(sub("Intercept:\\s*([0-9.e+\\-]+).*", "\\1", int_lines[3])),
      warning = function(w) NA_real_, error = function(e) NA_real_
    )
    if (is.na(gcov_int)) {
      cat("  WARNING: could not parse gcov_int from LDSC log line:", int_lines[3], "\n")
    }
    # NOTE: gcov_int reflects both sample overlap AND residual population stratification.
    # For AD (Bellenguez 2022) and SCZ (PGC3 EUR), cohorts are independent — any
    # gcov_int > 0 likely reflects shared ancestry structure, not actual sample overlap.
    # Using it as a sample overlap correction may slightly over-correct LAVA local rg.
    if (!is.na(gcov_int)) {
      cat("  Cross-trait LDSC intercept (gcov_int):", gcov_int, "\n")
      # Write LAVA sample overlap file — LAVA expects a square covariance MATRIX
      # (read via read.table; colnames must be phenotype names; cov2cor applied internally)
      ov_mat <- matrix(c(1, gcov_int, gcov_int, 1), nrow = 2,
                       dimnames = list(c("AD","SCZ"), c("AD","SCZ")))
      sample_overlap_file <- file.path(DATA_PROC, "lava_sample_overlap.txt")
      write.table(ov_mat, sample_overlap_file, sep = "\t", quote = FALSE)
      cat("  Sample overlap matrix written:", sample_overlap_file, "\n")
    } else {
      cat("  WARNING: gcov_int parsed as NA — running without overlap correction\n")
    }
  } else {
    cat("  WARNING: Could not parse gcov_int from LDSC log — running without overlap correction\n")
  }
} else {
  cat("  NOTE: LDSC free-intercept log not found — running without overlap correction\n")
}

input <- tryCatch(
  process.input(
    input.info.file     = info_file,
    sample.overlap.file = sample_overlap_file,
    ref.prefix          = merged_prefix,
    phenos              = c("AD", "SCZ")
  ),
  error = function(e) { cat("process.input error:", conditionMessage(e), "\n"); NULL }
)

if (is.null(input)) stop("LAVA process.input failed.")

loci_obj <- read.loci(loci_out)
n_loci   <- nrow(loci_obj)
p_bonf   <- 0.05 / n_loci
cat("  Bonferroni threshold:", formatC(p_bonf, format = "e", digits = 2), "\n")

# LAVA obtains the bivariate P values and confidence intervals by simulation. The seed is set
# for each block separately (LAVA_SEED in config.R plus the block's row number in the block
# file), so the result of a block does not depend on which other blocks were tested. The runs
# reported before R1 were not seeded; their P values differ from a repeat run in the last digits.
univ_list  <- list()
bivar_list <- list()
locus_status <- rep(NA_character_, n_loci)   # what happened to each block (written to LAVA_locus_status.tsv)
locus_nsnps  <- rep(NA_integer_,  n_loci)

# Checkpoint. The loop takes several hours for a genome-wide block file, so its state is saved
# every LAVA_CHECKPOINT_EVERY blocks. If the script is started again with the same blocks,
# settings and LAVA version, it continues after the last saved block. Because each block is
# seeded separately, a continued run gives the same result as an uninterrupted one. The
# checkpoint file is deleted when the run is complete.
LAVA_CHECKPOINT_EVERY <- 25L
ckpt_file <- file.path(res_dir, "LAVA_checkpoint.rds")
ckpt_id   <- list(loci = loci_df, seed = LAVA_SEED, univ_p = LAVA_UNIV_P, min_snps = LAVA_MIN_SNPS,
                  mhc = c(MHC_EXCLUDE, MHC_CHR, MHC_BP_START, MHC_BP_END),
                  lava = as.character(packageVersion("LAVA")))
i_start <- 1L
if (file.exists(ckpt_file)) {
  ck <- tryCatch(readRDS(ckpt_file), error = function(e) NULL)
  if (!is.null(ck) && identical(ck$id, ckpt_id)) {
    univ_list <- ck$univ_list; bivar_list <- ck$bivar_list
    locus_status <- ck$locus_status; locus_nsnps <- ck$locus_nsnps
    i_start <- ck$i + 1L
    cat("  Continuing after block", ck$i, "of", n_loci, "(checkpoint saved", format(ck$time), ")\n")
  } else {
    cat("  The checkpoint file is unreadable or belongs to other settings; starting at the first block\n")
  }
}

for (i in seq_len(n_loci)) {
  if (i < i_start) next
  if (i > i_start && (i - 1L) %% LAVA_CHECKPOINT_EVERY == 0L) {
    saveRDS(list(id = ckpt_id, i = i - 1L, time = Sys.time(), univ_list = univ_list, bivar_list = bivar_list,
                 locus_status = locus_status, locus_nsnps = locus_nsnps), ckpt_file)
    cat("  Processed", i - 1L, "/", n_loci, "blocks;", length(bivar_list), "bivariate tests;", format(Sys.time(), "%H:%M:%S"), "\n")
  }
  # Exclude MHC: extreme LD structure produces spurious local rg estimates
  if (MHC_EXCLUDE && loci_df$CHR[i] == MHC_CHR &&
      loci_df$STOP[i]  > MHC_BP_START &&
      loci_df$START[i] < MHC_BP_END) { locus_status[i] <- "excluded: MHC"; next }

  loc <- tryCatch(process.locus(loci_obj[i, ], input), error = function(e) NULL)
  if (is.null(loc)) { locus_status[i] <- "not processed by LAVA"; next }
  locus_nsnps[i] <- loc$n.snps
  if (loc$n.snps < LAVA_MIN_SNPS) { locus_status[i] <- "fewer SNPs than LAVA_MIN_SNPS"; next }

  univ <- tryCatch(run.univ(loc), error = function(e) NULL)
  if (is.null(univ)) { locus_status[i] <- "univariate test failed"; next }
  univ$LOC    <- loci_df$LOC[i]    # locus ID and SNP count (run.univ() does not return them)
  univ$CHR    <- loci_df$CHR[i]
  univ$START  <- loci_df$START[i]
  univ$STOP   <- loci_df$STOP[i]
  univ$n.snps <- loc$n.snps
  univ_list[[length(univ_list) + 1]] <- univ

  # Only run bivar where both traits show nominally significant local h2. LAVA drops a trait
  # whose local genetic variance is not positive; such a block has one univariate row and
  # cannot be tested (run.bivar() returns NULL for it).
  if (nrow(univ) < 2) {
    locus_status[i] <- "univariate test only (one trait not estimable)"
  } else if (isTRUE(all(univ$p < LAVA_UNIV_P))) {
    set.seed(LAVA_SEED + i)
    bv <- tryCatch(run.bivar(loc), error = function(e) NULL)
    if (!is.null(bv)) {
      bv$LOC   <- loci_df$LOC[i]   # attach locus ID (run.bivar() doesn't include it)
      bv$CHR   <- loci_df$CHR[i]
      bv$START <- loci_df$START[i]
      bv$STOP  <- loci_df$STOP[i]
      bivar_list[[length(bivar_list) + 1]] <- bv
      # LAVA sets the estimates to NA when rho is far out of bounds; the row is kept in the output
      locus_status[i] <- if (is.na(bv$p[1])) "bivariate test (estimate out of bounds, no P value)" else "bivariate test"
    } else {
      locus_status[i] <- "bivariate test failed"
    }
  } else {
    locus_status[i] <- "univariate test only (prefilter not passed)"
  }
}
stopifnot(!anyNA(locus_status))              # every block has an outcome

# What happened to each block
status_df <- data.table(loci_df, n.snps = locus_nsnps, status = locus_status)
fwrite(status_df, file.path(res_dir, "LAVA_locus_status.tsv"), sep = "\t")
cat("\nBlocks by outcome:\n")
print(status_df[, .N, by = status][order(-N)])

# Save univariate results
if (length(univ_list) > 0) {
  univ_df <- rbindlist(univ_list, fill = TRUE)
  fwrite(univ_df, file.path(res_dir, "LAVA_univ.tsv"), sep = "\t")
  cat("\nUnivariate results:", nrow(univ_df), "loci\n")
}

# Save bivariate results
if (length(bivar_list) > 0) {
  bivar_df <- rbindlist(bivar_list, fill = TRUE)
  fwrite(bivar_df, file.path(res_dir, "LAVA_local_rg_all.tsv"), sep = "\t")

  # Bonferroni based on number of bivariate tests actually performed
  p_bonf_bivar <- 0.05 / nrow(bivar_df)
  cat("\nBivariate local rg results:", nrow(bivar_df), "loci tested\n")
  cat("Bonferroni threshold (0.05 /", nrow(bivar_df), "):",
      formatC(p_bonf_bivar, format = "e", digits = 2), "\n")
  cat("  (conservative: 0.05 / n_total_loci =",
      formatC(p_bonf, format = "e", digits = 2), ")\n")

  sig <- bivar_df[p < p_bonf_bivar]
  cat("Significant (Bonferroni bivar):", nrow(sig), "\n")
  if (nrow(sig) > 0) print(sig[order(p), .(LOC, CHR, START, STOP, rho, p)])
} else {
  cat("\nNo bivariate results (no loci passed univariate filter)\n")
}

if (file.exists(ckpt_file)) invisible(file.remove(ckpt_file))   # the run is complete

cat("\n=== [05] LAVA local rg done:", format(Sys.time()), "===\n")
