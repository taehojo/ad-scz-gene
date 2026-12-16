#!/usr/bin/env Rscript
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): LDpred2-auto PRS (in-sample LD), AD and SCZ
# Manuscript: Sec 2.12
# Run on: All of Us Researcher Workbench
# Main outputs: bucket: prs/prs_scores_aou.tsv (individual-level; never exported)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 11d_aou_ldpred2.R
# LDpred2-auto PRS computation: AD PRS + SCZ PRS
# Run on: AoU Researcher Workbench (NOT Windows local)
#
# CANONICAL METHOD (decided 2026-06-17 audit): this end-to-end bigsnpr script is the
# documented/described pipeline for the paper's Methods section. 11d_ldpred2_weights.R +
# 11d_plink2_prs_score.py and 11d_ldpred2_weights.R + 11d_hail_prs_score.py were parallel
# exploratory implementations (weights exported to plink2/Hail for scoring instead of
# scoring within bigsnpr) kept for reference but are NOT the reported method -- see their
# headers. Rationale: doing weight estimation and scoring in one tool avoids an extra
# allele/strand round-trip through an external file format, which is the most common place
# this kind of pipeline silently breaks.
#
# Prerequisites: 11b (phenotype), 11c (genotype QC) done
#       upload sumstats: gsutil cp results/prs/ldpred2_input/*.tsv.gz gs://BUCKET/sumstats/
#       upload config:   gsutil cp scripts/config_aou.R gs://BUCKET/scripts/
#
# Run: Rscript 11d_aou_ldpred2.R
#
# LD: computed in-sample; no external LD reference panel is downloaded.
# Downloading the external LD reference (Privé/bigsnpr public data, tens of GB) repeatedly
# crashed the AoU session, so this script uses the bigsnpr-documented alternative of
# computing LD directly with snp_cor() on the AoU QC'd genotypes (see the Step 2 / 4-1b
# comments). The only external download is the small genetic-map file used by
# snp_asGeneticPos() (a few MB per chromosome).
#

# bigsnpr is the core package of this script (not optional) -- install it if missing,
# and stop immediately if that fails (there is no base-R fallback, unlike survminer).
if (!requireNamespace("bigsnpr", quietly = TRUE)) {
  cat("bigsnpr not installed -- trying to install (may take a few minutes)...\n")
  install.packages("bigsnpr", repos = "https://cran.r-project.org", quiet = TRUE)
  if (!requireNamespace("bigsnpr", quietly = TRUE))
    stop("Installing bigsnpr failed. Check the compiler log (run install.packages(\"bigsnpr\") directly to see the full log).")
}

suppressPackageStartupMessages({
  library(bigsnpr)
  library(data.table)
})

# Prevent bigstatsr::assert_cores() from aborting with "two levels of parallelism":
# a multithreaded BLAS combined with bigstatsr's ncores=16 parallelism oversubscribes
# threads. As recommended in the bigsnpr tutorial, BLAS is pinned to one thread and
# only bigstatsr's parallelism is used.
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
}
# On this environment's BLAS implementation the pinning above is not detected and
# assert_cores() still gives a false positive, so the check is turned off with the
# option documented in ?bigstatsr::assert_cores.
options(bigstatsr.check.parallel.blas = FALSE)

WORKSPACE_BUCKET <- Sys.getenv("WORKSPACE_BUCKET")
if (WORKSPACE_BUCKET == "")
  stop("The WORKSPACE_BUCKET environment variable is not set.")

# config_aou.R: study parameters + WORK_DIR, QC_DIR, LDREF_DIR, NCORES
config_local <- "/home/jupyter/config_aou.R"
if (!file.exists(config_local)) {
  system2("gsutil", c("cp",
    paste0(WORKSPACE_BUCKET, "/scripts/config_aou.R"),
    config_local))
}
source(config_local)

dir.create(WORK_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR,    recursive = TRUE, showWarnings = FALSE)
dir.create(LDREF_DIR, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("=== [11d] LDpred2-auto PRS start: %s (cores=%d) ===\n",
            format(Sys.time()), NCORES))

# ── 1. Download the QC'd genotypes ──────────────────────────────────────────────
for (ext in c("bed", "bim", "fam")) {
  dst <- file.path(QC_DIR, paste0("aou_eur_qc.", ext))
  if (!file.exists(dst))
    system2("gsutil", c("cp",
      paste0(WORKSPACE_BUCKET, "/prs/aou_eur_qc.", ext), QC_DIR))
}

# convert to bigSNP format (first run only; backing file = .bk + .rds)
rds_path    <- file.path(QC_DIR, "aou_eur_qc.rds")
backing_path <- file.path(QC_DIR, "aou_eur_qc")   # common .bk/.rds prefix
if (!file.exists(rds_path)) {
  cat("Converting to bigSNP format...\n")
  rds_path <- snp_readBed(file.path(QC_DIR, "aou_eur_qc.bed"),
                           backingfile = backing_path)
}
obj <- snp_attach(rds_path)
G   <- obj$genotypes

# QC allowed up to 5% missingness per SNP (--geno 0.05), so missing genotypes can
# remain, and big_prodVec() fails on missing values
# ("You can't have missing values in 'X'"). Following the standard bigsnpr pipeline,
# a simple imputation is applied first (in place, modifying the .bk file).
#
cat("Imputing missing genotypes...\n")
G <- snp_fastImputeSimple(G, method = "mean2", ncores = NCORES)
cat("  imputation done\n")

# actual column names of bigsnpr obj$map: chromosome, marker.ID, genetic.dist, physical.pos, allele1, allele2
MAP <- setDT(obj$map)
setnames(MAP,
  old = c("chromosome", "marker.ID", "genetic.dist", "physical.pos", "allele1", "allele2"),
  new = c("chr",        "rsid",      "cm",           "pos",          "a1",      "a0"))
MAP[, chr := as.integer(chr)]
cat(sprintf("Genotypes: %d SNPs x %d samples\n", nrow(MAP), nrow(obj$fam)))

# ── 2. LD: computed in-sample (no external reference-panel download) ────────────
# Uses the "compute it yourself" pattern from the bigsnpr documentation
# (privefl.github.io/bigsnpr/articles/LDpred2.html, snp_cor()-based in-sample LD),
# on the AoU QC'd genotypes (G/MAP) loaded in Step 1, so no LD matrices are downloaded.
#
# Trade-off: in-sample LD estimates are noisier when the sample is small (relative to
# an LD reference panel), but here the AoU EUR sample is the target population itself,
# so the LD structure matches the PRS target exactly (no concern about fine-scale
# population differences from a UKBB-based external reference).
#
# snp_asGeneticPos() downloads only a small genetic-map file (a few MB per chromosome).
# If that download is blocked, infos.pos can be omitted (physical positions used) or
# replaced by a zero vector (less accurate -- the bigsnpr documentation lists this as
# an acceptable fallback).
cat("Converting to genetic positions (downloads only a small genetic-map file)...\n")
POS2 <- tryCatch(
  snp_asGeneticPos(MAP$chr, MAP$pos, dir = LDREF_DIR, ncores = NCORES),
  error = function(e) {
    warning("snp_asGeneticPos failed; using physical positions (less accurate LD windows): ",
            conditionMessage(e))
    MAP$pos
  }
)

# ── 3. Download the GWAS sumstats ───────────────────────────────────────────────
for (trait in c("AD", "SCZ")) {
  local_f <- file.path(WORK_DIR, paste0(trait, "_ldpred2_input.tsv.gz"))
  if (!file.exists(local_f))
    system2("gsutil", c("cp",
      paste0(WORKSPACE_BUCKET, "/sumstats/", trait, "_ldpred2_input.tsv.gz"),
      WORK_DIR))
}

sumstats_ad  <- fread(file.path(WORK_DIR, "AD_ldpred2_input.tsv.gz"))
sumstats_scz <- fread(file.path(WORK_DIR, "SCZ_ldpred2_input.tsv.gz"))
cat(sprintf("Sumstats — AD: %d SNP, SCZ: %d SNP\n",
            nrow(sumstats_ad), nrow(sumstats_scz)))

# ── 4. LDpred2-auto function ────────────────────────────────────────────────────
run_ldpred2_auto <- function(sumstats, trait_label, G, MAP, POS2, work_dir, ncores) {
  cat(sprintf("\n=== LDpred2-auto: %s ===\n", trait_label))

  # 4-1. match sumstats directly to the genotypes (MAP) (rsID first; 11a does not produce
  #      chr/pos, so join_by_pos=FALSE is always the primary path; position-based only as a fallback)
  # With in-sample LD there is no separate LD-reference SNP universe -- matching the
  # sumstats to the genotype MAP directly gives the SNPs/indices used for the PRS.
  # bigsnpr::snp_match(join_by_pos=FALSE) requires both chr and rsid in the sumstats
  # ('Expected chr, rsid, a0, a1, beta'). The 11a input has no chr, so chr is added from
  # the genotype MAP by rsid -- rsids are unique in the MAP (ensured by 11c step 2b), so this
  # is identical to rsID matching; rsids absent from the MAP could not match anyway and are dropped.
  sumstats <- as.data.table(sumstats)
  sumstats[, chr := MAP$chr[match(rsid, MAP$rsid)]]
  sumstats <- sumstats[!is.na(chr)]
  matched <- tryCatch(
    snp_match(as.data.frame(sumstats), MAP, join_by_pos = FALSE),
    error = function(e) {
      warning("rsID matching failed; retrying by position: ", conditionMessage(e))
      snp_match(sumstats, MAP, join_by_pos = TRUE)
    }
  )
  cat(sprintf("  SNPs matched to genotypes: %d / %d\n", nrow(matched), nrow(sumstats)))
  if (nrow(matched) < 50000)
    warning("fewer than 50,000 matched SNPs -- check rsIDs/assembly")

  # The SFBM concatenates columns in ascending chromosome order (loop below), so
  # df_beta/ind_geno must be sorted the same way for the rows of corr and df_beta to
  # match (otherwise results are silently wrong, with no error).
  # data.table::setorder is a stable sort (keeps the within-chromosome order).
  # snp_match() returns a plain data.frame, not a data.table, so it is converted
  # explicitly before the .() syntax below is used.
  #
  matched <- as.data.table(matched)
  setorder(matched, chr)
  df_beta  <- matched[, .(beta, beta_se, n_eff)]
  ind_geno <- matched[["_NUM_ID_"]]   # column indices in G (same order as the sorted matched)

  # 4-1b. in-sample LD (no external download -- computed from the AoU genotypes G)
  # Same as the bigsnpr "compute it yourself" pattern (privefl.github.io/bigsnpr/articles/
  # LDpred2.html, snp_cor() loop). The matched SNP set differs between traits, so LD is
  # recomputed for each trait rather than once for the whole genotype set.
  cat("  computing in-sample LD (per chromosome, no external download)...\n")
  tmp  <- tempfile(tmpdir = work_dir)
  corr <- NULL
  for (chrom in sort(unique(matched$chr))) {
    ind_chr   <- which(matched$chr == chrom)
    ind_chr_G <- ind_geno[ind_chr]

    corr0 <- snp_cor(G, ind.col = ind_chr_G, size = 3 / 1000,
                      infos.pos = POS2[ind_chr_G], ncores = ncores)
    if (is.null(corr)) {
      corr <- as_SFBM(corr0, tmp, compact = TRUE)
    } else {
      corr$add_columns(corr0, nrow(corr))
    }
  }
  cat(sprintf("  SFBM assembled: %d x %d\n", nrow(corr), nrow(corr)))

  # 4-2. LDSC h2 estimate (from the in-sample LD)
  cat("  estimating LDSC h2...\n")
  ldsc_res <- snp_ldsc2(corr, df_beta, ncores = ncores)
  h2_init  <- max(ldsc_res[["h2"]], 0.01)
  cat(sprintf("  LDSC h²: %.4f (intercept: %.4f)\n",
              h2_init, ldsc_res[["int"]]))

  # 4-3. LDpred2-auto Gibbs sampler
  cat("  running LDpred2-auto (slow)...\n")
  # Fixed seed for reproducibility of the Gibbs sampler (added for the R1 re-run; the
  # earlier run had no seed, so re-run values can differ from it in the decimals).
  set.seed(20261209)
  beta_auto <- snp_ldpred2_auto(
    corr,
    df_beta,
    h2_init          = h2_init,
    vec_p_init       = bigsnpr::seq_log(1e-4, 0.9, length.out = 30),
    allow_jump_sign  = FALSE,
    shrink_corr      = 0.95,
    ncores           = ncores
  )

  # 4-4. select converged chains (scale factor: q99.9 < 5 * sqrt(h2/M))
  scale_thresh <- 5 * sqrt(h2_init / nrow(matched))
  scale_q999 <- sapply(beta_auto, function(x) quantile(abs(x$beta_est), 0.999, na.rm = TRUE))
  scale_ok <- scale_q999 < scale_thresh
  cat(sprintf("  scale threshold: %.6f, per-chain q99.9 range: [%.6f, %.6f]\n",
              scale_thresh, min(scale_q999), max(scale_q999)))
  valid_chains <- beta_auto[scale_ok]
  if (length(valid_chains) == 0) {
    warning("no converged chains -- using the mean of all chains")
    valid_chains <- beta_auto
  }
  cat(sprintf("  valid chains: %d / %d\n", length(valid_chains), length(beta_auto)))

  # 4-5. chain-averaged beta -> PRS on the genotypes
  # matched was matched directly to the genotype MAP (4-1), so ind_geno already holds
  # the column indices in G, and beta_auto/beta_best are in the same order as df_beta
  # (= the sorted matched order) -- the PRS can be computed without re-matching.
  #
  # Some chains can give NA beta_est for particular SNPs (especially when all chains,
  # including non-converged ones, are used as the fallback) -- na.rm=TRUE averages over the
  # remaining chains for those SNPs; only SNPs that are NA in every chain are set to 0.
  beta_mat  <- sapply(valid_chains, function(x) x$beta_est)
  n_na_snp  <- sum(rowSums(is.na(beta_mat)) > 0)
  n_all_na  <- sum(rowSums(!is.na(beta_mat)) == 0)
  cat(sprintf("  SNPs with NA beta_est: %d / %d (NA in all chains: %d)\n",
              n_na_snp, nrow(beta_mat), n_all_na))
  beta_best <- rowMeans(beta_mat, na.rm = TRUE)
  beta_best[is.nan(beta_best)] <- 0
  prs_vec   <- big_prodVec(G, beta_best, ind.col = ind_geno, ncores = ncores)

  list(
    PRS            = prs_vec,
    n_matched      = nrow(matched),
    h2             = h2_init,
    ldsc_int       = ldsc_res[["int"]],
    n_valid_chains = length(valid_chains)
  )
}

# ── 5. Run ──────────────────────────────────────────────────────────────────────
prs_ad_res  <- run_ldpred2_auto(sumstats_ad,  "AD",  G, MAP, POS2, WORK_DIR, NCORES)
prs_scz_res <- run_ldpred2_auto(sumstats_scz, "SCZ", G, MAP, POS2, WORK_DIR, NCORES)

# ── 6. Save results ─────────────────────────────────────────────────────────────
prs_out <- data.table(
  IID     = obj$fam$sample.ID,
  AD_PRS  = prs_ad_res$PRS,
  SCZ_PRS = prs_scz_res$PRS
)
cat(sprintf("\nPRS statistics:\n"))
cat(sprintf("  AD_PRS  — mean=%.4f, SD=%.4f\n",
            mean(prs_out$AD_PRS,  na.rm=TRUE), sd(prs_out$AD_PRS,  na.rm=TRUE)))
cat(sprintf("  SCZ_PRS — mean=%.4f, SD=%.4f\n",
            mean(prs_out$SCZ_PRS, na.rm=TRUE), sd(prs_out$SCZ_PRS, na.rm=TRUE)))

# method tag: record in the output file itself which script produced it
# (previously this was only in a separate ldpred2_metadata.tsv, so a copy of
# prs_scores_aou.tsv alone did not show its provenance).
prs_out[, method := "ldpred2_bigsnpr"]  # must match CANONICAL_PRS_METHOD

# warn if the existing file was produced by another method (it is still overwritten)
out_local <- file.path(WORK_DIR, "prs_scores_aou.tsv")
if (file.exists(out_local)) {
  old <- tryCatch(fread(out_local, nrows = 1), error = function(e) NULL)
  if (!is.null(old) && "method" %in% names(old) && old$method[1] != "ldpred2_bigsnpr") {
    cat(sprintf("WARNING: existing %s was produced with method='%s' -- overwriting with 'ldpred2_bigsnpr' (canonical).\n",
                out_local, old$method[1]))
  }
}
fwrite(prs_out, out_local, sep = "\t")
system2("gsutil", c("cp", out_local,
  paste0(WORKSPACE_BUCKET, "/prs/prs_scores_aou.tsv")))

meta <- data.table(
  trait          = c("AD",                "SCZ"),
  n_matched_snp  = c(prs_ad_res$n_matched, prs_scz_res$n_matched),
  ldsc_h2        = c(prs_ad_res$h2,        prs_scz_res$h2),
  ldsc_intercept = c(prs_ad_res$ldsc_int,  prs_scz_res$ldsc_int),
  n_valid_chains = c(prs_ad_res$n_valid_chains, prs_scz_res$n_valid_chains),
  n_samples      = nrow(prs_out),
  timestamp      = format(Sys.time())
)
fwrite(meta, file.path(WORK_DIR, "ldpred2_metadata.tsv"), sep = "\t")
system2("gsutil", c("cp",
  file.path(WORK_DIR, "ldpred2_metadata.tsv"),
  paste0(WORKSPACE_BUCKET, "/prs/")))

cat(sprintf("\n=== [11d] done: %s ===\n", format(Sys.time())))
cat(sprintf("Saved: %s/prs/prs_scores_aou.tsv\n", WORKSPACE_BUCKET))
