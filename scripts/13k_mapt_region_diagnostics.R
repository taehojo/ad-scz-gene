# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): chr17q21.31 diagnostics (R1): harmonization, LD reference (1000G vs UK Biobank), coloc with UKB LD, conditioning on the H1/H2 tag rs8070723
# Manuscript: Sec 2.4, 3.5; Table S15; Figure 3B
# Run on: Local (Windows; R 4.5.3)
# Main outputs: results/mapt_r1/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 13k_mapt_region_diagnostics.R  (R1 revision, Reviewer #1 comment 2; 2026-12-10)
#
# chr17q21.31 (MAPT-KANSL1) diagnostics requested by the reviewer:
#   A. variant harmonization / build / allele alignment / allele-frequency QC
#   B. LD-reference suitability: 1000G EUR (n=489, used in the original analyses) vs a
#      UK Biobank European LD reference (n=362,320; Prive et al. bigsnpr LD, HapMap3)
#   C. coloc.abf and coloc.susie re-run with the UKB LD reference (HapMap3 variants)
#   D. haplotype-aware conditional analysis on the H1/H2 inversion tag rs8070723
#      (single-SNP conditioning from summary statistics + UKB LD, GCTA-COJO-style)
#   E. regional association plots (written as data for 13k_plot_mapt_region.py)
#
# Inputs: raw GWAS (AD Bellenguez 2022 GRCh38; SCZ PGC3 GRCh37), 1000G EUR plink,
#         reference/ukb_ld_prive/{map.rds, ldref/LD_with_blocks_chr17.rds}
# Outputs: results/mapt_r1/*.tsv
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(susieR); library(coloc)
})
source("C:/AD_Schizo/config.R")
set.seed(20261210)
OUT <- file.path(RES_DIR, "mapt_r1"); dir.create(OUT, showWarnings = FALSE)

# region in GRCh37 (covers GRN at 42.4 Mb and the H1/H2 inversion ~43.6-44.9 Mb)
CHRN <- 17L; R_LO <- 40.9e6; R_HI <- 45.4e6
INV_LO <- 43.5e6; INV_HI <- 44.95e6         # inversion/MAPT-KANSL1 window used for coloc
TAG <- "rs8070723"                           # H1/H2 tag (H2 allele freq ~0.23 in EUR)

cat("=== [13k] chr17q21.31 diagnostics:", format(Sys.time()), "===\n")

# ── load raw sumstats (region only) ──────────────────────────────────────────
ad_raw <- fread(cmd = sprintf("gzip -dc %s", file.path(BASE_DIR, "data/raw/bellenguez2022_AD.tsv.gz")))
ad_raw <- ad_raw[chromosome == CHRN]
ad <- ad_raw[, .(rsid = variant_id, pos38 = base_pair_location, ea = toupper(effect_allele),
                 oa = toupper(other_allele), eaf = effect_allele_frequency,
                 beta = beta, se = standard_error, p = p_value,
                 N = n_cases + n_controls, ncase = n_cases)]
rm(ad_raw); gc()
scz_raw <- fread(cmd = sprintf("gzip -dc %s | grep -v '^##'", file.path(BASE_DIR, "data/raw/pgc3_SCZ.tsv.gz")))
scz_raw <- scz_raw[CHROM == CHRN]
scz <- scz_raw[, .(rsid = ID, pos37 = POS, ea = toupper(A1), oa = toupper(A2), eaf = FCON,
                   beta = BETA, se = SE, p = PVAL, N = NCAS + NCON, ncase = NCAS, info = IMPINFO)]
rm(scz_raw); gc()

map <- as.data.table(readRDS(file.path(BASE_DIR, "reference/ukb_ld_prive/map.rds")))
map[, idx_all := .I]
map17 <- map[chr == CHRN]
map17[, idx_chr := .I]                       # row index into the chr17 LD matrix
LD17 <- readRDS(file.path(BASE_DIR, "reference/ukb_ld_prive/ldref/LD_with_blocks_chr17.rds"))
stopifnot(nrow(LD17) == nrow(map17))
reg_map <- map17[pos >= R_LO & pos <= R_HI]

bim <- fread(paste0(MERGED_PLINK, ".bim"), col.names = c("BCHR","rsid","CM","pos37","a1g","a2g"))[BCHR == CHRN]

# ── A. harmonization QC ──────────────────────────────────────────────────────
comp <- c(A = "T", T = "A", C = "G", G = "C")
allele_class <- function(ea, oa, r1, r0) {   # r1 = reference effect allele (map a1)
  fifelse(paste0(ea, oa) %in% c("AT","TA","CG","GC"), "ambiguous",
  fifelse(ea == r1 & oa == r0, "concordant",
  fifelse(ea == r0 & oa == r1, "swapped",
  fifelse(comp[ea] == r1 & comp[oa] == r0, "strand_flip",
  fifelse(comp[ea] == r0 & comp[oa] == r1, "strand_flip_swapped", "mismatch")))))
}
qc_one <- function(dt, label, poscol, mappos, off = 0) {
  x <- merge(dt, reg_map[, .(rsid, mpos = get(mappos), a0, a1, af_UKBB)], by = "rsid")
  x[, cls := allele_class(ea, oa, a1, a0)]
  x[, eaf_al := fifelse(cls %in% c("swapped","strand_flip_swapped"), 1 - eaf, eaf)]
  ok <- x[cls %in% c("concordant","swapped","strand_flip","strand_flip_swapped")]
  data.table(trait = label,
    n_region_raw = nrow(dt[get(poscol) >= R_LO + off & get(poscol) <= R_HI + off]),
    n_hm3_in_region = nrow(reg_map),
    n_matched_rsid = nrow(x),
    n_pos_mismatch = sum(x[[poscol]] != x$mpos, na.rm = TRUE),
    n_concordant = sum(x$cls == "concordant"), n_swapped = sum(x$cls == "swapped"),
    n_strand_flip = sum(x$cls %in% c("strand_flip","strand_flip_swapped")),
    n_ambiguous = sum(x$cls == "ambiguous"), n_mismatch = sum(x$cls == "mismatch"),
    af_cor_vs_UKB = round(cor(ok$eaf_al, ok$af_UKBB, use = "complete.obs"), 4),
    n_af_diff_gt_0.10 = sum(abs(ok$eaf_al - ok$af_UKBB) > 0.10, na.rm = TRUE),
    max_af_diff = round(max(abs(ok$eaf_al - ok$af_UKBB), na.rm = TRUE), 3))
}
qcA <- rbind(qc_one(ad,  "AD (Bellenguez, GRCh38)", "pos38", "pos_hg38", off = median(reg_map$pos_hg38 - reg_map$pos)),
             qc_one(scz, "SCZ (PGC3, GRCh37)",      "pos37", "pos"))
# 1000G bim (used for the original coloc/MAGMA LD) vs UKB map: build/allele agreement
bm <- merge(bim[pos37 >= R_LO & pos37 <= R_HI], reg_map[, .(rsid, pos, a0, a1)], by = "rsid")
qcA <- rbind(qcA, data.table(trait = "1000G EUR bim (LD ref used originally)",
  n_region_raw = nrow(bim[pos37 >= R_LO & pos37 <= R_HI]), n_hm3_in_region = nrow(reg_map),
  n_matched_rsid = nrow(bm), n_pos_mismatch = sum(bm$pos37 != bm$pos),
  n_concordant = sum(allele_class(bm$a1g, bm$a2g, bm$a1, bm$a0) %in% c("concordant","swapped")),
  n_swapped = NA, n_strand_flip = NA, n_ambiguous = sum(allele_class(bm$a1g, bm$a2g, bm$a1, bm$a0) == "ambiguous"),
  n_mismatch = sum(allele_class(bm$a1g, bm$a2g, bm$a1, bm$a0) == "mismatch"),
  af_cor_vs_UKB = NA, n_af_diff_gt_0.10 = NA, max_af_diff = NA), fill = TRUE)
fwrite(qcA, file.path(OUT, "A_harmonization_qc.tsv"), sep = "\t")
print(qcA)

# ── harmonize both traits to the UKB map (a1 = effect allele), drop ambiguous ──
harm <- function(dt) {
  x <- merge(dt, reg_map[, .(rsid, pos, a0, a1, af_UKBB, idx_chr)], by = "rsid")
  x[, cls := allele_class(ea, oa, a1, a0)]
  x <- x[cls %in% c("concordant","swapped","strand_flip","strand_flip_swapped")]
  x[cls %in% c("swapped","strand_flip_swapped"), beta := -beta]
  x[, z := beta / se]
  x[order(pos)]
}
adh <- harm(ad); sch <- harm(scz)
common <- intersect(adh$rsid, sch$rsid)
adh <- adh[rsid %in% common][order(pos)]; sch <- sch[rsid %in% common][order(pos)]
stopifnot(identical(adh$rsid, sch$rsid))
cat("harmonized HM3 SNPs in region (both traits):", nrow(adh), "\n")

ukb_ld <- function(idx) as.matrix(LD17[idx, idx])

# 1000G LD for the same SNPs (plink --r square), signed to UKB a1
plink_ld <- function(snps) {
  f <- tempfile(); writeLines(snps, paste0(f, ".snps"))
  system2(PLINK_BIN, c("--bfile", MERGED_PLINK, "--extract", paste0(f, ".snps"),
          "--r", "square", "--keep-allele-order", "--write-snplist", "--out", f, "--silent"),
          stdout = FALSE, stderr = FALSE)
  m <- as.matrix(fread(paste0(f, ".ld"), header = FALSE))
  s <- readLines(paste0(f, ".snplist")); dimnames(m) <- list(s, s); m
}

# ── B. LD reference suitability ──────────────────────────────────────────────
win <- adh[pos >= INV_LO & pos <= INV_HI]$rsid
R_ukb <- ukb_ld(adh[rsid %in% win]$idx_chr); dimnames(R_ukb) <- list(win, win)
R_1kg <- plink_ld(win)
in1k <- intersect(win, rownames(R_1kg))
# sign-align 1000G LD to UKB a1 via bim alleles
b2 <- bim[match(in1k, rsid)]; m2 <- reg_map[match(in1k, rsid)]
sgn <- fifelse(b2$a1g == m2$a1 | comp[b2$a1g] == m2$a1, 1, -1)
R_1kg <- R_1kg[in1k, in1k] * outer(sgn, sgn)
Ru <- R_ukb[in1k, in1k]
ut <- upper.tri(Ru)
ld_cmp <- data.table(n_snps = length(in1k), cor_r = cor(Ru[ut], R_1kg[ut]),
                     mean_abs_diff_r = mean(abs(Ru[ut] - R_1kg[ut])),
                     pct_pairs_absdiff_gt_0.2 = 100 * mean(abs(Ru[ut] - R_1kg[ut]) > 0.2))

kr_pct <- function(z, R, n) {
  k <- tryCatch(kriging_rss(z, R, n = n), error = function(e) NULL)
  if (is.null(k)) return(c(NA, NA))
  d <- k$conditional_dist
  c(100 * mean(abs(d$z_std_diff) > 2), 100 * mean(abs(d$z_std_diff) > 3))
}
sub_a <- adh[match(in1k, rsid)]; sub_s <- sch[match(in1k, rsid)]
nA <- median(sub_a$N); nS <- median(sub_s$N)
kd <- rbind(
  data.table(trait = "AD",  ld_ref = "1000G EUR (n=489)",  t(kr_pct(sub_a$z, R_1kg, nA))),
  data.table(trait = "AD",  ld_ref = "UKB EUR (n=362,320)", t(kr_pct(sub_a$z, Ru,   nA))),
  data.table(trait = "SCZ", ld_ref = "1000G EUR (n=489)",  t(kr_pct(sub_s$z, R_1kg, nS))),
  data.table(trait = "SCZ", ld_ref = "UKB EUR (n=362,320)", t(kr_pct(sub_s$z, Ru,   nS))))
setnames(kd, c("V1","V2"), c("pct_flagged_absZdiff_gt2", "pct_flagged_absZdiff_gt3"))
kd[, n_snps := length(in1k)]
fwrite(ld_cmp, file.path(OUT, "B_ld_reference_comparison.tsv"), sep = "\t")
fwrite(kd, file.path(OUT, "B_kriging_ld_mismatch.tsv"), sep = "\t")
print(ld_cmp); print(kd)

# ── C. coloc.abf + coloc.susie with UKB LD (inversion window, HM3 SNPs) ──────
mkd <- function(x, R, s) {
  d <- list(beta = setNames(x$beta, x$rsid), varbeta = setNames(x$se^2, x$rsid),
       snp = x$rsid, position = x$pos, type = "cc", s = s, N = median(x$N))
  if (!is.null(R)) d$LD <- R
  d
}
wa <- adh[rsid %in% win]; ws <- sch[rsid %in% win]
dA <- mkd(wa, R_ukb, median(wa$ncase / wa$N)); dS <- mkd(ws, R_ukb, median(ws$ncase / ws$N))
abf <- coloc.abf(dA, dS)$summary
sus_res <- list()
for (L in c(5L, 10L)) {
  sA <- tryCatch(runsusie(dA, L = L, maxit = 1000, repeat_until_convergence = FALSE), error = function(e) e)
  sS <- tryCatch(runsusie(dS, L = L, maxit = 1000, repeat_until_convergence = FALSE), error = function(e) e)
  okA <- !inherits(sA, "error") && isTRUE(sA$converged)
  okS <- !inherits(sS, "error") && isTRUE(sS$converged)
  row <- data.table(L = L, susie_AD_converged = okA, susie_SCZ_converged = okS,
                    n_cs_AD = if (okA) length(sA$sets$cs) else NA_integer_,
                    n_cs_SCZ = if (okS) length(sS$sets$cs) else NA_integer_,
                    max_PP.H4 = NA_real_, max_PP.H3 = NA_real_, note = "")
  if (!okA) row$note <- paste("AD:", if (inherits(sA, "error")) conditionMessage(sA) else "not converged")
  if (!okS) row$note <- paste(row$note, "SCZ:", if (inherits(sS, "error")) conditionMessage(sS) else "not converged")
  if (okA && okS && length(sA$sets$cs) && length(sS$sets$cs)) {
    cs <- coloc.susie(sA, sS)$summary
    row$max_PP.H4 <- max(cs$PP.H4.abf); row$max_PP.H3 <- cs$PP.H3.abf[which.max(cs$PP.H4.abf)]
    fwrite(as.data.table(cs), file.path(OUT, sprintf("C_coloc_susie_pairs_L%d.tsv", L)), sep = "\t")
  }
  sus_res[[length(sus_res) + 1]] <- row
}
cC <- rbind(data.table(analysis = "coloc.abf, HM3 SNPs, UKB-matched harmonization",
                       n_snps = length(win), PP.H3 = abf[["PP.H3.abf"]], PP.H4 = abf[["PP.H4.abf"]]))
fwrite(cC, file.path(OUT, "C_coloc_abf_ukb.tsv"), sep = "\t")
fwrite(rbindlist(sus_res), file.path(OUT, "C_coloc_susie_ukbld.tsv"), sep = "\t")
print(cC); print(rbindlist(sus_res))

# ── D. conditional on H1/H2 tag (rs8070723) and on each trait's lead ─────────
cond_on <- function(x, tag) {
  t <- which(x$rsid == tag); if (!length(t)) return(NULL)
  r <- as.numeric(as.matrix(LD17[x$idx_chr, x$idx_chr[t]]))
  zc <- (x$z - r * x$z[t]) / sqrt(pmax(1 - r^2, 1e-6))
  zc[t] <- NA
  data.table(rsid = x$rsid, pos = x$pos, r_tag = r, z = x$z, z_cond = zc,
             p = 2 * pnorm(-abs(x$z)), p_cond = 2 * pnorm(-abs(zc)))
}
condA <- cond_on(adh, TAG); condS <- cond_on(sch, TAG)
summ_cond <- function(cd, lab, tag) {
  inv <- cd[pos >= INV_LO & pos <= INV_HI]
  data.table(trait = lab, conditioned_on = tag,
    tag_z = cd[rsid == tag]$z, tag_p = cd[rsid == tag]$p,
    min_p_inversion_before = min(inv$p, na.rm = TRUE),
    min_p_inversion_after = min(inv$p_cond, na.rm = TRUE),
    top_snp_after = inv[which.min(p_cond)]$rsid,
    n_p_lt_5e8_before = sum(inv$p < 5e-8, na.rm = TRUE),
    n_p_lt_5e8_after = sum(inv$p_cond < 5e-8, na.rm = TRUE),
    n_p_lt_1e4_after = sum(inv$p_cond < 1e-4, na.rm = TRUE),
    min_p_region_after = min(cd$p_cond, na.rm = TRUE),
    top_snp_region_after = cd[which.min(p_cond)]$rsid)
}
dD <- rbind(summ_cond(condA, "AD", TAG), summ_cond(condS, "SCZ", TAG))
# conditional coloc in the inversion window (beta_cond = z_cond * se)
ca <- merge(wa, condA[, .(rsid, z_cond)], by = "rsid")[!is.na(z_cond)][order(pos)]
cs_ <- merge(ws, condS[, .(rsid, z_cond)], by = "rsid")[!is.na(z_cond)][order(pos)]
ca[, beta := z_cond * se]; cs_[, beta := z_cond * se]
abf_c <- coloc.abf(mkd(ca, NULL, median(ca$ncase / ca$N)), mkd(cs_, NULL, median(cs_$ncase / cs_$N)))$summary
dD[, coloc_PP.H4_after_conditioning := abf_c[["PP.H4.abf"]]]
dD[, coloc_PP.H3_after_conditioning := abf_c[["PP.H3.abf"]]]
fwrite(dD, file.path(OUT, "D_conditional_H1H2_tag.tsv"), sep = "\t")
print(dD)

# ── E. regional-plot data (all raw SNPs; r2 with tag from UKB LD for HM3 SNPs) ─
# AD positions converted to GRCh37 via UKB map where available; others via 1000G bim
pos37_ad <- merge(ad[, .(rsid, p)], map17[, .(rsid, pos)], by = "rsid", all.x = TRUE)
pos37_ad <- merge(pos37_ad, bim[, .(rsid, pos37b = pos37)], by = "rsid", all.x = TRUE)
pos37_ad[, pos37 := fifelse(!is.na(pos), pos, pos37b)]
rA <- condA[, .(rsid, r2_tag = r_tag^2)]
plotA <- merge(pos37_ad[!is.na(pos37) & pos37 >= R_LO & pos37 <= R_HI, .(rsid, pos37, p)], rA, by = "rsid", all.x = TRUE)
plotS <- merge(scz[pos37 >= R_LO & pos37 <= R_HI, .(rsid, pos37, p)], condS[, .(rsid, r2_tag = r_tag^2)], by = "rsid", all.x = TRUE)
fwrite(plotA, file.path(OUT, "E_regional_AD.tsv"), sep = "\t")
fwrite(plotS, file.path(OUT, "E_regional_SCZ.tsv"), sep = "\t")
fwrite(rbind(condA[, trait := "AD"], condS[, trait := "SCZ"]), file.path(OUT, "E_conditional_hm3.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("=== [13k] done:", format(Sys.time()), "===\n")
