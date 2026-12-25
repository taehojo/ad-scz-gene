# config.R -- shared settings for the AD-SCZ project
# Every R script starts with: source("C:/AD_Schizo/config.R")

# ── Project paths ───────────────────────────────────────────────────────────────
BASE_DIR   <- "C:/AD_Schizo"
DATA_RAW   <- file.path(BASE_DIR, "data/raw")
DATA_PROC  <- file.path(BASE_DIR, "data/processed")
REF_DIR    <- file.path(BASE_DIR, "reference")
RES_DIR    <- file.path(BASE_DIR, "results")
TOOLS_DIR  <- file.path(BASE_DIR, "tools")

# ── Preprocessed summary statistics ────────────────────────────────────────────
AD_PREP_GZ  <- file.path(DATA_PROC, "AD_prep.tsv.gz")
SCZ_PREP_GZ <- file.path(DATA_PROC, "SCZ_prep.tsv.gz")
AD_MUNGE    <- file.path(DATA_PROC, "AD_munged.sumstats.gz")
SCZ_MUNGE   <- file.path(DATA_PROC, "SCZ_munged.sumstats.gz")

# ── Raw column names -- used by the preprocessing scripts (01-02) when reading the raw files ─
# Bellenguez 2022 AD raw
AD_RAW_SNP  <- "variant_id";        AD_RAW_CHR  <- "chromosome"
AD_RAW_BP   <- "base_pair_location"; AD_RAW_A1   <- "effect_allele"
AD_RAW_A2   <- "other_allele";       AD_RAW_BETA <- "beta"
AD_RAW_SE   <- "standard_error";     AD_RAW_P    <- "p_value"
AD_RAW_NCASE <- "n_cases";           AD_RAW_NCON  <- "n_controls"

# PGC3 Trubetskoy 2022 SCZ raw
SCZ_RAW_SNP  <- "ID";   SCZ_RAW_CHR  <- "CHROM"; SCZ_RAW_BP  <- "POS"
SCZ_RAW_A1   <- "A1";   SCZ_RAW_A2   <- "A2"
SCZ_RAW_BETA <- "BETA"; SCZ_RAW_SE   <- "SE";    SCZ_RAW_P   <- "PVAL"
SCZ_RAW_NCASE <- "NCAS"; SCZ_RAW_NCON <- "NCON"

# ── Processed column names -- AD_prep.tsv.gz / SCZ_prep.tsv.gz (LDSC format) ─────
PREP_SNP  <- "SNP";  PREP_A1   <- "A1";   PREP_A2  <- "A2"
PREP_BETA <- "BETA"; PREP_SE   <- "SE";   PREP_P   <- "P"
PREP_N    <- "N"

# ── Reference panel ───────────────────────────────────────────────────────────
MERGED_PLINK <- file.path(REF_DIR, "1000G_EUR_Phase3_plink", "1000G.EUR.QC.merged")
LD_SCORE_DIR <- file.path(REF_DIR, "eur_w_ld_chr")

# LD blocks for LAVA (05) and the block-permutation test (09i). GRCh37, to match the
# reference panel above: Berisa & Pickrell (2016) European blocks (ldetect-data,
# EUR/fourier_ls-all.bed; 1,703 autosomal blocks).
# The runs reported up to R1 used reference/hess/hess_loci.bed, which holds the GRCh38
# blocks of MacDonald et al. (2022; deCODE_EUR_LD_blocks.bed, 1,361 blocks). Applied to
# GRCh37 positions those boundaries do not mark LD breaks, so that file is no longer the
# default. To reproduce the earlier numbers exactly, set LD_BLOCK_FILE to it and
# LD_BLOCK_BUILD_CHECK to FALSE.
LD_BLOCK_FILE        <- file.path(REF_DIR, "ld_blocks", "berisa_pickrell_EUR_hg19.bed")
LD_BLOCK_BUILD_CHECK <- TRUE

# ── Tool paths ──────────────────────────────────────────────────────────────────
PLINK_BIN   <- file.path(TOOLS_DIR, "plink/plink.exe")
MAGMA_BIN   <- file.path(TOOLS_DIR, "magma/magma.exe")
MAGMA_BFILE <- MERGED_PLINK  # reuse existing genome-wide 1000G EUR Phase3 merged bfile (avoids re-downloading MAGMA's own g1000_eur bundle; same population/build)

# MAGMA gene.loc: NCBI37 (hg19) preferred -- same assembly as the 1000G Phase3 reference
# Size check (> 10KB) guards against empty files or corrupted HTML downloads
MAGMA_GENE_LOC <- NULL
for (.candidate in c(
  file.path(REF_DIR, "magma/NCBI37/NCBI37.gene.loc"),
  file.path(REF_DIR, "magma/NCBI38/NCBI38.gene.loc")
)) {
  if (file.exists(.candidate) && file.info(.candidate)$size > 10000L) {
    MAGMA_GENE_LOC <- .candidate; break
  }
}
rm(.candidate)

# ── Sample information ──────────────────────────────────────────────────────────
# AD: Bellenguez 2022 Stage I discovery meta-analysis (N=487,511; cases=85,934
# [39,106 clinically diagnosed + 46,828 UK Biobank by-proxy]; controls=401,577).
# Corrected 2026-07-16: previously hardcoded as the paper's abstract-level combined
# Stage I+II total (N=788,989; cases=111,326; controls=677,663), but Stage II was a
# targeted replication of candidate loci with no genome-wide summary statistics
# release -- the actual analyzed summary statistics (and Kumar et al. 2026's,
# independently) are Stage I only. Verified directly against the raw sumstats file
# (data/raw/bellenguez2022_AD.tsv.gz; per-SNP N caps at 487,511) and against Kumar
# et al. 2026's own reported N (ALZ-22-e71278.pdf: "AD Bellenguez et al. 401,577
# 85,934 487,511").
N_AD       <- 487511L
N_AD_CASE  <- 85934L
N_AD_CTRL  <- 401577L
K_S_AD     <- N_AD_CASE / N_AD   # 0.1763 — sample case fraction
K_AD       <- 0.05               # population prevalence

# SCZ: PGC3 EUR subset (N=130,644; cases=53,386; controls=77,258)
N_SCZ      <- 130644L
N_SCZ_CASE <- 53386L
N_SCZ_CTRL <- 77258L
K_S_SCZ    <- N_SCZ_CASE / N_SCZ  # 0.4088 — sample case fraction
K_SCZ      <- 0.01                # population prevalence

S_AD  <- N_AD_CASE  / N_AD   # coloc s parameter
S_SCZ <- N_SCZ_CASE / N_SCZ  # coloc s parameter

# ── Analysis thresholds ─────────────────────────────────────────────────────────
PVAL_GWAS       <- 5e-8
PVAL_MAGMA      <- 2.5e-6    # Bonferroni ~ 0.05/20000
LD_CLUMP_R2     <- 0.001
LD_CLUMP_KB     <- 10000     # 10 Mb window for LD clumping
COLOC_WINDOW_KB <- 500L      # locus window (±500kb around GWAS index SNP) for coloc.abf
COLOC_MIN_SNPS  <- 100L      # minimum common SNPs per locus for coloc.abf (< 100 is unstable)
MAGMA_WINDOW_KB <- 10L       # gene body extension (±10kb) for SNP-to-gene assignment
LAVA_MIN_SNPS   <- 100L      # minimum SNPs per LAVA locus (LAVA recommendation)
COLOC_P12       <- 1e-5      # coloc.abf prior p12 (default)
COLOC_P12_SENS  <- 5e-5      # sensitivity check
COLOC_H4_THRESH           <- 0.8   # high-confidence shared causal variant posterior (H4/H3)
COLOC_H4_CANDIDATE_THRESH <- 0.5   # candidate H4 threshold for sensitivity reporting
MHC_EXCLUDE     <- TRUE      # exclude MHC (chr6:25-35Mb) from locus-based analyses
MHC_CHR         <- 6L
MHC_BP_START    <- 25000000L # GRCh37 MHC boundary (25 Mb)
MHC_BP_END      <- 35000000L # GRCh37 MHC boundary (35 Mb)
LAVA_UNIV_P     <- 0.05      # univariate filter threshold
LAVA_SEED       <- 20261215L # seed for LAVA's simulation-based P values and confidence intervals (R1 rerun)
CAUSE_SEED      <- 2024L     # reproducibility seed for CAUSE
CAUSE_SAMPLE_SIZE        <- 1000000L  # SNPs sampled for CAUSE nuisance parameter estimation
CAUSE_PVAL_THRESH        <- 1e-3      # CAUSE: variant selection threshold (p1 < thresh)
CAUSE_CLUMP_R2           <- 0.01      # CAUSE: LD pruning of the selected variants (r2 threshold)
CAUSE_CLUMP_KB           <- 10000L    # CAUSE: LD pruning window (kb)
F_STAT_THRESH   <- 10L       # MR: minimum F-statistic for instrument strength
MIN_N_FILTER    <- 100L      # munge_sumstats: minimum per-SNP N to retain
MRPRESSO_NBOOT  <- 50000L    # MR-PRESSO (08c, 08d): simulated distributions. The outlier test needs at least
                             # instruments / 0.05 of them (2,600 for 130 instruments); 1,000 until 2026-12-24

# ── Parameters for the MAGMA shared-gene follow-up analyses (09b) ──────────────
COLOC_GENE_WINDOW_BP <- 1.5e6   # window for matching coloc H4 loci to gene positions (allows for hg19/hg38 offsets)
STRING_VERSION       <- "12.0"  # STRINGdb version
STRING_SCORE_MIN     <- 400L    # minimum STRINGdb combined score (medium confidence)
ENRICH_PVAL          <- 0.05    # GO/KEGG/Reactome enrichment p-value cutoff
ENRICH_QVAL          <- 0.20    # enrichment q-value (BH FDR) cutoff
ENRICH_MIN_GS        <- 10L     # minimum gene-set size for enrichment
ENRICH_MAX_GS        <- 500L    # maximum gene-set size for enrichment

# ── LDSC result files ───────────────────────────────────────────────────────────
LDSC_FREE_LOG <- file.path(RES_DIR, "ldsc/AD_SCZ_rg_free_intercept.log")

# ── sc-LDSC proxy annotation sets (BaselineLD v2.2 column names) ───────────────
# L2_0 suffix is appended by LDSC to all annotation category names
SLDSC_NEURONAL_CATS <- c(
  "H3K4me1_peaks_TrynkaL2_0",   # active enhancers (neuronal)
  "H3K9ac_peaks_TrynkaL2_0",    # active promoters (neuronal)
  "FetalDHS_TrynkaL2_0"         # fetal brain chromatin (NPC)
)
SLDSC_IMMUNE_CATS <- c(
  "SuperEnhancer_HniszL2_0",    # super-enhancers (immune/glia)
  "H3K27ac_HniszL2_0",          # active H3K27ac enhancers (immune/glia)
  "H3K27ac_PGC2L2_0"            # PGC2 H3K27ac (neural/immune)
)
