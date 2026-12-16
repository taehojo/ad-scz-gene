#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 00 (Setup): Installs the LDSC conda environment, MAGMA and R packages; downloads the LDSC/MAGMA reference files
# Manuscript: -
# Run on: Local (Windows; Git Bash)
# Main outputs: tools/, reference/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 00_setup_environment.sh
# Environment setup: conda env, LDSC, MAGMA, R packages, reference-file downloads
set -euo pipefail

source /c/AD_Schizo/config.sh

LOG="${LOGS_DIR}/00_setup_environment.log"
mkdir -p "${LOGS_DIR}"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [00] environment setup start: $(date) ==="

# ── conda initialisation ────────────────────────────────────────────────────────
source "${CONDA_BASE}/etc/profile.d/conda.sh"

# ── 1. LDSC conda environment ───────────────────────────────────────────────────
echo "[1/5] Checking the LDSC conda environment..."
if conda env list | grep -q "^${LDSC_ENV_NAME}"; then
    echo "  -> ${LDSC_ENV_NAME} already exists, skipping"
else
    echo "  -> creating ${LDSC_ENV_NAME} (Python 3.10)..."
    # LDSC is not compatible with Python 3.14 -- pinned to 3.10
    conda create -y -n "${LDSC_ENV_NAME}" python=3.10 numpy scipy pandas bitarray
    echo "  -> conda environment created"
fi

# ── 2. LDSC installation ────────────────────────────────────────────────────────
echo "[2/5] Checking the LDSC installation..."
if [[ -f "${LDSC_DIR}/ldsc.py" ]]; then
    echo "  -> LDSC already installed"
else
    echo "  -> cloning LDSC..."
    # Python 3 port of LDSC (CBIIT/ldsc), pinned to the commit used for all analyses
    # (the original bulik/ldsc requires Python 2.7)
    git clone https://github.com/CBIIT/ldsc.git "${LDSC_DIR}"
    git -C "${LDSC_DIR}" checkout 9c781563fc809dd8c449a677a7ada686a241fe9d
    echo "  -> LDSC cloned"
fi

# ── 3. MAGMA Windows binary ─────────────────────────────────────────────────────
# NOTE: ctg.cncr.nl sometimes redirects to an HTML page instead of the file.
# If download fails, manually download from: https://ctg.cncr.nl/software/magma/
# and place the .exe at ${MAGMA_BIN} (e.g. C:/AD_Schizo/tools/magma/magma.exe)
echo "[3/5] Checking the MAGMA installation..."
if [[ -f "${MAGMA_BIN}" ]]; then
    echo "  -> MAGMA already installed"
else
    echo "  -> downloading the MAGMA Windows binary..."
    MAGMA_TOOLS_DIR="${TOOLS_DIR}/magma"
    mkdir -p "${MAGMA_TOOLS_DIR}"
    MAGMA_ZIP="${MAGMA_TOOLS_DIR}/magma_win.zip"
    MAGMA_DOWNLOADED=false
    for MAGMA_URL in \
        "https://ctg.cncr.nl/software/MAGMA/prog/magma_v1.10_win.zip" \
        "https://ctg.cncr.nl/software/magma/prog/magma_v1.10_win.zip"; do
        curl -L --fail -o "${MAGMA_ZIP}" "${MAGMA_URL}" 2>/dev/null && \
            [[ $(wc -c < "${MAGMA_ZIP}") -gt 100000 ]] && \
            { MAGMA_DOWNLOADED=true; break; }
        rm -f "${MAGMA_ZIP}"
    done
    if [[ "${MAGMA_DOWNLOADED}" == true ]]; then
        unzip -o "${MAGMA_ZIP}" -d "${MAGMA_TOOLS_DIR}"
        rm "${MAGMA_ZIP}"
        echo "  -> MAGMA installed: ${MAGMA_BIN}"
    else
        echo "  !! automatic MAGMA download failed. Download it manually:"
        echo "     https://ctg.cncr.nl/software/magma/"
        echo "     and place magma.exe in ${MAGMA_TOOLS_DIR}/."
    fi
fi

# ── 4. Reference-file downloads ─────────────────────────────────────────────────
echo "[4/5] Downloading reference files..."

# 4a. EUR LD scores (for LDSC)
if [[ -d "${LD_SCORE_DIR}" ]] && compgen -G "${LD_SCORE_DIR}/*.l2.ldscore.gz" > /dev/null 2>&1; then
    echo "  -> EUR LD scores already present"
else
    echo "  -> downloading EUR LD scores..."
    curl -L -o "${REF_DIR}/eur_w_ld_chr.tar.bz2" \
        "https://data.broadinstitute.org/alkesgroup/LDSCORE/eur_w_ld_chr.tar.bz2"
    tar -xjf "${REF_DIR}/eur_w_ld_chr.tar.bz2" -C "${REF_DIR}/"
    rm "${REF_DIR}/eur_w_ld_chr.tar.bz2"
    echo "  -> EUR LD scores done"
fi

# 4b. HapMap3 SNP list
if [[ -f "${SNPLIST}" ]]; then
    echo "  -> HapMap3 SNP list already present"
else
    echo "  -> downloading the HapMap3 SNP list..."
    curl -L -o "${SNPLIST}.bz2" \
        "https://data.broadinstitute.org/alkesgroup/LDSCORE/w_hm3.snplist.bz2"
    bunzip2 "${SNPLIST}.bz2"
    echo "  -> HapMap3 SNP list done"
fi

# 4c. BaselineLD v2.2 (for S-LDSC)
if [[ -d "${BASELINE_ANNOT_DIR}" ]] && compgen -G "${BASELINE_ANNOT_DIR}/*.annot.gz" > /dev/null 2>&1; then
    echo "  -> BaselineLD v2.2 already present"
else
    echo "  -> downloading BaselineLD v2.2 (large; takes a while)..."
    curl -L -o "${REF_DIR}/baselineLD_v2.2.tgz" \
        "https://data.broadinstitute.org/alkesgroup/LDSCORE/baselineLD_v2.2.tgz"
    tar -xzf "${REF_DIR}/baselineLD_v2.2.tgz" -C "${REF_DIR}/"
    rm "${REF_DIR}/baselineLD_v2.2.tgz"
    echo "  -> BaselineLD v2.2 done"
fi

# 4d. MAGMA gene location (NCBI37 preferred — matches 1000G GRCh37 reference)
# NOTE: ctg.cncr.nl may redirect to HTML; if download fails, manually place
# NCBI37.gene.loc (or NCBI38.gene.loc) under ${REF_DIR}/magma/NCBI37/ (or NCBI38/)
NCBI37_LOC="${REF_DIR}/magma/NCBI37/NCBI37.gene.loc"
NCBI38_LOC="${REF_DIR}/magma/NCBI38/NCBI38.gene.loc"
if [[ -f "${NCBI37_LOC}" ]] || [[ -f "${NCBI38_LOC}" ]]; then
    echo "  -> MAGMA gene location already present"
else
    echo "  -> downloading MAGMA gene location (NCBI37 preferred)..."
    mkdir -p "${REF_DIR}/magma"
    GENELOC_DOWNLOADED=false
    # Try NCBI37 first
    for GENELOC_URL in \
        "https://ctg.cncr.nl/software/MAGMA/aux_files/NCBI37.3.zip" \
        "https://ctg.cncr.nl/software/magma/aux_files/NCBI37.3.zip"; do
        TMPZIP="${REF_DIR}/magma/NCBI37.zip"
        curl -L --fail -o "${TMPZIP}" "${GENELOC_URL}" 2>/dev/null && \
            [[ $(wc -c < "${TMPZIP}") -gt 50000 ]] && {
            mkdir -p "${REF_DIR}/magma/NCBI37"
            unzip -o "${TMPZIP}" -d "${REF_DIR}/magma/NCBI37"
            rm "${TMPZIP}"
            # Rename to standard name if needed
            find "${REF_DIR}/magma/NCBI37" -name "*.gene.loc" | head -1 | \
                xargs -I{} mv {} "${NCBI37_LOC}" 2>/dev/null || true
            GENELOC_DOWNLOADED=true; break
        }
        rm -f "${TMPZIP}"
    done
    # Fallback to NCBI38
    if [[ "${GENELOC_DOWNLOADED}" == false ]]; then
        for GENELOC_URL in \
            "https://ctg.cncr.nl/software/MAGMA/aux_files/NCBI38.zip" \
            "https://ctg.cncr.nl/software/magma/aux_files/NCBI38.zip"; do
            TMPZIP="${REF_DIR}/magma/NCBI38.zip"
            curl -L --fail -o "${TMPZIP}" "${GENELOC_URL}" 2>/dev/null && \
                [[ $(wc -c < "${TMPZIP}") -gt 50000 ]] && {
                mkdir -p "${REF_DIR}/magma/NCBI38"
                unzip -o "${TMPZIP}" -d "${REF_DIR}/magma/NCBI38"
                rm "${TMPZIP}"
                GENELOC_DOWNLOADED=true; break
            }
            rm -f "${TMPZIP}"
        done
    fi
    if [[ "${GENELOC_DOWNLOADED}" == true ]]; then
        echo "  -> MAGMA gene location done"
    else
        echo "  !! automatic MAGMA gene.loc download failed. Download it manually:"
        echo "     https://ctg.cncr.nl/software/magma/ → Auxiliary files"
        echo "     and place NCBI37.3.gene.loc in ${REF_DIR}/magma/NCBI37/."
    fi
fi

# 4e. 1000G EUR reference (for MAGMA)
if compgen -G "${REF_DIR}/magma/g1000_eur/g1000_eur.bed" > /dev/null 2>&1; then
    echo "  -> 1000G EUR reference already present"
else
    echo "  -> downloading the 1000G EUR reference..."
    mkdir -p "${REF_DIR}/magma/g1000_eur"
    G1K_ZIP="${REF_DIR}/magma/g1000_eur.zip"
    G1K_DOWNLOADED=false
    for G1K_URL in \
        "https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_eur.zip" \
        "https://ctg.cncr.nl/software/magma/ref_data/g1000_eur.zip"; do
        curl -L --fail -o "${G1K_ZIP}" "${G1K_URL}" 2>/dev/null && \
            [[ $(wc -c < "${G1K_ZIP}") -gt 1000000 ]] && \
            { G1K_DOWNLOADED=true; break; }
        rm -f "${G1K_ZIP}"
    done
    if [[ "${G1K_DOWNLOADED}" == true ]]; then
        unzip -o "${G1K_ZIP}" -d "${REF_DIR}/magma/g1000_eur"
        rm "${G1K_ZIP}"
        echo "  -> 1000G EUR reference done"
    else
        echo "  !! automatic g1000_eur download failed. Download it manually:"
        echo "     https://ctg.cncr.nl/software/magma/ → Reference data"
        echo "     and unzip g1000_eur.zip into ${REF_DIR}/magma/g1000_eur/."
    fi
fi

# 4f. LD blocks, GRCh37 (LAVA in 05, block-permutation test in 09i)
#     Berisa & Pickrell (2016) European blocks from ldetect-data (1,703 autosomal blocks).
#     The blocks must be GRCh37 because the reference panel is GRCh37 (see config.R).
LD_BLOCKS="${REF_DIR}/ld_blocks/berisa_pickrell_EUR_hg19.bed"
if [[ -f "${LD_BLOCKS}" ]]; then
    echo "  -> LD blocks (GRCh37) already present"
else
    echo "  -> downloading LD blocks (Berisa & Pickrell, EUR, GRCh37)..."
    mkdir -p "${REF_DIR}/ld_blocks"
    if curl -L --fail -o "${LD_BLOCKS}" \
        "https://bitbucket.org/nygcresearch/ldetect-data/raw/master/EUR/fourier_ls-all.bed"; then
        echo "  -> LD blocks done"
    else
        rm -f "${LD_BLOCKS}"
        echo "  !! automatic LD-block download failed. Download EUR/fourier_ls-all.bed from"
        echo "     https://bitbucket.org/nygcresearch/ldetect-data and save it as ${LD_BLOCKS}."
    fi
fi

# 4g. GENCODE v26 gene models mapped to GRCh37 (positions of TWAS genes in 09i;
#     GTEx v8 expression models are built on GENCODE v26)
GENCODE_GTF="${REF_DIR}/gencode/gencode.v26lift37.annotation.gtf.gz"
if [[ -f "${GENCODE_GTF}" ]]; then
    echo "  -> GENCODE v26 (GRCh37 mapping) already present"
else
    echo "  -> downloading GENCODE v26 gene models on GRCh37 (48 MB)..."
    mkdir -p "${REF_DIR}/gencode"
    if curl -L --fail -o "${GENCODE_GTF}" \
        "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_26/GRCh37_mapping/gencode.v26lift37.annotation.gtf.gz"; then
        echo "  -> GENCODE v26 (GRCh37 mapping) done"
    else
        rm -f "${GENCODE_GTF}"
        echo "  !! automatic GENCODE download failed. Download gencode.v26lift37.annotation.gtf.gz from"
        echo "     https://www.gencodegenes.org/human/release_26lift37.html and save it as ${GENCODE_GTF}."
    fi
fi

# ── 5. R package installation ───────────────────────────────────────────────────
echo "[5/5] Checking R packages..."
R_SETUP_SCRIPT="${SCRIPTS_DIR}/00_install_r_packages.R"

cat > "${R_SETUP_SCRIPT}" << 'REOF'
options(repos = c(CRAN = "https://cloud.r-project.org"))

# R.utils: data.table::fread() needs it to read the gzip-compressed GWAS files
required_cran <- c(
  "data.table", "R.utils", "tidyverse", "ggplot2", "ggrepel", "optparse",
  "coloc", "susieR", "MendelianRandomization",
  "jsonlite", "remotes", "BiocManager"
)

installed <- rownames(installed.packages())
to_install <- setdiff(required_cran, installed)
if (length(to_install) > 0) {
  cat("Installing CRAN packages:", paste(to_install, collapse=", "), "\n")
  install.packages(to_install)
} else {
  cat("All CRAN packages installed\n")
}

# Bioconductor
bioc_required <- c("GenomicRanges", "IRanges", "biomaRt")
bioc_to_install <- setdiff(bioc_required, rownames(installed.packages()))
if (length(bioc_to_install) > 0) {
  cat("Installing Bioconductor packages:", paste(bioc_to_install, collapse=", "), "\n")
  BiocManager::install(bioc_to_install, ask = FALSE)
}

# GitHub packages
github_pkgs <- list(
  GenomicSEM  = "GenomicSEM/GenomicSEM",
  cause       = "jean997/cause",
  LAVA        = "josefin-werme/LAVA",
  MRPRESSO    = "rondolab/MR-PRESSO"
)
for (pkg in names(github_pkgs)) {
  if (!pkg %in% rownames(installed.packages())) {
    cat("Installing GitHub package:", pkg, "\n")
    remotes::install_github(github_pkgs[[pkg]], upgrade = "never")
  } else {
    cat(pkg, "already installed\n")
  }
}

cat("\n=== R package installation done ===\n")
REOF

"${RSCRIPT}" "${R_SETUP_SCRIPT}" 2>&1 | tee -a "${LOG}"

# ── Final check ─────────────────────────────────────────────────────────────────
echo ""
echo "=== [00] environment setup done: $(date) ==="
echo ""
echo "Next steps:"
echo "  1. Check the AD GWAS file: ls ${DATA_RAW}/"
echo "  2. Check the SCZ GWAS file (PGC download may require registration)"
echo "  3. bash ${SCRIPTS_DIR}/01_munge_sumstats.sh"
