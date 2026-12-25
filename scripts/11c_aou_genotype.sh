#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): Array genotype QC and HapMap3+ filtering (plink2)
# Manuscript: Sec 2.11
# Run on: All of Us Researcher Workbench
# Main outputs: workspace: QC'd plink files
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 11c_aou_genotype.sh
# AoU genotype QC + HapMap3+ filtering
# Run on: AoU Researcher Workbench JupyterLab terminal (NOT Windows local)
#
# Run: AOU_ARRAY_EUR_GCS="gs://fc-aou-datasets-controlled/v8/microarray/plink/arrays" bash 11c_aou_genotype.sh
# Prerequisite: 11b_aou_phenotype.py done (phenotype_aou.tsv in the bucket)
#
# AOU_ARRAY_EUR_GCS can change between CDR versions (the path above is for CDR v8,
# found by listing $CDR_STORAGE_PATH with gsutil ls; the Workbench "Snippets" panel
# has no genomic entries). For another CDR version, locate it as described in the
# AOU_ARRAY_EUR_GCS check below.

set -euo pipefail

WORKSPACE_BUCKET="${WORKSPACE_BUCKET}"
GOOGLE_PROJECT="${GOOGLE_PROJECT}"   # billing project for the requester-pays bucket (Step 1) -- set by default on AoU

WORK_DIR="/home/jupyter/aou_prs"
GENO_DIR="${WORK_DIR}/genotype"
QC_DIR="${WORK_DIR}/qc"
REF_DIR="${WORK_DIR}/reference"

mkdir -p "${GENO_DIR}" "${QC_DIR}" "${REF_DIR}"

PLINK2="plink2"

# Check that plink2 exists before Step 1 (a billed requester-pays raw-genotype
# download), so the script fails immediately instead of wasting the download.
if ! command -v "${PLINK2}" >/dev/null 2>&1; then
  echo "ERROR: executable '${PLINK2}' not found."
  echo "  Make sure plink2 is installed in the AoU Workbench environment (e.g. conda install -c bioconda plink2,"
  echo "  or check the standard install path of this Workbench image). The Step 1 raw-genotype download"
  echo "  will not start until this is fixed."
  exit 1
fi

# ── Machine parameters (override with environment variables) ───────────────────
# e.g. THREADS=8 bash 11c_aou_genotype.sh
THREADS="${THREADS:-$(nproc)}"
MEMORY_MB="${MEMORY_MB:-16000}"

# ── QC thresholds (study parameters) ────────────────────────────────────────────
MAF_THRESH="${MAF_THRESH:-0.01}"
GENO_THRESH="${GENO_THRESH:-0.05}"    # SNP missing rate
MIND_THRESH="${MIND_THRESH:-0.05}"    # per-individual missingness
HWE_THRESH="${HWE_THRESH:-1e-6}"

# AoU array genotype path (named EUR, but it holds the whole cohort -- EUR filtering is
# done in Step 4 with --keep keep_samples.txt; the files are not pre-split by ancestry)
# Path confirmed for CDR v8:
#   gs://fc-aou-datasets-controlled/v8/microarray/plink/arrays(.bed/.bim/.fam)
# (found via $CDR_STORAGE_PATH/ -> microarray/ -> plink/; for another CDR version the
# version number may differ, so locate it the same way)
# This bucket is requester-pays, so Step 1 needs -u "$GOOGLE_PROJECT" (included below).
if [[ -z "${AOU_ARRAY_EUR_GCS:-}" ]]; then
  echo "ERROR: AOU_ARRAY_EUR_GCS is not set."
  echo "  Path confirmed for CDR v8 (for another CDR version, change only the version number):"
  echo '  AOU_ARRAY_EUR_GCS="gs://fc-aou-datasets-controlled/v8/microarray/plink/arrays" bash 11c_aou_genotype.sh'
  echo "  (otherwise locate it with: gsutil -u \$GOOGLE_PROJECT ls \$CDR_STORAGE_PATH/microarray/plink/)"
  exit 1
fi

# HapMap3+ SNP list (public data from Florian Privé/bigsnpr, figshare DOI
# 10.6084/m9.figshare.21305061; checked on download: 43,814,795
# bytes, 1,444,196 rows, columns chr/pos/a0/a1/rsid/af_UKBB/ld/block_id/pos_hg18/pos_hg38)
# Note: the host name must be "ndownloader.figshare.com" (the reverse form
# "figshare.com/ndownloader/..." is blocked by AWS WAF and returns an empty response)
HM3_MAP_URL="https://ndownloader.figshare.com/files/37802721"

LOG="${WORK_DIR}/11c_genotype_qc.log"
exec > >(tee -a "${LOG}") 2>&1
echo "=== [11c] AoU genotype QC start: $(date) ==="
echo "  THREADS=${THREADS}, MEMORY=${MEMORY_MB}MB"
echo "  QC: MAF≥${MAF_THRESH}, geno≤${GENO_THRESH}, mind≤${MIND_THRESH}, HWE≥${HWE_THRESH}"

# ── Step 1: download the array genotypes ────────────────────────────────────────
# The AoU array path (gs://fc-aou-datasets-controlled/v8/microarray/plink/arrays)
# is a requester-pays bucket; without -u (billing project) gsutil fails with
# "400 Bucket is a requester pays bucket".
if [[ ! -f "${GENO_DIR}/aou_eur.bed" ]]; then
  echo "[1/4] Downloading genotypes..."
  gsutil -u "${GOOGLE_PROJECT}" -m cp \
    "${AOU_ARRAY_EUR_GCS}.bed" \
    "${AOU_ARRAY_EUR_GCS}.bim" \
    "${AOU_ARRAY_EUR_GCS}.fam" \
    "${GENO_DIR}/"
  BASE="${GENO_DIR}/$(basename ${AOU_ARRAY_EUR_GCS})"
  for ext in bed bim fam; do
    [[ -f "${BASE}.${ext}" ]] && mv "${BASE}.${ext}" "${GENO_DIR}/aou_eur.${ext}"
  done
else
  echo "[1/4] Genotypes already present, skipping"
fi

# ── Step 2: build the HapMap3+ SNP list ─────────────────────────────────────────
if [[ ! -f "${REF_DIR}/hm3_plus.snplist" ]]; then
  echo "[2/4] Downloading and converting the HapMap3+ variant information..."
  MAP_HM3_RDS="${REF_DIR}/map_hm3_plus.rds"
  if [[ ! -f "${MAP_HM3_RDS}" ]]; then
    curl -sL -o "${MAP_HM3_RDS}" "${HM3_MAP_URL}"
  fi
  # the file is .rds (R serialisation), so convert it to a plain list for plink2 --extract
  Rscript -e "
    map <- readRDS('${MAP_HM3_RDS}')
    writeLines(as.character(map\$rsid), '${REF_DIR}/hm3_plus.snplist')
  "
  N_SNP=$(wc -l < "${REF_DIR}/hm3_plus.snplist")
  if [[ "${N_SNP}" -lt 1000000 ]]; then
    echo "ERROR: too few variants (${N_SNP}; 1,444,196 expected)."
    echo "  The ${MAP_HM3_RDS} download may be corrupted -- delete it and retry."
    exit 1
  fi
  echo "  SNP list: ${N_SNP}"
else
  echo "[2/4] HM3+ SNP list already present, skipping"
fi

# ── Step 2b: if .bim IDs are not rsIDs, assign rsIDs by position + alleles ─────
# On some Workbench deployments the v8 array .bim (gs://vwb-aou-datasets-controlled/v8/...) does
# not use rsIDs, so --extract returns 0 variants. rsIDs are matched by GRCh38 position
# (pos_hg38 in the map) + allele set (either orientation, either strand) into a new .bim;
# the original .bed/.fam are used unchanged. If one rsID matches several probes, only the first
# gets the rsID and the others keep their original ID (and are dropped by --extract).
BIM_USE="${GENO_DIR}/aou_eur.bim"
N_OVERLAP=$(awk 'NR==FNR{s[$1]=1; next} ($2 in s)' "${REF_DIR}/hm3_plus.snplist" "${GENO_DIR}/aou_eur.bim" | wc -l)
echo "  .bim ID ∩ HM3+ rsID: ${N_OVERLAP}"
if [[ "${N_OVERLAP}" -lt 100000 ]]; then
  echo "[2b] .bim IDs are not rsIDs -> assigning rsIDs from GRCh38 position + alleles"
  echo "  .bim example:"; head -3 "${GENO_DIR}/aou_eur.bim" | sed 's/^/    /'
  POSMAP="${REF_DIR}/hm3_plus_pos38.tsv"
  Rscript -e "
    m <- readRDS('${REF_DIR}/map_hm3_plus.rds')
    m <- m[!is.na(m\$pos_hg38), c('chr','pos_hg38','a0','a1','rsid')]
    write.table(m, '${POSMAP}', sep='\t', quote=FALSE, row.names=FALSE, col.names=FALSE)
  "
  BIM_USE="${GENO_DIR}/aou_eur_rsid.bim"
  awk -v OFS='\t' '
    function comp(a){ return a=="A"?"T":a=="T"?"A":a=="C"?"G":a=="G"?"C":a }
    NR==FNR { k=$1":"$2; m[k]=m[k] $3"/"$4"/"$5";"; next }
    {
      c=$1; sub(/^chr/,"",c); if(c=="X"||c=="Y"||c=="MT") { print; next }
      k=c":"$4; id=$2
      if (k in m) {
        n=split(m[k], recs, ";")
        for (i=1;i<n;i++) { split(recs[i], r, "/")
          if ( ($5==r[1]&&$6==r[2]) || ($5==r[2]&&$6==r[1]) ||
               (comp($5)==r[1]&&comp($6)==r[2]) || (comp($5)==r[2]&&comp($6)==r[1]) ) {
            if (!(r[3] in used)) { id=r[3]; used[r[3]]=1 }
            break } }
      }
      $2=id; print
    }' "${POSMAP}" "${GENO_DIR}/aou_eur.bim" > "${BIM_USE}"
  N_OVERLAP2=$(awk 'NR==FNR{s[$1]=1; next} ($2 in s)' "${REF_DIR}/hm3_plus.snplist" "${BIM_USE}" | wc -l)
  echo "  after reassignment, .bim ∩ HM3+: ${N_OVERLAP2}"
  if [[ "${N_OVERLAP2}" -lt 100000 ]]; then
    echo "ERROR: position-based matching also failed (${N_OVERLAP2}). Check the chromosome/coordinate format of the .bim."
    exit 1
  fi
fi

# ── Step 3: download the phenotype file + build the sample list ─────────────────
echo "[3/4] Loading the phenotype file..."
PHENO_LOCAL="${WORK_DIR}/phenotype_aou.tsv"
gsutil cp "${WORKSPACE_BUCKET}/prs/phenotype_aou.tsv" "${PHENO_LOCAL}"

# AoU FAM format: FID=0, IID=person_id
awk -F'\t' 'NR>1 {print 0, $1}' "${PHENO_LOCAL}" > "${WORK_DIR}/keep_samples.txt"
echo "  phenotype samples: $(wc -l < ${WORK_DIR}/keep_samples.txt)"
echo "  genotype samples: $(wc -l < ${GENO_DIR}/aou_eur.fam)"

# ── Step 4: genotype QC ─────────────────────────────────────────────────────────
if [[ ! -f "${QC_DIR}/aou_eur_qc.bed" ]]; then
  echo "[4/4] Running genotype QC..."
  ${PLINK2} \
    --bed "${GENO_DIR}/aou_eur.bed" --bim "${BIM_USE}" --fam "${GENO_DIR}/aou_eur.fam" \
    --keep "${WORK_DIR}/keep_samples.txt" \
    --extract "${REF_DIR}/hm3_plus.snplist" \
    --maf ${MAF_THRESH} \
    --geno ${GENO_THRESH} \
    --mind ${MIND_THRESH} \
    --hwe ${HWE_THRESH} midp \
    --make-bed \
    --out "${QC_DIR}/aou_eur_qc" \
    --threads ${THREADS} \
    --memory ${MEMORY_MB}
  echo "  after QC, SNPs: $(wc -l < ${QC_DIR}/aou_eur_qc.bim), samples: $(wc -l < ${QC_DIR}/aou_eur_qc.fam)"
else
  echo "[4/4] QC'd genotypes already present, skipping"
fi

# No PCA is computed here: all downstream scripts (11b/11e/11g/11h/11i) use the PCs
# from the official AoU ancestry_preds.tsv. Only 11d uses the QC'd .bed/.bim/.fam,
# for the PRS dosages.
#

# ── Bucket upload ───────────────────────────────────────────────────────────────
echo "Uploading to the bucket..."
gsutil -m cp \
  "${QC_DIR}/aou_eur_qc.bed" \
  "${QC_DIR}/aou_eur_qc.bim" \
  "${QC_DIR}/aou_eur_qc.fam" \
  "${WORKSPACE_BUCKET}/prs/"

echo ""
echo "=== [11c] done: $(date) ==="
echo "  SNP:   $(wc -l < ${QC_DIR}/aou_eur_qc.bim)"
echo "  samples: $(wc -l < ${QC_DIR}/aou_eur_qc.fam)"
echo "  log:     ${LOG}"
