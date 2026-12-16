#!/bin/bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (SMR/HEIDI): Builds SMR-format (.ma) GWAS files with allele frequencies
# Manuscript: Sec 2.6
# Run on: WSL2 / Linux
# Main outputs: data/processed/{AD,SCZ}_smr.ma
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
set -e

RAW_AD=/mnt/c/AD_Schizo/data/raw/bellenguez2022_AD.tsv.gz
PREP_AD=/mnt/c/AD_Schizo/data/processed/AD_prep.tsv.gz
OUT_AD=/mnt/c/AD_Schizo/data/processed/AD_smr.ma

RAW_SCZ=/mnt/c/AD_Schizo/data/raw/pgc3_SCZ.tsv.gz
PREP_SCZ=/mnt/c/AD_Schizo/data/processed/SCZ_prep.tsv.gz
OUT_SCZ=/mnt/c/AD_Schizo/data/processed/SCZ_smr.ma

echo "[AD] extracting freq from raw..."
zcat "$RAW_AD" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) col[$i]=i; next} {print $(col["variant_id"])"\t"$(col["effect_allele_frequency"])}' > /tmp/ad_freq.tsv
echo "[AD] freq rows: $(wc -l < /tmp/ad_freq.tsv)"

echo "[AD] joining with prep file..."
awk -F'\t' 'NR==FNR{freq[$1]=$2; next} FNR==1{print "SNP\tA1\tA2\tfreq\tb\tse\tp\tN"; next} ($1 in freq){print $1"\t"$2"\t"$3"\t"freq[$1]"\t"$4"\t"$5"\t"$6"\t"$7}' /tmp/ad_freq.tsv <(zcat "$PREP_AD") > "$OUT_AD"
echo "[AD] output rows: $(wc -l < "$OUT_AD")"

echo "[SCZ] extracting freq from raw..."
zcat "$RAW_SCZ" | grep -v '^##' | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) col[$i]=i; next} {ncas=$(col["NCAS"]); ncon=$(col["NCON"]); fcas=$(col["FCAS"]); fcon=$(col["FCON"]); n=ncas+ncon; freq=(n>0)?(fcas*ncas+fcon*ncon)/n:"NA"; print $(col["ID"])"\t"freq}' > /tmp/scz_freq.tsv
echo "[SCZ] freq rows: $(wc -l < /tmp/scz_freq.tsv)"

echo "[SCZ] joining with prep file..."
awk -F'\t' 'NR==FNR{freq[$1]=$2; next} FNR==1{print "SNP\tA1\tA2\tfreq\tb\tse\tp\tN"; next} ($1 in freq){print $1"\t"$2"\t"$3"\t"freq[$1]"\t"$4"\t"$5"\t"$6"\t"$7}' /tmp/scz_freq.tsv <(zcat "$PREP_SCZ") > "$OUT_SCZ"
echo "[SCZ] output rows: $(wc -l < "$OUT_SCZ")"

echo "DONE"
