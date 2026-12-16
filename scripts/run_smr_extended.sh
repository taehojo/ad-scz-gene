#!/bin/bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (SMR/HEIDI): SMR/HEIDI with Brain Cortex sQTL (and additional tissues)
# Manuscript: Sec 3.7; Table 4; Table S8; Figure 3C
# Run on: WSL2 / Linux
# Main outputs: results/smr_heidi/*_sQTL.smr
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
SMR=~/tools/smr/smr-1.4.1-linux-x86_64/smr
LDREF=/mnt/c/AD_Schizo/reference/1000G_EUR_Phase3_plink
OUTDIR=/mnt/c/AD_Schizo/results/smr_heidi
GWASDIR=/mnt/c/AD_Schizo/data/processed
SMRREF=/mnt/c/AD_Schizo/reference/smr

mkdir -p "$OUTDIR"

# ===== 1) sQTL Brain Cortex, all 4 loci x {AD,SCZ} =====
LOCI=(
  "16p11p12_TAOK2_INO80E 16 29494 30522"
  "17q21_GRN_UBTF 17 43191 44766"
  "2q12_ZAP70_TMEM131 2 97246 98247"
  "11q12_HSPA8_CLMP 11 122894 123895"
)

for TRAIT in AD SCZ; do
  for ENTRY in "${LOCI[@]}"; do
    read -r NAME CHR FROMKB TOKB <<< "$ENTRY"
    EQTL="$SMRREF/sQTL_Brain_Cortex_extract/sQTL_Brain_Cortex/sQTL_Brain_Cortex.query.chr$CHR"
    OUT="$OUTDIR/${TRAIT}_${NAME}_sQTL"
    echo "=== sQTL $TRAIT $NAME (chr$CHR) ==="
    "$SMR" --bfile "$LDREF/1000G.EUR.QC.$CHR" \
           --gwas-summary "$GWASDIR/${TRAIT}_smr.ma" \
           --beqtl-summary "$EQTL" \
           --probe-chr "$CHR" --from-probe-kb "$FROMKB" --to-probe-kb "$TOKB" \
           --out "$OUT" \
           --thread-num 8 \
           > "${OUT}.runlog" 2>&1
    ec=$?
    if [ -f "${OUT}.smr" ]; then
      echo "  -> $(wc -l < "${OUT}.smr") lines (exit=$ec)"
    else
      echo "  -> NO OUTPUT (exit=$ec), tail of log:"
      tail -8 "${OUT}.runlog"
    fi
  done
done

# ===== 2) Additional eQTL brain tissues, chr2 locus only x {AD,SCZ} =====
TISSUES=("Brain_Hippocampus" "Brain_Frontal_Cortex_BA9" "Brain_Anterior_cingulate_cortex_BA24")
CHR=2
FROMKB=97246
TOKB=98247
NAME="2q12_ZAP70_TMEM131"

for TRAIT in AD SCZ; do
  for TIS in "${TISSUES[@]}"; do
    EQTL="$SMRREF/${TIS}_extract/${TIS}/${TIS}"
    OUT="$OUTDIR/${TRAIT}_${NAME}_${TIS}"
    echo "=== $TIS $TRAIT $NAME (chr$CHR) ==="
    "$SMR" --bfile "$LDREF/1000G.EUR.QC.$CHR" \
           --gwas-summary "$GWASDIR/${TRAIT}_smr.ma" \
           --beqtl-summary "$EQTL" \
           --probe-chr "$CHR" --from-probe-kb "$FROMKB" --to-probe-kb "$TOKB" \
           --out "$OUT" \
           --thread-num 8 \
           > "${OUT}.runlog" 2>&1
    ec=$?
    if [ -f "${OUT}.smr" ]; then
      echo "  -> $(wc -l < "${OUT}.smr") lines (exit=$ec)"
    else
      echo "  -> NO OUTPUT (exit=$ec), tail of log:"
      tail -8 "${OUT}.runlog"
    fi
  done
done

echo "EXTENDED_SMR_ALL_DONE"
