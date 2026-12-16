#!/bin/bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (SMR/HEIDI): SMR/HEIDI with GTEx v8 Brain Cortex eQTL at four of the five colocalization loci (chr16p11.2, chr17q21.31, chr2:97 Mb, chr11:123 Mb; not ACE)
# Manuscript: Sec 2.6, 3.7; Table 4; Table S8
# Run on: WSL2 / Linux
# Main outputs: results/smr_heidi/*.smr
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
set -e

SMR=~/tools/smr/smr-1.4.1-linux-x86_64/smr
LDREF=/mnt/c/AD_Schizo/reference/1000G_EUR_Phase3_plink
EQTL=/mnt/c/AD_Schizo/reference/smr/Brain_Cortex/Brain_Cortex
OUTDIR=/mnt/c/AD_Schizo/results/smr_heidi
GWASDIR=/mnt/c/AD_Schizo/data/processed

mkdir -p "$OUTDIR"

# locus name, chr, from_kb, to_kb
LOCI=(
  "16p11p12_TAOK2_INO80E 16 29494 30522"
  "17q21_GRN_UBTF 17 43191 44766"
  "2q12_ZAP70_TMEM131 2 97246 98247"
  "11q12_HSPA8_CLMP 11 122894 123895"
)

for TRAIT in AD SCZ; do
  for ENTRY in "${LOCI[@]}"; do
    read -r NAME CHR FROMKB TOKB <<< "$ENTRY"
    OUT="$OUTDIR/${TRAIT}_${NAME}"
    echo "=== $TRAIT $NAME (chr$CHR ${FROMKB}-${TOKB}kb) ==="
    "$SMR" --bfile "$LDREF/1000G.EUR.QC.$CHR" \
           --gwas-summary "$GWASDIR/${TRAIT}_smr.ma" \
           --beqtl-summary "$EQTL" \
           --probe-chr "$CHR" --from-probe-kb "$FROMKB" --to-probe-kb "$TOKB" \
           --out "$OUT" \
           --thread-num 8 \
           > "${OUT}.runlog" 2>&1 || echo "  [exit code $?]"
    if [ -f "${OUT}.smr" ]; then
      echo "  -> $(wc -l < "${OUT}.smr") lines in ${OUT}.smr"
    else
      echo "  -> NO OUTPUT, see ${OUT}.runlog"
      tail -15 "${OUT}.runlog"
    fi
  done
done

echo "ALL DONE"
