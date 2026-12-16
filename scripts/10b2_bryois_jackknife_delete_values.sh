#!/usr/bin/env bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 10 (Cell-type heritability): R1: re-runs 15 cell types with --print-delete-vals for the paired jackknife (reproduces the logged commands)
# Manuscript: Table S11
# Run on: Local (Windows; Git Bash)
# Main outputs: results/sc_ldsc/bryois_lvl5_jackknife/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# 10b2_bryois_jackknife_delete_values.sh
# Re-runs the cell-type S-LDSC model (baselineLD v2.2 + one Bryois level-5 cell-type
# annotation) with --print-delete-vals for the 15 cell types that form the union of
# AD's and SCZ's top-8 hits, so that the 200 block-jackknife delete values of tau and
# h2 are stored. These are used by 10d_celltype_tau_star_difference.py for the paired
# jackknife test of the AD-SCZ difference (Table S11).
#
# Provenance: the original runs (2026-08-06) were launched as individual ldsc.py calls;
# this script reproduces them exactly. The command (options, inputs, output names) is
# taken verbatim from the "Call:" block of the 30 log files in
# results/sc_ldsc/bryois_lvl5_jackknife/*.log, all of which are identical except for
# the trait and the cell type.
#
# Prerequisites: 01 (munged sumstats), 10b_bryois_full_pipeline.py (level-5 LD scores in
#                reference/bryois_sc_ldsc/ldscores_lvl5/), 10c_filter_ldscores_hm3.py
# Output: results/sc_ldsc/bryois_lvl5_jackknife/{AD,SCZ}_<celltype>.{results,log,delete,part_delete}
set -euo pipefail

source /c/AD_Schizo/config.sh
export PYTHONIOENCODING=utf-8

OUT_DIR="${RESULTS_DIR}/sc_ldsc/bryois_lvl5_jackknife"
mkdir -p "${OUT_DIR}"
LDSC_PY="$(win "${LDSC_DIR}/ldsc.py")"

CELL_TYPES="CBPC HBGLU5 MGL1 MGL2 OBDOP1 OBINH4 TEGLU10 TEGLU11 TEGLU13 TEGLU18 TEGLU2 TEGLU20 TEGLU3 TEGLU4 TEINH11"

for trait in AD SCZ; do
  for ct in ${CELL_TYPES}; do
    out="${OUT_DIR}/${trait}_${ct}"
    if [[ -f "${out}.results" ]]; then
      echo "  ${trait} ${ct}: already exists, skipping"; continue
    fi
    echo "  ${trait} ${ct}: running"
    "${LDSC_PYTHON}" "${LDSC_PY}" \
      --out "$(win "${out}")" \
      --h2 "$(win "${DATA_PROCESSED}/${trait}_munged.sumstats.gz")" \
      --ref-ld-chr "$(win "${REF_DIR}/baselineLD."),$(win "${REF_DIR}/bryois_sc_ldsc/ldscores_lvl5/${ct}.")" \
      --w-ld-chr "$(win "${SLDSC_WEIGHTS_PREFIX}")" \
      --overlap-annot \
      --print-coefficients \
      --frqfile-chr "$(win "${SLDSC_FRQ_PREFIX}")" \
      --print-delete-vals
  done
done
echo "=== [10b2] done: $(date) ==="
