#!/bin/bash
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 13 (Polygenic overlap (MiXeR)): MiXeR univariate and bivariate fits, 20 replicates with the official reference
# Manuscript: Sec 2.7, 3.8; Table S9; Figure S1
# Run on: WSL2 / Linux (Docker)
# Main outputs: results/mixer/replicates/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
# mixer_20replicate_official_ref.sh
# Runs the full MiXeR fit1/fit2/test1/test2 pipeline 20 times with different seeds,
# using the OFFICIAL comorment/mixer reference data (not the locally-computed LD),
# to address both the "single-replicate" and "non-standard LD reference" caveats
# in the manuscript (§3.8/§4 Limitations) at once.
#
# Designed to run fully detached (launched via `setsid ... </dev/null &`) so it
# survives the launching shell/session ending.

set -u
ROOT=/mnt/c/AD_Schizo
IMG=ghcr.io/precimed/gsa-mixer:2.2.1
MIXER_PY="docker run --rm -v ${ROOT}:/home -w /home ${IMG} python /tools/mixer/precimed/mixer.py"

REF=/home/reference/mixer_official/1000G_EUR_Phase3_plink/1000G.EUR.QC
OUTDIR_HOST=${ROOT}/results/mixer/replicates
OUTDIR=/home/results/mixer/replicates
mkdir -p "${OUTDIR_HOST}"
STATUS="${OUTDIR_HOST}/STATUS.txt"

echo "20-replicate MiXeR run (official reference) started: $(date)" > "${STATUS}"

for i in $(seq 1 20); do
  SEED=$((1000 + i))
  echo "=== Replicate ${i}/20 (seed=${SEED}) started: $(date) ===" | tee -a "${STATUS}"

  REP_PRUNE=${REF}.prune_rep${i}
  $MIXER_PY snps --bim-file ${REF}.@.bim --ld-file ${REF}.@.run4.ld \
    --chr2use 1-22 --r2 0.6 --maf 0.05 --subset 2000000 \
    --out ${REP_PRUNE} --seed ${SEED} \
    > "${OUTDIR_HOST}/rep${i}_snps.runlog" 2>&1

  COMMON="--chr2use 1-22 --seed ${SEED} --ld-file ${REF}.@.run4.ld --bim-file ${REF}.@.bim --extract ${REP_PRUNE}"

  $MIXER_PY fit1 ${COMMON} --trait1-file /home/data/processed/AD_munged.sumstats.gz --out ${OUTDIR}/AD.fit_rep${i} \
    > "${OUTDIR_HOST}/rep${i}_AD_fit1.runlog" 2>&1

  $MIXER_PY fit1 ${COMMON} --trait1-file /home/data/processed/SCZ_munged.sumstats.gz --out ${OUTDIR}/SCZ.fit_rep${i} \
    > "${OUTDIR_HOST}/rep${i}_SCZ_fit1.runlog" 2>&1

  $MIXER_PY fit2 ${COMMON} --trait1-file /home/data/processed/AD_munged.sumstats.gz --trait2-file /home/data/processed/SCZ_munged.sumstats.gz \
    --trait1-params-file ${OUTDIR}/AD.fit_rep${i}.json --trait2-params-file ${OUTDIR}/SCZ.fit_rep${i}.json --out ${OUTDIR}/AD_vs_SCZ.fit_rep${i} \
    > "${OUTDIR_HOST}/rep${i}_fit2.runlog" 2>&1

  $MIXER_PY test1 ${COMMON} --trait1-file /home/data/processed/AD_munged.sumstats.gz --load-params-file ${OUTDIR}/AD.fit_rep${i}.json --out ${OUTDIR}/AD.test_rep${i} \
    > "${OUTDIR_HOST}/rep${i}_AD_test1.runlog" 2>&1

  $MIXER_PY test1 ${COMMON} --trait1-file /home/data/processed/SCZ_munged.sumstats.gz --load-params-file ${OUTDIR}/SCZ.fit_rep${i}.json --out ${OUTDIR}/SCZ.test_rep${i} \
    > "${OUTDIR_HOST}/rep${i}_SCZ_test1.runlog" 2>&1

  $MIXER_PY test2 ${COMMON} --trait1-file /home/data/processed/AD_munged.sumstats.gz --trait2-file /home/data/processed/SCZ_munged.sumstats.gz \
    --load-params-file ${OUTDIR}/AD_vs_SCZ.fit_rep${i}.json --out ${OUTDIR}/AD_vs_SCZ.test_rep${i} \
    > "${OUTDIR_HOST}/rep${i}_test2.runlog" 2>&1

  echo "=== Replicate ${i}/20 (seed=${SEED}) completed: $(date) ===" | tee -a "${STATUS}"
done

echo "ALL 20 REPLICATES DONE: $(date)" | tee -a "${STATUS}"
