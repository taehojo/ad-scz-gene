#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 10 (Cell-type heritability): Restricts the cell-type LD scores to HapMap3 SNPs (run between the LD-score and h2 steps of 10b)
# Manuscript: -
# Run on: Local (Windows; Python)
# Main outputs: reference/bryois_sc_ldsc/ldscores_lvl5/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Post-process Bryois cell-type LD score files: filter to HapMap3 SNPs only.

The ldsc --l2 step was run without --print-snps, producing ldscore.gz files
with all 779K 1000G SNPs. The baseline LD scores only have ~98K HapMap3 SNPs.
ldscore_fromlist() requires identical SNP sets to concatenate, so we must
filter all cell-type ldscore.gz files to HapMap3 SNPs.

M and M_5_50 files are left unchanged: they count over the full reference panel,
which is the correct denominator for enrichment calculations.
"""

import sys
import gzip
import logging
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd

PROJECT    = Path("C:/AD_Schizo")
REF        = PROJECT / "reference"
HM3_SNPS   = REF / "w_hm3.snplist"
LDSCORE_DIR = REF / "bryois_sc_ldsc" / "ldscores_lvl5"
CT_LIST    = REF / "bryois_sc_ldsc" / "cell_type_list_lvl5.txt"
NJOBS      = 8  # IO-bound, safe to parallelize more

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    handlers=[logging.StreamHandler(sys.stdout)],
)


def load_hm3():
    df = pd.read_csv(str(HM3_SNPS), sep="\t")
    return set(df["SNP"].tolist())


def filter_ct(ct, hm3):
    filtered = 0
    already_done = 0
    for chrom in range(1, 23):
        ld_f = LDSCORE_DIR / f"{ct}.{chrom}.l2.ldscore.gz"
        if not ld_f.exists():
            continue

        # Read
        try:
            df = pd.read_csv(str(ld_f), sep="\t", compression="gzip")
        except Exception as e:
            logging.warning(f"  {ct} chr{chrom}: read error: {e}")
            continue

        if len(df) <= 99000:
            # Already filtered (baseline has ~98K SNPs per chr)
            already_done += 1
            continue

        # Filter to HapMap3
        df_hm3 = df[df["SNP"].isin(hm3)].reset_index(drop=True)

        # Overwrite
        try:
            df_hm3.to_csv(str(ld_f), sep="\t", index=False, compression="gzip")
            filtered += 1
        except Exception as e:
            logging.warning(f"  {ct} chr{chrom}: write error: {e}")
            continue

    return ct, filtered, already_done


def main():
    t0 = time.time()

    # Load cell type list
    cts = [l.strip() for l in CT_LIST.read_text().splitlines() if l.strip()]
    logging.info(f"Cell types to process: {len(cts)}")

    # Load HapMap3 SNP set
    logging.info("Loading HapMap3 SNP list...")
    hm3 = load_hm3()
    logging.info(f"  {len(hm3):,} HapMap3 SNPs")

    # Process all cell types in parallel (IO-bound)
    total_filtered = 0
    done = 0
    with ThreadPoolExecutor(max_workers=NJOBS) as pool:
        futures = {pool.submit(filter_ct, ct, hm3): ct for ct in cts}
        for fut in as_completed(futures):
            ct, n_filtered, n_done = fut.result()
            total_filtered += n_filtered
            done += 1
            if done % 20 == 0 or done == len(cts):
                elapsed = time.time() - t0
                logging.info(f"  [{done}/{len(cts)}] {ct}: {n_filtered} chr filtered, {n_done} already done  ({elapsed:.0f}s)")

    elapsed = time.time() - t0
    logging.info(f"Done. {total_filtered} files filtered across {len(cts)} cell types in {elapsed:.0f}s")


if __name__ == "__main__":
    main()
