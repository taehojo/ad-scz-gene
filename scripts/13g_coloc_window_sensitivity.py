# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): Window-size sensitivity of the chr17q21.31 colocalization
# Manuscript: Sec 2.4, 3.5; Table S15
# Run on: Local (Windows; Python)
# Main outputs: results/coloc/coloc_17q21_window_sensitivity_FIXED.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Step 13g: Window-size sensitivity analysis for 17q21 coloc
Same coloc.abf method as 13a_colocalization.py, same center SNP as Step 06's
coloc.abf lead (rs382362, chr17:45,614,010 hg38 -- corrected 2026-06-17;
43,691,377 is rs382362's hg19 position, not hg38), varying window half-width
to characterize exactly where/how PP.H4 degrades into PP.H3 as the window widens.
"""
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coloc_common import (load_ad_bellenguez, load_scz_pgc3_hg38, merge_traits,
                          lead_summary, run_coloc)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")

ROOT = Path("C:/AD_Schizo")
RAW = ROOT / "data" / "raw"
RESULTS = ROOT / "results" / "coloc"
RESULTS.mkdir(parents=True, exist_ok=True)
RAW_AD = RAW / "bellenguez2022_AD.tsv.gz"
RAW_SCZ = RAW / "pgc3_SCZ.tsv.gz"
CHAIN = ROOT / "reference" / "liftover" / "hg19ToHg38.over.chain.gz"

# Bayes factors, posterior probabilities (p1 = p2 = 1e-4, p12 = 1e-5), the variant key and
# the readers come from coloc_common.py (R1 correction 2026-12-15: allele-order-independent
# merge; the same PP.H3 expression as 13a; numeric P values for the lead variants).
CHROM = 17
# rs382362's hg19 BP (from coloc_H4_candidates.tsv, derived from the hg19 1000G bim
# used for clumping) is 43,691,377. This script operates in hg38 (AD GWAS native
# build), so the correct center is the hg38 liftover of that position: 45,614,010
# (verified via reference/liftover/hg19ToHg38.over.chain.gz). Using the raw hg19
# number here would silently center the sweep ~1.9Mb away from the true region.
CENTER_BP = 45_614_010  # rs382362 hg38 (Step 06 coloc.abf lead SNP for 17q21; corrected 2026-06-17, was hg19-as-hg38 bug)
HALF_WIDTHS_KB = [250, 500, 750, 1000, 1250, 1500]  # -> total window 500kb .. 3Mb
MAX_HALF_WIDTH_BP = max(HALF_WIDTHS_KB) * 1000


def main():
    lo_bound = CENTER_BP - MAX_HALF_WIDTH_BP
    hi_bound = CENTER_BP + MAX_HALF_WIDTH_BP
    logging.info(f"Loading full superset window chr{CHROM}:{lo_bound:,}-{hi_bound:,} once...")
    ad_full = load_ad_bellenguez(RAW_AD, CHROM, lo_bound, hi_bound)
    scz_full = load_scz_pgc3_hg38(RAW_SCZ, CHAIN, CHROM, lo_bound, hi_bound)
    logging.info(f"AD {len(ad_full)} rows, SCZ {len(scz_full)} rows loaded")

    results = []
    for hw_kb in HALF_WIDTHS_KB:
        hw = hw_kb * 1000
        start, end = CENTER_BP - hw, CENTER_BP + hw
        ad_df = ad_full[(ad_full["POS"] >= start) & (ad_full["POS"] <= end)]
        scz_df = scz_full[(scz_full["POS"] >= start) & (scz_full["POS"] <= end)]
        merged = merge_traits(ad_df, scz_df)
        n_snps = len(merged)
        if n_snps < 5:
            logging.warning(f"window +/-{hw_kb}kb: only {n_snps} shared SNPs, skipping")
            continue
        pp = run_coloc(merged)
        lead = lead_summary(merged)
        row = {
            "half_width_kb": hw_kb,
            "window_bp": f"{start:,}-{end:,}",
            "n_snps": n_snps,
            "lead_AD": lead["lead_AD"],
            "lead_SCZ": lead["lead_SCZ"],
            "lead_dist_kb": lead["lead_dist_kb"],
            "min_P_AD": lead["min_P_AD"],
            "min_P_SCZ": lead["min_P_SCZ"],
        }
        row.update(pp)
        results.append(row)
        logging.info(f"+/-{hw_kb}kb ({n_snps} SNPs): PP.H4={pp['PP.H4']:.3f} PP.H3={pp['PP.H3']:.3f} "
                     f"lead_dist={row['lead_dist_kb']:.0f}kb")

    out = pd.DataFrame(results)
    # 2026-06-22: write directly to the FIXED name -- the center-bp bug here
    # was already corrected, so a future rerun should not recreate a
    # plain-named file that could be confused with the old buggy one
    # (renamed to coloc_17q21_window_sensitivity_OLD_wronghg19center.tsv).
    out.to_csv(RESULTS / "coloc_17q21_window_sensitivity_FIXED.tsv", sep="\t", index=False)
    print("\n" + "=" * 90)
    print(f"17q21 COLOC WINDOW-SIZE SENSITIVITY (center=rs382362, chr17:{CENTER_BP:,} hg38)")
    print("=" * 90)
    print(out[["half_width_kb", "n_snps", "lead_dist_kb", "PP.H4", "PP.H3", "PP.H1", "PP.H2"]].to_string(index=False))


if __name__ == "__main__":
    main()
