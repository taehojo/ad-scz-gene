# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): Window-size sensitivity of the chr17q21.31 colocalization
# Manuscript: Sec 2.4, 3.5; Table S15
# Run on: Local (Windows; Python)
# Main outputs: results/coloc/coloc_17q21_window_sensitivity_FIXED.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Step 13g: window-size sensitivity of the colocalization at chr17q21.31
Same coloc.abf calculation as in 13a_colocalization.py. The windows are centered on rs382362, the
AD lead SNP at MAPT-KANSL1 (06_susie_coloc.R; GRCh38 chr17:45,614,010, GRCh37 chr17:43,691,377).
Their half-width goes from 250 kb to 1.5 Mb, to show how PP.H4 and PP.H3 change as the window
widens.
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
# The AD GWAS is in GRCh38, so the windows are centered on the GRCh38 position of rs382362
# (GRCh37 43,691,377, lifted over with hg19ToHg38.over.chain.gz).
CENTER_BP = 45_614_010  # rs382362, GRCh38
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
    out.to_csv(RESULTS / "coloc_17q21_window_sensitivity_FIXED.tsv", sep="\t", index=False)
    print("\n" + "=" * 90)
    print(f"17q21 COLOC WINDOW-SIZE SENSITIVITY (center=rs382362, chr17:{CENTER_BP:,} hg38)")
    print("=" * 90)
    print(out[["half_width_kb", "n_snps", "lead_dist_kb", "PP.H4", "PP.H3", "PP.H1", "PP.H2"]].to_string(index=False))


if __name__ == "__main__":
    main()
