# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): chr17q21.31 colocalization with the Wightman 2021 AD GWAS
# Manuscript: Sec 2.13
# Run on: Local (Windows; Python)
# Main outputs: results/coloc/coloc_wightman_sensitivity_17q21.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
13h_coloc_wightman_sensitivity.py

Independent-AD-GWAS sensitivity: re-run colocalization at the headline
chr17q21.31 locus using Wightman et al. 2021 (excl. UKB + 23andMe) as an
independent AD GWAS, instead of Bellenguez 2022 -- reuses this study's
existing SCZ data (Trubetskoy 2022, PGC3) unchanged.

Simplification vs. 13a_colocalization.py: Wightman's release and PGC3 SCZ are
BOTH natively GRCh37/hg19, so no liftover is needed here (13a's own liftover
step exists only because Bellenguez is hg38 and had to be matched against
hg19 SCZ) -- match directly on hg19 chr:pos:alleles.

Windows (R1, 2026-12-15). The first row of the output is the gene-centered window of
13a, as before. Two rows were added: the lead-SNP-centered windows of the genome-wide
scan (script 06; +-500 kb around the two chr17q21.31 lead SNPs of Table 2), read from
results/susie_coloc/coloc_H4_candidates.tsv in GRCh37 positions. The primary result
(PP.H4=0.89-0.93) was obtained in these two windows, so they are the windows on which
this check can be compared with it. The gene-centered window also contains GRN.
"""
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coloc_common import (load_ad_wightman_hg19, load_scz_pgc3_hg19, merge_traits,
                          lead_summary, run_coloc)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")

ROOT = Path("C:/AD_Schizo")
RESULTS = ROOT / "results" / "coloc"
RESULTS.mkdir(parents=True, exist_ok=True)
RAW_AD_WIGHTMAN = ROOT / "data" / "raw" / "wightman2021" / "PGCALZ2_ExcludingUKB_23andMe.txt.gz"
RAW_SCZ = ROOT / "data" / "raw" / "pgc3_SCZ.tsv.gz"

# Bayes factors, posterior probabilities (p1 = p2 = 1e-4, p12 = 1e-5), the variant key and
# the readers come from coloc_common.py (R1 correction 2026-12-15: allele-order-independent
# merge; numeric P values for the lead variants).

# 17q21.31 locus, hg38 boundaries used by the canonical coloc script
# (13a_colocalization.py's own KNOWN_LOCI: chr17:43,500,000-46,000,000 hg38).
# Lifted once to hg19 below via pyliftover for this hg19-native comparison.
CHROM = "17"
START_HG38, END_HG38 = 43_500_000, 46_000_000


def get_hg19_window():
    from pyliftover import LiftOver
    chain = ROOT / "reference" / "liftover" / "hg38ToHg19.over.chain.gz"
    if not chain.exists():
        # fall back to inverting the hg19->hg38 chain's own direction isn't
        # possible without a proper reverse chain; try the expected filename
        # variants this project may have downloaded previously.
        alt = ROOT / "reference" / "liftover" / "hg19ToHg38.over.chain.gz"
        raise FileNotFoundError(
            f"{chain} not found (only found {alt if alt.exists() else 'neither chain'}); "
            "need hg38->hg19 chain to convert the locus window boundaries."
        )
    lo = LiftOver(str(chain))
    r_start = lo.convert_coordinate(f"chr{CHROM}", START_HG38 - 1)
    r_end = lo.convert_coordinate(f"chr{CHROM}", END_HG38 - 1)
    if not r_start or not r_end:
        raise RuntimeError("liftover of locus boundaries failed")
    return r_start[0][1] + 1, r_end[0][1] + 1


def lead_snp_windows(region_start_hg19, region_end_hg19):
    """The chr17q21.31 lead-SNP-centered windows of the genome-wide scan (script 06), GRCh37:
    the windows of the chr17 candidate lead SNPs that overlap the gene-centered window. Other
    chr17 candidates (the ACE lead SNP rs4292 at chr17q23) are not part of this check."""
    cand = pd.read_csv(ROOT / "results" / "susie_coloc" / "coloc_H4_candidates.tsv", sep="\t")
    cand = cand[(cand["chr"].astype(str) == CHROM)
                & (cand["locus_start"] <= region_end_hg19) & (cand["locus_stop"] >= region_start_hg19)]
    cand = cand.sort_values("locus_start")
    return [(f"17q21_leadSNP_{r.lead_snp}_wightman", int(r.locus_start), int(r.locus_stop))
            for r in cand.itertuples()]


def coloc_window(name, start_hg19, end_hg19):
    logging.info("%s: chr%s:%s-%s (hg19)", name, CHROM, f"{start_hg19:,}", f"{end_hg19:,}")
    ad_df = load_ad_wightman_hg19(RAW_AD_WIGHTMAN, CHROM, start_hg19, end_hg19)
    logging.info("  Wightman AD: %d SNPs in window", len(ad_df))
    scz_df = load_scz_pgc3_hg19(RAW_SCZ, CHROM, start_hg19, end_hg19)
    logging.info("  PGC3 SCZ: %d SNPs in window", len(scz_df))
    merged = merge_traits(ad_df, scz_df)
    logging.info("  Shared SNPs after merge: %d", len(merged))
    if len(merged) < 5:
        logging.error("Too few shared SNPs -- window skipped")
        return None
    pp = run_coloc(merged)
    lead = lead_summary(merged)
    row = {
        "locus": name, "chr": CHROM,
        "start_hg19": start_hg19, "end_hg19": end_hg19,
        "n_snps": len(merged),
        "lead_AD": lead["lead_AD"], "lead_SCZ": lead["lead_SCZ"],
        "min_P_AD": lead["min_P_AD"], "min_P_SCZ": lead["min_P_SCZ"],
    }
    row.update(pp)
    return row


def main():
    logging.info("Getting hg19 window for 17q21.31 (lifted from hg38 %s-%s)...", f"{START_HG38:,}", f"{END_HG38:,}")
    start_hg19, end_hg19 = get_hg19_window()
    windows = [("17q21_MAPT_wightman_sensitivity", start_hg19, end_hg19)] + lead_snp_windows(start_hg19, end_hg19)
    rows = [r for r in (coloc_window(*w) for w in windows) if r is not None]
    if not rows:
        return

    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "coloc_wightman_sensitivity_17q21.tsv", sep="\t", index=False)
    print("\n" + "=" * 70)
    print("COLOCALIZATION (Wightman 2021 AD, excl. UKB+23andMe) at 17q21.31")
    print("=" * 70)
    for row in rows:
        for k, v in row.items():
            print(f"  {k}: {v}")
        print()
    print(f"Saved: {RESULTS / 'coloc_wightman_sensitivity_17q21.tsv'}")
    print("\nCompare against the Bellenguez-based results: gene-centered window in "
          "results/coloc/coloc_results_CANONICAL.tsv; lead-SNP-centered windows in "
          "results/susie_coloc/coloc_H4_candidates.tsv (rs2532240, rs382362; PP.H4=0.89-0.93).")


if __name__ == "__main__":
    main()
