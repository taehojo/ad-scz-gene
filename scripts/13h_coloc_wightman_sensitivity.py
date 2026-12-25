# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): colocalization with the Wightman 2021 AD GWAS at the loci of Table 2
# Manuscript: Sec 2.12, 3.5; Table 2, Table S15
# Run on: Local (Windows; Python)
# Main outputs: results/coloc/coloc_wightman_sensitivity_17q21.tsv, results/coloc/coloc_wightman_table2_loci.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
13h_coloc_wightman_sensitivity.py

Sensitivity to the AD GWAS: re-run colocalization at every locus of Table 2 using
Wightman et al. 2021 (excl. UKB + 23andMe), a partially independent AD GWAS, instead of
Bellenguez 2022 -- reuses this study's existing SCZ data (Trubetskoy 2022, PGC3) unchanged.

Simplification vs. 13a_colocalization.py: Wightman's release and PGC3 SCZ are
BOTH natively GRCh37/hg19, so no liftover is needed here (13a's own liftover
step exists only because Bellenguez is hg38 and had to be matched against
hg19 SCZ) -- match directly on hg19 chr:pos:alleles.

Windows (R1, 2026-12-15; gene-centered window corrected 2026-12-22, see 13a). The first
row of the output is the gene-centered window of 13a. The next rows are the lead-SNP-centered
windows of the genome-wide scan (script 06; +-500 kb around the chr17q21.31 lead SNPs of
Table 2), read from results/susie_coloc/coloc_H4_candidates.tsv in GRCh37 positions. The
primary result (PP.H4=0.88-0.93) was obtained in these windows, so they are the windows on
which this check can be compared with it.

All loci of Table 2 (R1, 2026-12-24). The check was first run at chr17q21.31 only. It now
covers the +-500 kb window of every lead SNP with PP.H4 > 0.5 in the genome-wide scan
(coloc_H4_candidates.tsv), with the same reading, merge and formula, and also gives PP.H4 at
p12 = 1e-6 and 5e-5 (output coloc_wightman_table2_loci.tsv). The chr17q21.31 rows are written
to coloc_wightman_sensitivity_17q21.tsv as before.

Variants in near-complete LD (R1, 2026-12-24). In this GWAS the AD signal at chr17q21.31 is
spread almost evenly over more than 1,000 variants of the inversion. The prior of H3 counts
every pair of variants and the prior of H4 every variant, so with n equally supported variants
PP.H4 / PP.H3 = p12 / (p1 * p2 * (n - 1)) = 1000 / (n - 1), also when the signal is shared.
Two additions show how much this matters here:
  * column PP.H4_AD_with_itself: PP.H4 when the AD signal is compared with itself, that is,
    with a signal that is shared by definition;
  * row 17q21_inversion_HapMap3_wightman: the 285 HapMap3 variants of the inversion window
    (43.5-44.95 Mb) that script 13k used with the primary AD GWAS.
"""
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coloc_common import (load_ad_wightman_hg19, load_scz_pgc3_hg19, merge_traits,
                          lead_summary, run_coloc, coloc_abf_log, log_abf)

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
# (13a_colocalization.py's own KNOWN_LOCI: chr17:44,810,000-47,310,000 hg38, 2.5 Mb centered
# on MAPT-KANSL1).
# Lifted once to hg19 below via pyliftover for this hg19-native comparison.
CHROM = "17"
START_HG38, END_HG38 = 44_810_000, 47_310_000
# inversion window of 13k_mapt_region_diagnostics.R (GRCh37)
INV_START_HG19, INV_END_HG19 = 43_500_000, 44_950_000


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


def read_candidates():
    """The lead SNPs with PP.H4 > 0.5 in the genome-wide scan (script 06) and their +-500 kb
    windows in GRCh37 (Table 2)."""
    cand = pd.read_csv(ROOT / "results" / "susie_coloc" / "coloc_H4_candidates.tsv", sep="\t")
    cand["chr"] = cand["chr"].astype(str)
    return cand.sort_values(["chr", "locus_start"], key=lambda c: c.astype(int))


def hapmap3_variants(start_hg19, end_hg19):
    """rsIDs of the HapMap3 variants of the inversion window used by 13k (both traits)."""
    d = pd.read_csv(ROOT / "results" / "mapt_r1" / "E_conditional_hm3.tsv", sep="\t", usecols=["rsid", "pos"])
    return set(d.loc[d["pos"].between(start_hg19, end_hg19), "rsid"])


def lead_snp_windows(cand, region_start_hg19, region_end_hg19):
    """The chr17q21.31 lead-SNP-centered windows among the candidates: the windows on chr17 that
    overlap the gene-centered window. The ACE lead SNP rs4292 (chr17q23) is not one of them."""
    cand = cand[(cand["chr"] == CHROM)
                & (cand["locus_start"] <= region_end_hg19) & (cand["locus_stop"] >= region_start_hg19)]
    return [(f"17q21_leadSNP_{r.lead_snp}_wightman", int(r.locus_start), int(r.locus_stop))
            for r in cand.itertuples()]


_loaded = {}


def load_region(chrom, start, end):
    """Both GWAS for one region; each region is read once."""
    key = (chrom, start, end)
    if key not in _loaded:
        _loaded[key] = (load_ad_wightman_hg19(RAW_AD_WIGHTMAN, chrom, start, end),
                        load_scz_pgc3_hg19(RAW_SCZ, chrom, start, end))
    return _loaded[key]


def merged_window(name, chrom, start_hg19, end_hg19, region):
    """Shared variants of the two GWAS in one window. `region` is a (start, end) that holds the
    window; the files are read for the region, so windows of one chromosome share one reading."""
    logging.info("%s: chr%s:%s-%s (hg19)", name, chrom, f"{start_hg19:,}", f"{end_hg19:,}")
    ad_df, scz_df = (d[d["POS"].between(start_hg19, end_hg19)] for d in load_region(chrom, *region))
    logging.info("  Wightman AD: %d SNPs in window", len(ad_df))
    logging.info("  PGC3 SCZ: %d SNPs in window", len(scz_df))
    merged = merge_traits(ad_df, scz_df)
    logging.info("  Shared SNPs after merge: %d", len(merged))
    return merged


def log_bf(merged, trait):
    return log_abf(merged[f"BETA_{trait}"].values, merged[f"SE_{trait}"].values)


def coloc_window(name, start_hg19, end_hg19, region, chrom=CHROM, rsids=None):
    merged = merged_window(name, chrom, start_hg19, end_hg19, region)
    if rsids is not None:
        merged = merged[merged["rsid"].isin(rsids)].reset_index(drop=True)
        logging.info("  %d of the %d variants of the list are shared", len(merged), len(rsids))
    if len(merged) < 5:
        logging.error("Too few shared SNPs -- window skipped")
        return None
    pp = run_coloc(merged)
    lead = lead_summary(merged)
    row = {
        "locus": name, "chr": chrom,
        "start_hg19": start_hg19, "end_hg19": end_hg19,
        "n_snps": len(merged),
        "lead_AD": lead["lead_AD"], "lead_SCZ": lead["lead_SCZ"],
        "min_P_AD": lead["min_P_AD"], "min_P_SCZ": lead["min_P_SCZ"],
    }
    row.update(pp)
    row["PP.H4_AD_with_itself"] = coloc_abf_log(log_bf(merged, "ad"), log_bf(merged, "ad"))["PP.H4"]
    return row


def table2_rows(cand, regions):
    """The check at every lead SNP of Table 2, next to the primary result (Bellenguez AD GWAS)."""
    rows = []
    for r in cand.itertuples():
        start, end = int(r.locus_start), int(r.locus_stop)
        row = coloc_window(r.lead_snp, start, end, regions[r.chr], r.chr)
        if row is None:
            continue
        row = {("lead_snp" if k == "locus" else k): v for k, v in row.items()}
        merged = merged_window(r.lead_snp, r.chr, start, end, regions[r.chr])
        for p12 in (1e-6, 5e-5):
            row[f"PP.H4_p12_{p12:.0e}"] = coloc_abf_log(log_bf(merged, "ad"), log_bf(merged, "scz"), p12=p12)["PP.H4"]
        row["PP.H4_primary"] = r.H4
        row["PP.H4_AD_with_itself"] = row.pop("PP.H4_AD_with_itself")      # last column
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    logging.info("Getting hg19 window for 17q21.31 (lifted from hg38 %s-%s)...", f"{START_HG38:,}", f"{END_HG38:,}")
    start_hg19, end_hg19 = get_hg19_window()
    cand = read_candidates()
    # one region per chromosome that holds all windows of that chromosome
    regions = {c: (int(g["locus_start"].min()), int(g["locus_stop"].max())) for c, g in cand.groupby("chr")}
    lo, hi = regions.get(CHROM, (start_hg19, end_hg19))
    regions[CHROM] = (min(lo, start_hg19), max(hi, end_hg19))
    windows = [("17q21_MAPT_wightman_sensitivity", start_hg19, end_hg19)] + lead_snp_windows(cand, start_hg19, end_hg19)
    rows = [coloc_window(*w, regions[CHROM]) for w in windows]
    rows.append(coloc_window("17q21_inversion_HapMap3_wightman", INV_START_HG19, INV_END_HG19, regions[CHROM],
                             rsids=hapmap3_variants(INV_START_HG19, INV_END_HG19)))
    rows = [r for r in rows if r is not None]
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
          "results/susie_coloc/coloc_H4_candidates.tsv.")

    table2 = table2_rows(cand, regions)
    table2.to_csv(RESULTS / "coloc_wightman_table2_loci.tsv", sep="\t", index=False)
    print("\n" + "=" * 70)
    print("COLOCALIZATION (Wightman 2021 AD, excl. UKB+23andMe) at the lead SNPs of Table 2")
    print("=" * 70)
    show = ["lead_snp", "chr", "n_snps", "min_P_AD", "min_P_SCZ", "PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4",
            "PP.H4_p12_1e-06", "PP.H4_p12_5e-05", "PP.H4_primary", "PP.H4_AD_with_itself"]
    print(table2[show].to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    print(f"\nSaved: {RESULTS / 'coloc_wightman_table2_loci.tsv'}")


if __name__ == "__main__":
    main()
