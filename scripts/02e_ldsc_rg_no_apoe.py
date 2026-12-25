#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 02 (Genome-wide genetic correlation): AD-SCZ genetic correlation without the APOE region
# Manuscript: Sec 2.12, 3.1; Table S4
# Run on: Local (Windows; Python 3)
# Main outputs: results/ldsc/AD_SCZ_rg_no_APOE.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
LDSC genetic correlation between AD and SCZ after excluding the APOE region.

The published estimates (02_ldsc_rg.sh) come from the LDSC software. This script is a compact
implementation of the same estimator (free intercepts, one-step weighted regression with two
reweighting rounds, 200-block jackknife; Bulik-Sullivan et al. 2015), so that the region can be
excluded and the estimate checked in one run. It first repeats the published analysis and stops
if rg, its SE or any intercept differs from the LDSC log, and only then removes the region.

APOE lies at chr19:45,409,011-45,412,650 (GRCh37). Regions are excluded by the GRCh37 position in
the LD score files: +-1 Mb around the gene (main check) and +-2 Mb.

The LD score files hold no variants at chr6:25-34 Mb, so most of the MHC is left out of every LDSC
estimate; the MHC exclusion in 02b removes only the variants at 34-35 Mb.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

BASE = "C:/AD_Schizo"
LD_DIR = os.environ.get("LD_SCORE_DIR_WIN", f"{BASE}/reference/eur_w_ld_chr")
SNPLIST = next(p for p in (f"{BASE}/reference/w_hm3.snplist", f"{LD_DIR}/w_hm3.snplist") if os.path.exists(p))
OUT = f"{BASE}/results/ldsc/AD_SCZ_rg_no_APOE.tsv"
N_BLOCKS = 200
SAMP_PREV = (0.1763, 0.4088)
POP_PREV = (0.05, 0.01)
APOE = (19, 45_409_011, 45_412_650)
# results/ldsc/AD_SCZ_rg_free_intercept.log
PUBLISHED = {"rg": 0.0777, "rg_se": 0.0282, "h2_1": 0.0279, "h2_2": 0.2125,
             "int_1": 1.0883, "int_2": 1.0565, "gcov_int": 0.0288, "n_snps": 1151628}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def read_ld():
    ld = pd.concat([pd.read_csv(f"{LD_DIR}/{c}.l2.ldscore.gz", sep=r"\s+",
                                usecols=["CHR", "SNP", "BP", "L2"]).sort_values(["CHR", "BP"])
                    for c in range(1, 23)], ignore_index=True).drop_duplicates("SNP")
    m = sum(float(open(f"{LD_DIR}/{c}.l2.M_5_50").read().split()[0]) for c in range(1, 23))
    return ld.reset_index(drop=True), m


def munge(path, snplist):
    """The filters of munge_sumstats.py with --merge-alleles (see 01_munge_sumstats.sh)."""
    keep = set(snplist.SNP)
    parts = [ch[ch.SNP.isin(keep)] for ch in
             pd.read_csv(path, sep="\t", chunksize=2_000_000,
                         dtype={"SNP": str, "A1": str, "A2": str})]
    d = pd.concat(parts, ignore_index=True).dropna()
    d = d[(d.P > 0) & (d.P <= 1)]
    d["A1"], d["A2"] = d.A1.str.upper(), d.A2.str.upper()
    ok = d.A1.isin(COMP) & d.A2.isin(COMP) & (d.A1 != d.A2) & (d.A1.map(COMP) != d.A2)
    d = d[ok].drop_duplicates("SNP")
    d = d[d.N >= d.N.quantile(0.9) / 1.5].copy()
    d["Z"] = np.sqrt(chi2.isf(d.P, 1)) * np.where(d.BETA < 0, -1, 1)
    d = d.merge(snplist, on="SNP", suffixes=("", "_ref"))
    same = ((d.A1 == d.A1_ref) & (d.A2 == d.A2_ref)) | ((d.A1 == d.A2_ref) & (d.A2 == d.A1_ref))
    f1, f2 = d.A1.map(COMP), d.A2.map(COMP)
    flip = ((f1 == d.A1_ref) & (f2 == d.A2_ref)) | ((f1 == d.A2_ref) & (f2 == d.A1_ref))
    d = d[same | flip]
    return d[["SNP", "A1", "A2", "Z", "N"]].assign(Z=d.Z.round(3))


def align(d):
    """Sign of Z2 for the A1 allele of trait 1; strand flips are allowed."""
    f1, f2 = d.A1x.map(COMP), d.A2x.map(COMP)
    same = ((d.A1 == d.A1x) & (d.A2 == d.A2x)) | ((d.A1 == f1) & (d.A2 == f2))
    swap = ((d.A1 == d.A2x) & (d.A2 == d.A1x)) | ((d.A1 == f2) & (d.A2 == f1))
    d = d[same | swap].copy()
    d["Z2"] = d.Z2 * np.where(swap[same | swap], -1, 1)
    return d


def wls(X, y, w):
    r = np.sqrt(w)[:, None]
    return np.linalg.lstsq(X * r, y * r[:, 0], rcond=None)[0]


def fit(y, ld, n, m, weight, null_intercept):
    """One regression of y on LD score with a free intercept; returns estimates and delete values."""
    nbar = n.mean()
    X = np.column_stack([n * ld / nbar, np.ones_like(ld)])
    tot = m * (y.mean() - null_intercept) / np.mean(ld * n)
    w = weight(tot, null_intercept)
    for _ in range(2):
        b = wls(X, y, w)
        w = weight(m * b[0] / nbar, b[1])
    Xw, yw = X * np.sqrt(w)[:, None], y * np.sqrt(w)
    sep = np.floor(np.linspace(0, len(y), N_BLOCKS + 1)).astype(int)
    xtx = np.array([Xw[a:b_].T @ Xw[a:b_] for a, b_ in zip(sep[:-1], sep[1:])])
    xty = np.array([Xw[a:b_].T @ yw[a:b_] for a, b_ in zip(sep[:-1], sep[1:])])
    est = np.linalg.solve(xtx.sum(0), xty.sum(0))
    dele = np.array([np.linalg.solve(xtx.sum(0) - xtx[k], xty.sum(0) - xty[k])
                     for k in range(N_BLOCKS)])
    pseudo = N_BLOCKS * est - (N_BLOCKS - 1) * dele
    se = np.sqrt(np.var(pseudo, axis=0, ddof=1) / N_BLOCKS)
    return m * est[0] / nbar, est[1], m * se[0] / nbar, se[1], m * dele[:, 0] / nbar


def liability(p, k):
    return k ** 2 * (1 - k) ** 2 / (p * (1 - p) * norm.pdf(norm.isf(k)) ** 2)


def rg(d, m):
    ld = np.fmax(d.L2.to_numpy(), 1.0)
    l2, z1, z2 = d.L2.to_numpy(), d.Z1.to_numpy(), d.Z2.to_numpy()
    n1, n2 = d.N1.to_numpy(float), d.N2.to_numpy(float)

    def w_h2(n):
        return lambda h, i: 1 / (2 * (i + np.clip(h, 0, 1) * n / m * ld) ** 2) / ld
    h1, i1, h1_se, i1_se, d1 = fit(z1 ** 2, l2, n1, m, w_h2(n1), 1.0)
    h2, i2, h2_se, i2_se, d2 = fit(z2 ** 2, l2, n2, m, w_h2(n2), 1.0)
    a = n1 * np.clip(h1, 0, 1) * ld / m + i1
    b = n2 * np.clip(h2, 0, 1) * ld / m + i2
    n12 = np.sqrt(n1 * n2)

    def w_cov(r, i):
        return 1 / (a * b + (n12 * np.clip(r, -1, 1) * ld / m + i) ** 2) / ld
    g, ig, g_se, ig_se, dg = fit(z1 * z2, l2, n12, m, w_cov, 0.0)
    r = g / np.sqrt(h1 * h2)
    pseudo = N_BLOCKS * r - (N_BLOCKS - 1) * dg / np.sqrt(d1 * d2)
    se = np.sqrt(np.var(pseudo, ddof=1) / N_BLOCKS)
    c1, c2 = liability(SAMP_PREV[0], POP_PREV[0]), liability(SAMP_PREV[1], POP_PREV[1])
    return {"n_snps": len(d), "rg": r, "rg_se": se, "z": r / se, "p": 2 * norm.sf(abs(r / se)),
            "h2_1": h1 * c1, "h2_1_se": h1_se * c1, "int_1": i1, "int_1_se": i1_se,
            "h2_2": h2 * c2, "h2_2_se": h2_se * c2, "int_2": i2, "int_2_se": i2_se,
            "gcov_int": ig, "gcov_int_se": ig_se, "mean_chi2_1": np.mean(z1 ** 2),
            "max_chi2_1": np.max(z1 ** 2)}


def outside(d, region):
    c, a, b = region
    return d[~((d.CHR == c) & d.BP.between(a, b)).to_numpy()]


def load():
    ld, m = read_ld()
    snplist = pd.read_csv(SNPLIST, sep=r"\s+")
    t1 = munge(f"{BASE}/data/processed/AD_prep.tsv.gz", snplist)
    t2 = munge(f"{BASE}/data/processed/SCZ_prep.tsv.gz", snplist)
    print(f"munged SNPs: AD {len(t1):,}, SCZ {len(t2):,}; LD score SNPs {len(ld):,}; M {m:,.0f}")
    d = ld.merge(t1.rename(columns={"Z": "Z1", "N": "N1"}), on="SNP")
    print(f"AD with LD scores: {len(d):,}")
    d = d.merge(t2.rename(columns={"Z": "Z2", "N": "N2", "A1": "A1x", "A2": "A2x"}), on="SNP")
    return align(d), m


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    d, m = load()
    base = rg(d, m)
    print("repeat of the published analysis")
    bad = []
    for k, v in PUBLISHED.items():
        ok = abs(base[k] - v) <= (0 if k == "n_snps" else 0.00015)
        print(f"  {k:9s} LDSC log {v:<9} this script {base[k]:.5f}  {'ok' if ok else 'DIFFERENT'}")
        bad += [] if ok else [k]
    a1 = (APOE[0], APOE[1] - 1_000_000, APOE[2] + 1_000_000)
    a2 = (APOE[0], APOE[1] - 2_000_000, APOE[2] + 2_000_000)
    rows = [("all SNPs (as published)", base), ("APOE +-1 Mb excluded", rg(outside(d, a1), m)),
            ("APOE +-2 Mb excluded", rg(outside(d, a2), m))]
    out = pd.DataFrame([{"analysis": k, **v} for k, v in rows])
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(out.round(5).T.to_string())
    if bad:
        sys.exit("The published estimate was not reproduced (" + ", ".join(bad) + "); nothing written.")
    out.to_csv(OUT, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
    print("Saved:", OUT)


if __name__ == "__main__":
    main()
