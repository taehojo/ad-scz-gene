# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): functions shared by the Python colocalization scripts (13a, 13g, 13h)
# Manuscript: Sec 2.4, 2.12, 3.5; Table 2
# Run on: imported by 13a_colocalization.py, 13g_coloc_window_sensitivity.py, 13h_coloc_wightman_sensitivity.py
# Main outputs: none (helper module)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
coloc_common.py

One copy of the code that 13a, 13g and 13h had each carried separately:
  * Wakefield approximate Bayes factors and the coloc.abf posterior probabilities
    (Giambartolomei et al. 2014; same expressions as coloc::coloc.abf in R);
  * a variant key that does not depend on allele order or strand;
  * readers for the AD (Bellenguez 2022, GRCh38), SCZ (PGC3, GRCh37) and
    AD (Wightman 2021, GRCh37) summary statistics.

Why this module exists (R1 correction, 2026-12-15)
--------------------------------------------------
The three scripts merged the two GWAS on an ID of the form chr_pos_allele_allele.
For AD the ID was written as other-allele_effect-allele and for SCZ as A1_A2. In the
PGC3 file A1/A2 are in a fixed reference/alternate order, but in the Bellenguez file the
effect allele is the reference allele for about 45% of variants, so those variants got a
different ID in the two data sets and were dropped by the merge. coloc.abf depends only on
beta^2/SE^2 and SE, so the direction of the effect allele does not matter; the variants only
have to be the same. `variant_key` therefore sorts the two alleles and, for single-base
alleles, treats a pair and its strand complement as the same variant.

The same pass fixed three smaller points:
  * P values of the PGC3 file were compared as text, so `lead_SCZ` and `min_P_SCZ` in the
    output tables were wrong (the posterior probabilities were not affected);
  * 13g used a slightly different expression for PP.H3 (without the same-variant term);
    all three scripts now use the expression below;
  * the liftover result was accepted even when it mapped to another chromosome or contig.
"""
import gzip
import logging

import numpy as np
import pandas as pd

# coloc priors (Giambartolomei et al. 2014 defaults)
P1, P2, P12 = 1e-4, 1e-4, 1e-5

_COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


# ── Bayes factors and posterior probabilities ────────────────────────────────
def abf(beta, se, W=0.04):
    """Wakefield's approximate Bayes factor. W is the prior variance (0.2^2, case-control)."""
    V = se ** 2
    r = W / (W + V)
    z = beta / se
    return np.sqrt(1 - r) * np.exp(0.5 * r * z ** 2)


def log_abf(beta, se, W=0.04):
    """log of `abf`; used so that very large Bayes factors do not overflow."""
    V = se ** 2
    r = W / (W + V)
    z = beta / se
    return 0.5 * np.log(1 - r) + 0.5 * r * z ** 2


def _logsumexp(x):
    m = np.max(x)
    return m + np.log(np.sum(np.exp(x - m)))


def coloc_abf_log(lbf1, lbf2, p1=P1, p2=P2, p12=P12):
    """Posterior probabilities of H0-H4 from per-SNP log Bayes factors (same SNPs, same order).

    H3 is p1*p2*(S1*S2 - S4), with S1 = sum(bf1), S2 = sum(bf2), S4 = sum(bf1*bf2).
    """
    lbf1 = np.asarray(lbf1, float)
    lbf2 = np.asarray(lbf2, float)
    ls1 = _logsumexp(lbf1)
    ls2 = _logsumexp(lbf2)
    ls4 = _logsumexp(lbf1 + lbf2)
    ls1s2 = ls1 + ls2
    diff = max(1.0 - np.exp(ls4 - ls1s2), 1e-300)        # S1*S2 - S4 >= 0
    ls3 = ls1s2 + np.log(diff)
    logs = np.array([0.0,
                     np.log(p1) + ls1,
                     np.log(p2) + ls2,
                     np.log(p1) + np.log(p2) + ls3,
                     np.log(p12) + ls4])
    pp = np.exp(logs - np.logaddexp.reduce(logs))
    return {f"PP.H{i}": pp[i] for i in range(5)}


def coloc_abf(bf1, bf2, p1=P1, p2=P2, p12=P12):
    """As `coloc_abf_log`, from Bayes factors on the natural scale."""
    return coloc_abf_log(np.log(bf1), np.log(bf2), p1, p2, p12)


# ── variant key ──────────────────────────────────────────────────────────────
def allele_pair(a1, a2):
    """The two alleles in an order that depends on neither which one is the effect allele
    nor the strand. For single-base alleles, a pair and its complement give the same result
    (A/G and T/C are the same variant read on opposite strands). Indels are only sorted."""
    a1, a2 = str(a1).upper(), str(a2).upper()
    k = tuple(sorted((a1, a2)))
    if a1 in _COMP and a2 in _COMP:
        k = min(k, tuple(sorted((_COMP[a1], _COMP[a2]))))
    return f"{k[0]}_{k[1]}"


def add_variant_key(df, chrom, pos_col, build):
    """Adds `varID` = chr<chrom>_<pos>_<allele pair>_<build> and keeps one row per variant
    (the row with the smallest P value). The alleles in varID are in sorted,
    strand-normalized order; they do not say which allele is reference, alternate or effect."""
    df = df.copy()
    pair = [allele_pair(a, b) for a, b in zip(df["A1"], df["A2"])]
    df["varID"] = ("chr" + str(chrom) + "_" + df[pos_col].astype(int).astype(str) + "_"
                   + pd.Series(pair, index=df.index) + "_" + build)
    n0 = len(df)
    df = df.sort_values("P").drop_duplicates("varID", keep="first")
    if len(df) < n0:
        logging.info(f"    {n0 - len(df)} duplicated variant rows removed")
    return df


def merge_traits(ad_df, scz_df):
    """Inner join of the two traits on varID, with a log line that shows how many variants
    share a position but not an allele pair (these are not the same variant and are dropped)."""
    merged = ad_df.merge(scz_df, on="varID", suffixes=("_ad", "_scz"))
    same_pos = len(set(ad_df["POS"]) & set(scz_df["POS"]))
    logging.info(f"    {len(ad_df)} AD, {len(scz_df)} SCZ, {len(merged)} shared variants "
                 f"({same_pos} shared positions)")
    return merged.reset_index(drop=True)


def lead_summary(merged):
    """Lead variant and smallest P value of each trait among the merged variants."""
    i_ad = merged["P_ad"].idxmin()
    i_scz = merged["P_scz"].idxmin()
    return {
        "lead_AD": merged.loc[i_ad, "varID"],
        "lead_SCZ": merged.loc[i_scz, "varID"],
        "same_lead": bool(i_ad == i_scz),
        "lead_dist_kb": abs(int(merged.loc[i_ad, "POS_ad"]) - int(merged.loc[i_scz, "POS_ad"])) / 1000,
        "min_P_AD": float(merged.loc[i_ad, "P_ad"]),
        "min_P_SCZ": float(merged.loc[i_scz, "P_scz"]),
    }


def run_coloc(merged):
    """coloc.abf posterior probabilities for the merged variants."""
    lbf_ad = log_abf(merged["BETA_ad"].values, merged["SE_ad"].values)
    lbf_scz = log_abf(merged["BETA_scz"].values, merged["SE_scz"].values)
    return coloc_abf_log(lbf_ad, lbf_scz)


# ── readers ──────────────────────────────────────────────────────────────────
def _clean(df):
    for c in ("BETA", "SE", "P"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["BETA", "SE", "P"])
    df = df[df["SE"] > 0].copy()
    return df


def load_ad_bellenguez(raw_ad, chrom, start, end):
    """Bellenguez 2022 AD summary statistics (GRCh38) for chr:start-end."""
    chunks = pd.read_csv(raw_ad, sep="\t", compression="gzip",
                         usecols=["chromosome", "base_pair_location", "effect_allele",
                                  "other_allele", "beta", "standard_error", "p_value"],
                         dtype={"chromosome": str}, chunksize=500_000)
    parts = []
    for chunk in chunks:
        sub = chunk[(chunk["chromosome"].str.strip() == str(chrom)) &
                    (chunk["base_pair_location"] >= start) &
                    (chunk["base_pair_location"] <= end)]
        if len(sub):
            parts.append(sub)
    if not parts:
        return pd.DataFrame()
    df = pd.concat(parts).rename(columns={
        "base_pair_location": "POS", "effect_allele": "A1", "other_allele": "A2",
        "beta": "BETA", "standard_error": "SE", "p_value": "P"})
    df = add_variant_key(_clean(df), chrom, "POS", "b38")
    return df[["varID", "POS", "A1", "A2", "BETA", "SE", "P"]]


def read_scz_pgc3(raw_scz, chrom):
    """All PGC3 SCZ rows of one chromosome (GRCh37 positions), numeric columns converted."""
    rows, header = [], None
    with gzip.open(raw_scz, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if header is None:
                header = line.strip().split("\t")
                continue
            cols = line.rstrip("\n").split("\t")
            if cols[0] == str(chrom):
                rows.append(cols)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=header).rename(
        columns={"CHROM": "CHR", "ID": "rsid", "PVAL": "P"})
    df["POS"] = pd.to_numeric(df["POS"], errors="coerce")
    df = _clean(df.dropna(subset=["POS"]))
    df["POS"] = df["POS"].astype(int)
    return df


def load_scz_pgc3_hg38(raw_scz, chain, chrom, start_hg38, end_hg38):
    """PGC3 SCZ summary statistics for a GRCh38 window; positions lifted from GRCh37."""
    from pyliftover import LiftOver
    lo = LiftOver(str(chain))
    df = read_scz_pgc3(raw_scz, chrom)
    if df.empty:
        return df

    def lift(pos):
        r = lo.convert_coordinate(f"chr{chrom}", int(pos) - 1)
        # keep only positions that stay on the same chromosome (not an alt contig)
        if not r or r[0][0] != f"chr{chrom}":
            return None
        return r[0][1] + 1

    df["POS_hg38"] = df["POS"].apply(lift)
    n_unlifted = int(df["POS_hg38"].isna().sum())
    df = df.dropna(subset=["POS_hg38"])
    df["POS_hg38"] = df["POS_hg38"].astype(int)
    df = df[(df["POS_hg38"] >= start_hg38) & (df["POS_hg38"] <= end_hg38)]
    logging.info(f"    SCZ chr{chrom}: {n_unlifted} positions without a GRCh38 position on chr{chrom}")
    df = df.drop(columns=["POS"]).rename(columns={"POS_hg38": "POS"})
    df = add_variant_key(df, chrom, "POS", "b38")
    return df[["varID", "rsid", "POS", "A1", "A2", "BETA", "SE", "P"]]


def load_scz_pgc3_hg19(raw_scz, chrom, start_hg19, end_hg19):
    """PGC3 SCZ summary statistics for a GRCh37 window."""
    df = read_scz_pgc3(raw_scz, chrom)
    if df.empty:
        return df
    df = df[(df["POS"] >= start_hg19) & (df["POS"] <= end_hg19)]
    df = add_variant_key(df, chrom, "POS", "hg19")
    return df[["varID", "rsid", "POS", "A1", "A2", "BETA", "SE", "P"]]


def load_ad_wightman_hg19(raw, chrom, start_hg19, end_hg19):
    """Wightman 2021 AD summary statistics (excluding UKB and 23andMe; GRCh37)."""
    rows = []
    with gzip.open(raw, "rt", encoding="utf-8") as f:
        header = f.readline().strip().split(" ")
        idx = {c: i for i, c in enumerate(header)}
        for line in f:
            cols = line.rstrip("\n").split(" ")
            if cols[idx["chromosome"]] != str(chrom):
                continue
            pos = int(cols[idx["base_pair_location"]])
            if pos < start_hg19 or pos > end_hg19:
                continue
            rows.append(cols)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=header).rename(columns={
        "base_pair_location": "POS", "effect_allele": "A1", "other_allele": "A2",
        "beta": "BETA", "standard_error": "SE", "p_value": "P"})
    df["POS"] = df["POS"].astype(int)
    df = add_variant_key(_clean(df), chrom, "POS", "hg19")
    return df[["varID", "POS", "A1", "A2", "BETA", "SE", "P"]]
