#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): chr17q21.31, the most strongly associated variants compared with the H1/H2 inversion tag
# Manuscript: Sec 2.4, 3.5; Table S15 (Part E)
# Run on: Local (Windows; Python 3; plink 1.9)
# Main outputs: results/mapt_r1/F_tag_vs_strongest_variants.tsv, F_shared_variant_posterior.tsv, F_residual_after_conditioning.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Is the shared chr17q21.31 signal the H1/H2 inversion, or the variants that are most strongly associated?

13k conditions both traits on the inversion tag rs8070723. This script looks at the same window
(GRCh37 chr17:43.5-44.95 Mb) from the other side:

  1. correlation (r2) of the most strongly associated variants with the tag;
  2. association of these variants after conditioning on the tag, and of the tag after conditioning
     on each of them: z_cond = (z_j - r*z_c) / sqrt(1 - r^2);
  3. the posterior probability that each variant is the shared one, given one shared variant
     (proportional to BF_AD x BF_SCZ, as in coloc.abf), and the same for each trait alone;
  4. the smallest P value that remains after conditioning, for the HapMap3 variants of 13k and for
     all shared variants.

LD: 1000 Genomes EUR (n=489), because the UK Biobank reference of 13k holds HapMap3 variants only.
The two GWAS are matched by rsID; variants whose alleles differ are dropped.
"""
import gzip
import subprocess
import sys
import tempfile
from math import erfc, sqrt
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coloc_common import log_abf

BASE = "C:/AD_Schizo"
RAW_AD = f"{BASE}/data/raw/bellenguez2022_AD.tsv.gz"
RAW_SCZ = f"{BASE}/data/raw/pgc3_SCZ.tsv.gz"
BFILE = f"{BASE}/reference/1000G_EUR_Phase3_plink/1000G.EUR.QC.merged"
PLINK = f"{BASE}/tools/plink/plink.exe"
OUT = Path(f"{BASE}/results/mapt_r1")
LO, HI = 43_500_000, 44_950_000                  # GRCh37, the inversion window of 13k
TAG = "rs8070723"
TOP = ["rs4510068", "rs7225002", "rs2532240", "rs2696466"]
LEADS = ["rs382362"]                             # second lead SNP of Table 3
PALINDROMIC = ({"A", "T"}, {"C", "G"})
sys.stdout.reconfigure(encoding="utf-8")


def p2(z):
    return erfc(abs(z) / sqrt(2))


def read_scz():
    rows, head = [], None
    with gzip.open(RAW_SCZ, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if head is None:
                head = line.lstrip("#").split()
                continue
            if line.startswith("17\t"):
                x = line.rstrip("\n").split("\t")
                if LO <= int(float(x[head.index("POS")])) <= HI:
                    rows.append(x)
    d = pd.DataFrame(rows, columns=head).rename(
        columns={"ID": "rsid", "A1": "ea", "A2": "oa", "BETA": "b", "SE": "se", "PVAL": "p",
                 "IMPINFO": "info", "FCON": "eaf"})
    for c in ("POS", "b", "se", "p", "info", "eaf"):
        d[c] = pd.to_numeric(d[c])
    return d[["rsid", "POS", "ea", "oa", "eaf", "b", "se", "p", "info"]]


def read_ad(rsids):
    parts = []
    cols = ["variant_id", "chromosome", "effect_allele", "other_allele", "effect_allele_frequency",
            "beta", "standard_error", "p_value"]
    for ch in pd.read_csv(RAW_AD, sep="\t", usecols=cols, dtype={"chromosome": str}, chunksize=1_000_000):
        parts.append(ch[(ch.chromosome == "17") & ch.variant_id.isin(rsids)])
    d = pd.concat(parts).rename(columns={
        "variant_id": "rsid", "effect_allele": "ea", "other_allele": "oa", "beta": "b",
        "effect_allele_frequency": "eaf", "standard_error": "se", "p_value": "p"})
    return d[["rsid", "ea", "oa", "eaf", "b", "se", "p"]]


def genotypes():
    """Standardized 1000G EUR genotypes of the window: matrix, rsIDs, counted alleles."""
    with tempfile.TemporaryDirectory() as t:
        subprocess.run([PLINK, "--bfile", BFILE, "--chr", "17", "--from-bp", str(LO), "--to-bp", str(HI),
                        "--recode", "A", "--out", f"{t}/w"], check=True, stdout=subprocess.DEVNULL)
        g = pd.read_csv(f"{t}/w.raw", sep=r"\s+").iloc[:, 6:]
    names = [c.rsplit("_", 1) for c in g.columns]
    x = g.to_numpy(float)
    x = np.where(np.isnan(x), np.nanmean(x, 0), x)
    sd = x.std(0)
    ok = sd > 0
    x = (x[:, ok] - x[:, ok].mean(0)) / sd[ok]
    return x, [n[0] for n, o in zip(names, ok) if o], [n[1] for n, o in zip(names, ok) if o]


def main():
    scz = read_scz().drop_duplicates("rsid")
    ad = read_ad(set(scz.rsid)).drop_duplicates("rsid")
    m = ad.merge(scz, on="rsid", suffixes=("_ad", "_scz"))
    same = (m.ea_ad == m.ea_scz) & (m.oa_ad == m.oa_scz)
    swap = (m.ea_ad == m.oa_scz) & (m.oa_ad == m.ea_scz)
    print(f"variants with an rsID in both GWAS: {len(m)}; alleles agree: {int((same | swap).sum())}")
    m = m[same | swap].set_index("rsid")
    m["lbf_ad"] = log_abf(m.b_ad.to_numpy(), m.se_ad.to_numpy())
    m["lbf_scz"] = log_abf(m.b_scz.to_numpy(), m.se_scz.to_numpy())

    x, rs, counted = genotypes()
    ix = {r: i for i, r in enumerate(rs)}
    n = len(x)

    def r_with(c):
        return x.T @ x[:, ix[c]] / n
    r2_tag = pd.Series(r_with(TAG) ** 2, rs)
    r2_top = pd.Series(r_with(TOP[1]) ** 2, rs)

    # signed z for the allele counted in the reference panel; strand-ambiguous variants are left out
    z = {}
    for t in ("ad", "scz"):
        s = {}
        for v in m.index.intersection(rs):
            a, o, c = m.at[v, f"ea_{t}"], m.at[v, f"oa_{t}"], counted[ix[v]]
            if c in (a, o) and {a, o} not in PALINDROMIC:
                s[v] = m.at[v, f"b_{t}"] / m.at[v, f"se_{t}"] * (1 if a == c else -1)
        z[t] = pd.Series(s)

    def cond(t, target, given):
        r = float(x[:, ix[target]] @ x[:, ix[given]] / n)
        return p2((z[t][target] - r * z[t][given]) / sqrt(1 - r * r))

    # posterior probability of being the shared (or the only) associated variant
    post = pd.DataFrame(index=m.index)
    for name, l in (("shared", m.lbf_ad + m.lbf_scz), ("ad_alone", m.lbf_ad), ("scz_alone", m.lbf_scz)):
        p = np.exp(l - l.max())
        post[name] = p / p.sum()

    rows = []
    for v in TOP + LEADS + [TAG]:
        d = {"rsid": v, "pos_grch37": int(m.at[v, "POS"]), "maf_ad_gwas": min(m.at[v, "eaf_ad"], 1 - m.at[v, "eaf_ad"]),
             "scz_info": m.at[v, "info"], "r2_with_tag": r2_tag[v],
             "p_ad": m.at[v, "p_ad"], "p_scz": m.at[v, "p_scz"]}
        for t in ("ad", "scz"):
            d[f"p_{t}_given_tag"] = np.nan if v == TAG else cond(t, v, TAG)
            d[f"p_{t}_tag_given_variant"] = np.nan if v == TAG else cond(t, TAG, v)
        for k in post:
            d[f"posterior_{k}"] = post.at[v, k]
        rows.append(d)
    tab = pd.DataFrame(rows)

    t_, k_ = r2_tag.reindex(post.index), r2_top.reindex(post.index)
    grp = pd.Series("other", post.index)
    grp[t_ > 0.8] = "tags_H1H2 (r2>0.8 with rs8070723)"
    grp[k_ > 0.8] = "KANSL1_variants (r2>0.8 with rs7225002)"
    grp[t_.isna()] = "not_in_LD_panel"
    g = post.groupby(grp).sum()
    g.insert(0, "n_variants", grp.value_counts())
    g.loc["total"] = g.sum()
    g.index.name = "group"

    hm3 = pd.read_csv(f"{OUT}/E_conditional_hm3.tsv", sep="\t")
    hm3 = set(hm3[(hm3.pos >= LO) & (hm3.pos <= HI)].rsid)
    res = []
    for t in ("ad", "scz"):
        for lab, keep in (("HapMap3 variants of 13k", [v for v in z[t].index if v in hm3]),
                          ("all shared variants", list(z[t].index))):
            zz, ii = z[t][keep].to_numpy(), [ix[v] for v in keep]
            for c in [TAG] + TOP:
                r = x[:, ii].T @ x[:, ix[c]] / n
                ok = r ** 2 < 0.98
                zc = np.abs((zz[ok] - r[ok] * z[t][c]) / np.sqrt(1 - r[ok] ** 2))
                res.append({"trait": t.upper(), "variants": lab, "n": len(keep), "conditioned_on": c,
                            "min_p_before": p2(np.abs(zz).max()), "min_p_after": p2(zc.max()),
                            "top_variant_after": np.array(keep)[ok][zc.argmax()]})
    res = pd.DataFrame(res)

    pd.set_option("display.width", 260, "display.max_columns", 40)
    for lab, d, f in (("strongest variants and the tag", tab, "F_tag_vs_strongest_variants.tsv"),
                      ("posterior probability by group", g.reset_index(), "F_shared_variant_posterior.tsv"),
                      ("smallest P after conditioning", res, "F_residual_after_conditioning.tsv")):
        print(f"\n{lab}\n{d.to_string(index=False, float_format=lambda v: f'{v:.4g}')}")
        d.to_csv(OUT / f, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
    top = post.shared.sort_values(ascending=False)
    print("\nmost likely shared variants:", ", ".join(f"{v} {p:.3f}" for v, p in top.head(8).items()))
    print(f"variants in the 95% set: {int((top.cumsum() < 0.95).sum()) + 1}; variants: {len(post)}")


if __name__ == "__main__":
    main()
