# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 10 (Cell-type heritability): R1: tau* (heritability-standardized) AD-SCZ difference for all 265 cell types; paired jackknife for 15
# Manuscript: Sec 3.9; Table S11; Table S16
# Run on: Local (Windows; Python)
# Main outputs: results/sc_ldsc/R1_tau_star_difference_all265.tsv, R1_tau_star_jackknife15.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""10d_celltype_tau_star_difference.py  (R1 revision, Reviewer #1 comment 8; 2026-12-10)

Reviewer: raw S-LDSC coefficients (tau) are not on a scale comparable across GWAS with
different sample sizes / heritability, and testing only the union of each trait's top-8
cell types is a post-selection comparison.

This script
 1. converts every cell-type coefficient to the standardized tau* (Gazal et al. 2017):
        tau* = tau * sd(C) * M / h2g ,   sd(C) = sqrt(p(1-p)) for the binary top-10% annotation
    sd(C) and M are identical for AD and SCZ (same annotation, same reference SNPs), so the
    AD-SCZ comparison is effectively a comparison of tau / h2g (per-unit-heritability effect).
 2. tests tau*_AD - tau*_SCZ for ALL 265 level-5 cell types (no pre-selection), with
    SE = sqrt(se*_AD^2 + se*_SCZ^2) (independent-sample approximation), BH-FDR over 265.
 3. for the 15 cell types with stored block-jackknife delete values (200 blocks), computes
    the paired jackknife SE of the difference in tau/h2g (ratio jackknife using per-block
    delete values of both tau and h2g), to check the approximation in step 2.
 4. also reports the difference in heritability enrichment (a second scale-free measure).
Output: results/sc_ldsc/R1_tau_star_difference_all265.tsv, R1_tau_star_jackknife15.tsv

Correction (2026-12-15). h2g is now computed at full precision from each run's .results
file (h2g = sum_k tau_k * M_k, with M_k = Prop._SNPs_k * M), instead of being read from the
LDSC log, where it is rounded to four decimals (AD 0.0261 for 0.026109). The rounded value
was harmless for tau* itself (relative error 3e-4) but not for the jackknife: the
bias-corrected estimate is n*theta_full - (n-1)*mean(theta_delete) with n = 200, so the
rounding error in theta_full was multiplied by 200 and shifted the AD estimate by about 7%
(MGL1 Z 4.28 -> 4.04, MGL2 Z 4.13 -> 3.80). The standard error was not affected.

Note on pairing. LDSC forms the 200 blocks from each run's own regression SNPs (1,173,148
for AD and 1,156,929 for SCZ), so block b covers nearly, but not exactly, the same genomic
segment in the two traits. The paired jackknife therefore treats the blocks as approximately
aligned; the independent-SE statistic of step 2 does not rely on this.
"""
import glob, re, os
import numpy as np, pandas as pd

ROOT = "C:/AD_Schizo"
RES = f"{ROOT}/results/sc_ldsc"

# M = number of reference SNPs with MAF>=5% (as used by LDSC for h2 / tau* scaling)
M = 0
for f in glob.glob(f"{ROOT}/reference/baselineLD.*.l2.M_5_50"):
    M += float(open(f).read().split()[0])
if M == 0:
    # Reference files not present (for example when re-running from the released results
    # only): use the value those files give, the baselineLD v2.2 base annotation summed over
    # the 22 autosomes.
    M = 5961159.0
print(f"M_5_50 = {M:,.0f}")

def h2_from_log(log):
    m = re.search(r"Total Observed scale h2: ([\d.eE-]+) \(([\d.eE-]+)\)", open(log).read())
    return float(m.group(1)), float(m.group(2))

def h2_exact(results, log):
    """Total h2g at full precision: sum over annotations of tau_k * M_k.

    With --overlap-annot, Prop._SNPs_k = M_k / M, so M_k = Prop._SNPs_k * M. The value is
    checked against the rounded h2g printed in the LDSC log."""
    h2 = float((results["Coefficient"] * results["Prop._SNPs"]).sum() * M)
    h2_log, h2_se = h2_from_log(log)
    assert abs(h2 - h2_log) < 6e-5, (log, h2, h2_log)
    return h2, h2_se

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1); return out

rows = []
for res in sorted(glob.glob(f"{RES}/bryois_lvl5/*.results")):
    base = os.path.basename(res)[:-8]
    trait, ct = base.split("_", 1)
    r = pd.read_csv(res, sep="\t")
    last = r.iloc[-1]                                  # cell-type annotation (L2_1)
    h2, h2se = h2_exact(r, res[:-8] + ".log")
    p = float(last["Prop._SNPs"])
    sd = np.sqrt(p * (1 - p))
    rows.append(dict(trait=trait, cell_type=ct, prop_snps=p, h2=h2, h2_se=h2se,
                     tau=last["Coefficient"], tau_se=last["Coefficient_std_error"],
                     tau_star=last["Coefficient"] * sd * M / h2,
                     tau_star_se=last["Coefficient_std_error"] * sd * M / h2,
                     enrich=last["Enrichment"], enrich_se=last["Enrichment_std_error"]))
d = pd.DataFrame(rows)
w = d.pivot(index="cell_type", columns="trait")
w.columns = [f"{a}_{b}" for a, b in w.columns]
w = w.dropna(subset=["tau_AD", "tau_SCZ"]).reset_index()
assert len(w) == 265, len(w)
w["diff_tau_star"] = w.tau_star_AD - w.tau_star_SCZ
w["diff_tau_star_se"] = np.sqrt(w.tau_star_se_AD ** 2 + w.tau_star_se_SCZ ** 2)
w["z_tau_star"] = w.diff_tau_star / w.diff_tau_star_se
from scipy.stats import norm
w["p_tau_star"] = 2 * norm.sf(np.abs(w.z_tau_star))
w["fdr_tau_star"] = bh(w.p_tau_star)
w["diff_enrich"] = w.enrich_AD - w.enrich_SCZ
w["z_enrich"] = w.diff_enrich / np.sqrt(w.enrich_se_AD ** 2 + w.enrich_se_SCZ ** 2)
w["p_enrich"] = 2 * norm.sf(np.abs(w.z_enrich))
w["fdr_enrich"] = bh(w.p_enrich)
# raw-coefficient comparison (the original, scale-dependent test) for reference
w["z_tau_raw"] = (w.tau_AD - w.tau_SCZ) / np.sqrt(w.tau_se_AD ** 2 + w.tau_se_SCZ ** 2)
keep = ["cell_type", "prop_snps_AD", "tau_star_AD", "tau_star_se_AD", "tau_star_SCZ", "tau_star_se_SCZ",
        "diff_tau_star", "diff_tau_star_se", "z_tau_star", "p_tau_star", "fdr_tau_star",
        "enrich_AD", "enrich_SCZ", "z_enrich", "p_enrich", "fdr_enrich", "z_tau_raw", "h2_AD", "h2_SCZ"]
w = w[keep].sort_values("z_tau_star", ascending=False)
w.to_csv(f"{RES}/R1_tau_star_difference_all265.tsv", sep="\t", index=False)
print(f"h2 AD={w.h2_AD.iloc[0]:.4f}, SCZ={w.h2_SCZ.iloc[0]:.4f}")
print("FDR<0.05 (tau*):", (w.fdr_tau_star < 0.05).sum(), "| AD>SCZ:", ((w.fdr_tau_star < 0.05) & (w.z_tau_star > 0)).sum(),
      "| SCZ>AD:", ((w.fdr_tau_star < 0.05) & (w.z_tau_star < 0)).sum())
print(w.head(8)[["cell_type", "tau_star_AD", "tau_star_SCZ", "z_tau_star", "fdr_tau_star"]].to_string(index=False))
print(w.tail(8)[["cell_type", "tau_star_AD", "tau_star_SCZ", "z_tau_star", "fdr_tau_star"]].to_string(index=False))

# ── paired block-jackknife on tau/h2 for the 15 cell types with delete values ──
J = f"{RES}/bryois_lvl5_jackknife"
wi = w.set_index("cell_type")
jk = []
for ct in sorted({os.path.basename(f).split("_", 1)[1][:-12] for f in glob.glob(f"{J}/AD_*.part_delete")}):
    vals = {}
    for t in ("AD", "SCZ"):
        tau_b = np.loadtxt(f"{J}/{t}_{ct}.part_delete")[:, -1]      # delete values of tau (cell type)
        h2_b = np.loadtxt(f"{J}/{t}_{ct}.delete")                   # delete values of h2g
        rr = pd.read_csv(f"{J}/{t}_{ct}.results", sep="\t")
        h2, _ = h2_exact(rr, f"{J}/{t}_{ct}.log")
        vals[t] = (tau_b / h2_b, rr.iloc[-1]["Coefficient"] / h2)
    n = len(vals["AD"][0])
    assert n == len(vals["SCZ"][0]) == 200, (ct, n)
    dfull = vals["AD"][1] - vals["SCZ"][1]                          # plug-in difference
    db = vals["AD"][0] - vals["SCZ"][0]                             # delete-one-block differences
    pseudo = n * dfull - (n - 1) * db
    est = pseudo.mean(); se = np.sqrt(pseudo.var(ddof=1) / n)        # bias-corrected estimate and SE
    p_ct = wi.loc[ct, "prop_snps_AD"]
    scale = np.sqrt(p_ct * (1 - p_ct)) * M
    jk.append(dict(cell_type=ct, tau_star_AD=wi.loc[ct, "tau_star_AD"], tau_star_SCZ=wi.loc[ct, "tau_star_SCZ"],
                   diff_tau_star_plugin=dfull * scale, diff_tau_star_jk=est * scale, se_jk=se * scale,
                   z_jk=est / se, z_independent_approx=wi.loc[ct, "z_tau_star"]))
jk = pd.DataFrame(jk)
jk["p_jk"] = 2 * norm.sf(np.abs(jk.z_jk)); jk["fdr_jk_15"] = bh(jk.p_jk)
jk = jk.sort_values("z_jk", ascending=False)
jk.to_csv(f"{RES}/R1_tau_star_jackknife15.tsv", sep="\t", index=False)
print(jk.round(4).to_string(index=False))
print("corr(z_jk, z_indep) =", round(np.corrcoef(jk.z_jk, jk.z_independent_approx)[0, 1], 3))
# the plug-in and bias-corrected differences should agree closely (they did not when h2g was rounded)
print("max |plug-in - jackknife| difference in tau* =", float((jk.diff_tau_star_plugin - jk.diff_tau_star_jk).abs().max()))
