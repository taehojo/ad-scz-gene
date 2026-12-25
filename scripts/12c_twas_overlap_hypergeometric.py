# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (TWAS): Hypergeometric test of the AD x SCZ TWAS overlap (S-MultiXcan row reported; its S-PrediXcan row includes Whole Blood and is superseded by 12d)
# Manuscript: Sec 3.7
# Run on: Local (Windows; Python)
# Main outputs: results/twas/twas_overlap_hypergeometric.tsv, twas_overlap_hypergeometric_with_whole_blood.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
12c_twas_overlap_hypergeometric.py
Tests whether the AD-FDR<5% x SCZ-FDR<5% gene-set overlap (the "shared TWAS
genes" count; 167 with whole blood and 115 for S-MultiXcan) is more than expected by
chance. Reuses the exact same per-trait significant-gene definition already
used everywhere else in this project (scripts/12a_twas_spredixcan.py: a gene
counts as significant if ANY of its per-tissue rows has fdr<0.05, where fdr is
BH-corrected once across the full per-tissue x gene p-value distribution --
not recomputed here) so the 167/115 counts reproduce exactly, then adds a
hypergeometric enrichment test on top, against a background restricted to
genes tested in BOTH traits.

2026-12-24: the counts were 124 and 87 before the variant IDs were corrected in 12a.
"""
import pandas as pd
import numpy as np
from scipy.stats import hypergeom

ROOT = "C:/AD_Schizo"

def report(label, bg, ad_sig, scz_sig, shared):
    M, n, N, k = len(bg), len(ad_sig), len(scz_sig), len(shared)
    expected = n * N / M
    enrichment = k / expected
    p = hypergeom.sf(k - 1, M, n, N)
    print(f"=== {label} ===")
    print(f"  background (tested in both traits): {M}")
    print(f"  AD-sig (FDR<5%, within background): {n}")
    print(f"  SCZ-sig (FDR<5%, within background): {N}")
    print(f"  observed overlap: {k}")
    print(f"  expected by chance: {expected:.1f}")
    print(f"  enrichment: {enrichment:.2f}x")
    print(f"  hypergeometric p: {p:.3e}\n")
    return dict(method=label, background_M=M, ad_sig_n=n, scz_sig_N=N,
                observed_k=k, expected=round(expected, 2), enrichment=round(enrichment, 3), p_value=p)

results = []

# --- S-PrediXcan: reuse the precomputed *_fdr.tsv.gz files' own fdr column ---
ad_all = pd.read_csv(f"{ROOT}/results/twas/spredixcan_AD_fdr.tsv.gz", sep="\t")
scz_all = pd.read_csv(f"{ROOT}/results/twas/spredixcan_SCZ_fdr.tsv.gz", sep="\t")
bg_sp = set(ad_all.gene_name) & set(scz_all.gene_name)
ad_sig_sp = set(ad_all.loc[ad_all.fdr < 0.05, "gene_name"]) & bg_sp
scz_sig_sp = set(scz_all.loc[scz_all.fdr < 0.05, "gene_name"]) & bg_sp
shared_sp = ad_sig_sp & scz_sig_sp
assert len(shared_sp) == 167, "overlap drifted from canonical 167 (sig counts pre-background-restriction are 591/2599)"
results.append(report("S-PrediXcan", bg_sp, ad_sig_sp, scz_sig_sp, shared_sp))

# --- S-MultiXcan: fdr not precomputed in smultixcan_all.tsv.gz, BH it ourselves
#     across each trait's FULL per-gene p-value distribution (one row/gene/trait
#     already, no per-tissue collapsing needed here) ---
def bh_fdr(pvals):
    n = len(pvals); idx = np.argsort(pvals); ranked = np.empty(n); ranked[idx] = np.arange(1, n + 1)
    fdr = pvals * n / ranked; fadj = np.minimum.accumulate(fdr[idx][::-1])[::-1]; fdr[idx] = fadj
    return np.clip(fdr, 0, 1)

sm = pd.read_csv(f"{ROOT}/results/twas/smultixcan_all.tsv.gz", sep="\t")
sm["pvalue"] = pd.to_numeric(sm["pvalue"], errors="coerce")
ad_sm = sm[sm.trait == "AD"].dropna(subset=["pvalue"]).copy()
scz_sm = sm[sm.trait == "SCZ"].dropna(subset=["pvalue"]).copy()
ad_sm["fdr"] = bh_fdr(ad_sm["pvalue"].values)
scz_sm["fdr"] = bh_fdr(scz_sm["pvalue"].values)
bg_sm = set(ad_sm.gene_name) & set(scz_sm.gene_name)
ad_sig_sm = set(ad_sm.loc[ad_sm.fdr < 0.05, "gene_name"]) & bg_sm
scz_sig_sm = set(scz_sm.loc[scz_sm.fdr < 0.05, "gene_name"]) & bg_sm
shared_sm = ad_sig_sm & scz_sig_sm
assert len(shared_sm) == 115, "overlap drifted from canonical 115 (sig counts pre-background-restriction are 484/2185)"
results.append(report("S-MultiXcan", bg_sm, ad_sig_sm, scz_sig_sm, shared_sm))

pd.DataFrame(results).to_csv(f"{ROOT}/results/twas/twas_overlap_hypergeometric.tsv", sep="\t", index=False)
print("Saved: results/twas/twas_overlap_hypergeometric.tsv")

# 12d replaces the S-PrediXcan row of that file by the brain-only result. The result with whole blood
# (Methods 2.12) is kept here.
blood = dict(results[0], method="S-PrediXcan_with_whole_blood_14tissue")
pd.DataFrame([blood]).to_csv(f"{ROOT}/results/twas/twas_overlap_hypergeometric_with_whole_blood.tsv", sep="\t", index=False)
print("Saved: results/twas/twas_overlap_hypergeometric_with_whole_blood.tsv")
