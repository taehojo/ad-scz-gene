#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): Hypergeometric test of the 29-gene AD-SCZ overlap
# Manuscript: Sec 3.4
# Run on: Local (Windows; Python)
# Main outputs: results/magma/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
09h_magma_29gene_enrichment.py
Hypergeometric enrichment test for the 29-gene AD-SCZ MAGMA overlap.

Added 2026-08-02 in response to an internal pre-submission review: the manuscript's
headline 29-gene intersection (171 AD-significant genes x 632 SCZ-significant genes,
out of ~18,200 tested per trait) never had a formal enrichment test against chance,
unlike the analogous TWAS 124-gene overlap (which already has a hypergeometric test,
see 12c_twas_overlap_hypergeometric.py).

Universe = genes tested (i.e., assigned a MAGMA gene_p) in BOTH the AD and SCZ runs,
since a gene must be eligible for significance in both traits to be a candidate for
the shared-gene intersection.
"""
import pandas as pd
from scipy.stats import hypergeom

MAGMA_DIR = "C:/AD_Schizo/results/magma"
P_THRESH = 2.5e-6

ad = pd.read_csv(f"{MAGMA_DIR}/AD_gene_pval.tsv", sep="\t")
scz = pd.read_csv(f"{MAGMA_DIR}/SCZ_gene_pval.tsv", sep="\t")

ad_genes = set(ad["gene"])
scz_genes = set(scz["gene"])
universe = ad_genes & scz_genes

ad_sig = set(ad[ad["gene_p"] < P_THRESH]["gene"]) & universe
scz_sig = set(scz[scz["gene_p"] < P_THRESH]["gene"]) & universe
overlap = ad_sig & scz_sig

N = len(universe)
K = len(ad_sig)
n = len(scz_sig)
x = len(overlap)

expected = K * n / N
fold = x / expected
p_val = hypergeom.sf(x - 1, N, K, n)

ad_only_not_in_universe = (set(ad[ad["gene_p"] < P_THRESH]["gene"]) - universe)

print(f"Universe (tested in both AD and SCZ MAGMA runs): {N}")
print(f"AD-significant genes in universe (P<{P_THRESH:g}): {K}")
print(f"  (note: {len(ad_only_not_in_universe)} AD-significant gene(s) not tested in SCZ, excluded from universe: {sorted(ad_only_not_in_universe)})")
print(f"SCZ-significant genes in universe: {n}")
print(f"Observed overlap: {x}")
print(f"Expected overlap by chance: {expected:.2f}")
print(f"Fold enrichment: {fold:.2f}")
print(f"Hypergeometric P (X >= {x}): {p_val:.4e}")

out = pd.DataFrame([{
    "universe_N": N, "AD_sig_K": K, "SCZ_sig_n": n, "observed_overlap": x,
    "expected_overlap": round(expected, 3), "fold_enrichment": round(fold, 3),
    "hypergeometric_P": p_val,
}])
out.to_csv(f"{MAGMA_DIR}/shared_gene_analysis/29gene_hypergeometric_enrichment.tsv", sep="\t", index=False)
print(f"\nSaved to {MAGMA_DIR}/shared_gene_analysis/29gene_hypergeometric_enrichment.tsv")
