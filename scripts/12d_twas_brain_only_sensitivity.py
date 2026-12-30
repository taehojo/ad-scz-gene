# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (TWAS): S-PrediXcan FDR and shared genes restricted to the 13 brain tissues (the reported analysis: 144 shared genes); writes the canonical files
# Manuscript: Sec 2.6, 3.7; Table S2
# Run on: Local (Windows; Python)
# Main outputs: results/twas/twas_shared_genes.tsv, twas_overlap_hypergeometric.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
12d_twas_brain_only_sensitivity.py

S-PrediXcan results for the 13 GTEx v8 brain tissues, the analysis reported in the paper
(Sections 2.6 and 3.7). The S-PrediXcan run of 12a_twas_spredixcan.py also includes whole blood
and computes FDR over all 14 tissues. This script takes the rows of the 13 brain tissues from
results/twas/spredixcan_all.tsv.gz and computes FDR, the shared genes and the hypergeometric test
again. S-MultiXcan in 12a uses only the brain tissues, so its results stay as they are.

2026-12-24: counts after the correction of the variant IDs in 12a (before it in brackets):
144 shared genes in the 13 brain tissues (105), 167 with whole blood (124), 115 for S-MultiXcan (87).
"""
import pandas as pd
import numpy as np
from scipy.stats import hypergeom

ROOT = "C:/AD_Schizo"
RESULTS = f"{ROOT}/results/twas"

BRAIN_TISSUES = [
    "Brain_Amygdala", "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Caudate_basal_ganglia", "Brain_Cerebellar_Hemisphere",
    "Brain_Cerebellum", "Brain_Cortex", "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus", "Brain_Hypothalamus",
    "Brain_Nucleus_accumbens_basal_ganglia", "Brain_Putamen_basal_ganglia",
    "Brain_Spinal_cord_cervical_c-1", "Brain_Substantia_nigra",
]
assert len(BRAIN_TISSUES) == 13

def bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    idx = np.argsort(pvals)
    ranked = np.empty(n)
    ranked[idx] = np.arange(1, n + 1)
    fdr = pvals * n / ranked
    fdr_adj = np.minimum.accumulate(fdr[idx][::-1])[::-1]
    fdr[idx] = fdr_adj
    return np.clip(fdr, 0, 1)

all_sp = pd.read_csv(f"{RESULTS}/spredixcan_all.tsv.gz", sep="\t", compression="gzip")
brain = all_sp[all_sp.tissue.isin(BRAIN_TISSUES)].copy()
print(f"Rows: all={len(all_sp)}, brain-only={len(brain)}")

sig = {}
best_tables = {}
for trait in ["AD", "SCZ"]:
    sub = brain[brain.trait == trait].dropna(subset=["pvalue"]).copy()
    sub["fdr"] = bh_fdr(sub["pvalue"].values)
    best = sub.sort_values("pvalue").groupby("gene_name").first().reset_index()
    best_tables[trait] = best
    sig[trait] = set(best.loc[best.fdr < 0.05, "gene_name"])
    print(f"  {trait}: {len(sig[trait])} FDR<5% genes (brain-only, best-tissue-per-gene)")

shared = sig["AD"] & sig["SCZ"]
print(f"Shared TWAS hits (FDR<5% both, brain-only): {len(shared)}")

magma_f = f"{ROOT}/results/magma/shared_gene_analysis/01_shared_genes_annotated.tsv"
magma = set(pd.read_csv(magma_f, sep="\t")["gene"])
overlap = shared & magma
print(f"Overlap with MAGMA {len(magma)} genes (brain-only TWAS): {len(overlap)}: {sorted(overlap)}")

# Which genes drop out of the all-tissue set when Whole_Blood is excluded
all_sig = {}
for trait in ["AD", "SCZ"]:
    sub = all_sp[all_sp.trait == trait].dropna(subset=["pvalue"]).copy()
    sub["fdr"] = bh_fdr(sub["pvalue"].values)
    best = sub.sort_values("pvalue").groupby("gene_name").first().reset_index()
    all_sig[trait] = set(best.loc[best.fdr < 0.05, "gene_name"])
shared_all = all_sig["AD"] & all_sig["SCZ"]
dropped = shared_all - shared
print(f"\nGenes in the all-14-tissue shared set (n={len(shared_all)}) but NOT in the brain-only set: {len(dropped)}")
print(sorted(dropped))
dropped_in_magma_overlap = dropped & magma
print(f"Of those, in the MAGMA-29 overlap: {sorted(dropped_in_magma_overlap)}")

# Hypergeometric enrichment, brain-only, background = genes tested in both traits (brain tissues)
bg = set(best_tables["AD"].gene_name) & set(best_tables["SCZ"].gene_name)
ad_sig_bg = sig["AD"] & bg
scz_sig_bg = sig["SCZ"] & bg
shared_bg = ad_sig_bg & scz_sig_bg
M, n, N, k = len(bg), len(ad_sig_bg), len(scz_sig_bg), len(shared_bg)
expected = n * N / M
enrichment = k / expected
p = hypergeom.sf(k - 1, M, n, N)
print(f"\n=== S-PrediXcan, brain-only (13 tissues) ===")
print(f"  background (tested in both traits): {M}")
print(f"  AD-sig (FDR<5%, within background): {n}")
print(f"  SCZ-sig (FDR<5%, within background): {N}")
print(f"  observed overlap: {k}")
print(f"  expected by chance: {expected:.2f}")
print(f"  enrichment: {enrichment:.2f}x")
print(f"  hypergeometric p: {p:.3e}")

pd.DataFrame([dict(method="S-PrediXcan_brain_only_13tissue", background_M=M, ad_sig_n=n,
                    scz_sig_N=N, observed_k=k, expected=round(expected, 2),
                    enrichment=round(enrichment, 3), p_value=p)]).to_csv(
    f"{RESULTS}/twas_overlap_hypergeometric_brain_only_sensitivity.tsv", sep="\t", index=False)

# Save the brain-only shared-gene table (same shape as twas_shared_genes.tsv)
rows = []
for trait in ["AD", "SCZ"]:
    sub = brain[brain.trait == trait].dropna(subset=["pvalue"]).copy()
    sub["fdr"] = bh_fdr(sub["pvalue"].values)
    best = sub.sort_values("pvalue").groupby("gene_name").first().reset_index()
    best = best[best["gene_name"].isin(shared)][
        ["gene", "gene_name", "tissue", "zscore", "pvalue", "fdr"]
    ].copy()
    best["trait"] = trait
    rows.append(best)
out = pd.concat(rows).sort_values(["gene", "trait"])
out.to_csv(f"{RESULTS}/twas_shared_genes_brain_only_sensitivity.tsv", sep="\t", index=False)
print(f"\nSaved: twas_overlap_hypergeometric_brain_only_sensitivity.tsv, twas_shared_genes_brain_only_sensitivity.tsv")

# ── Files used downstream ─────────────────────────────────────────────────────
# The 13-brain-tissue analysis above is the one reported in the paper (144 shared genes;
# Section 3.7, Table S2). This block writes it to the file names that the tables and the later
# scripts use. Run order: 12a -> 12c -> 12d.
#   twas_shared_genes.tsv           = the brain-only shared-gene table written above
#   twas_overlap_hypergeometric.tsv = S-PrediXcan row from this script (brain-only)
#                                     + S-MultiXcan row from 12c (brain-only by construction)
out.to_csv(f"{RESULTS}/twas_shared_genes.tsv", sep="\t", index=False)
hyp = pd.read_csv(f"{RESULTS}/twas_overlap_hypergeometric.tsv", sep="\t", dtype=str)   # written by 12c
hyp = pd.concat([
    pd.DataFrame([dict(method="S-PrediXcan", background_M=M, ad_sig_n=n, scz_sig_N=N,
                       observed_k=k, expected=round(expected, 2),
                       enrichment=round(enrichment, 3), p_value=p)]),
    hyp[hyp.method == "S-MultiXcan"]], ignore_index=True)
hyp.to_csv(f"{RESULTS}/twas_overlap_hypergeometric.tsv", sep="\t", index=False)
print("Saved canonical: twas_shared_genes.tsv, twas_overlap_hypergeometric.tsv")
