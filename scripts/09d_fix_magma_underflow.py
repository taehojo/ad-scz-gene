# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): Fixes floating-point underflow in a legacy Sidak-proxy gene P column (not used for the reported gene set)
# Manuscript: -
# Run on: Local (Windows; Python)
# Main outputs: results/magma/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Step 09d: Fix floating-point underflow in the Sidak-proxy gene_p column.
09_magma_fuma.R computed gene_p = 1 - (1-min_snp_p)^n_snps directly; when
min_snp_p is smaller than ~1e-16, "1 - min_snp_p" rounds to exactly 1.0 in
double precision, so any power of it is also exactly 1.0, giving gene_p = 0
exactly (destroying rank information among the most significant genes).
Recompute using the numerically stable form gene_p = -expm1(n_snps * log1p(-min_snp_p)),
which keeps log1p/expm1 accurate near zero and avoids the cancellation.
"""
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path("C:/AD_Schizo")
MAGMA = ROOT / "results" / "magma"

for trait in ["AD", "SCZ"]:
    f = MAGMA / f"{trait}_gene_pval.tsv"
    df = pd.read_csv(f, sep="\t")
    old_zero = (df["gene_p"] == 0).sum()
    new_gene_p = -np.expm1(df["n_snps"].values * np.log1p(-df["min_snp_p"].values))
    df["gene_p_fixed"] = new_gene_p
    n_changed = (df["gene_p"] != df["gene_p_fixed"]).sum()
    print(f"{trait}: {old_zero} genes had gene_p==0 exactly; "
          f"{n_changed} genes' value changed after fix; "
          f"new min nonzero gene_p = {new_gene_p[new_gene_p>0].min():.3e}, "
          f"smallest fixed value overall = {new_gene_p.min():.3e}")
    df["gene_p"] = df["gene_p_fixed"]
    df = df.drop(columns=["gene_p_fixed"])
    df = df.sort_values("gene_p")
    df.to_csv(f, sep="\t", index=False)
    print(f"  saved corrected {f}")
