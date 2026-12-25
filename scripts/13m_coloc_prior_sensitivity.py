#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): sensitivity of PP.H4 to the prior probability of a shared causal variant (p12)
# Manuscript: Sec 2.4, 3.5; Table 2
# Run on: Local (Windows; Python)
# Main outputs: results/susie_coloc/coloc_prior_sensitivity.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
PP.H4 at p12 = 1e-6 and 5e-5 for every lead SNP with PP.H4 > 0.5 at the default p12 = 1e-5
(the ten lead SNPs of Table 2 since step 2 of 06_susie_coloc.R was added, 2026-12-24).

In coloc.abf the prior p12 enters only the H4 term, as a factor. The posterior at another p12
therefore follows from the posteriors at the default value, without the summary statistics:

    PP.H4(p12') = k * PP.H4 / (k * PP.H4 + 1 - PP.H4),    k = p12' / p12

The script checks this against the values that coloc.abf itself returned at p12 = 5e-5
(column H4_sens of coloc_H4_candidates.tsv, written by 06_susie_coloc.R).
"""
import pandas as pd

ROOT = "C:/AD_Schizo"
DIR = f"{ROOT}/results/susie_coloc"
P12_DEFAULT = 1e-5
P12_OTHER = (1e-6, 5e-5)

d = pd.read_csv(f"{DIR}/coloc_H4_candidates.tsv", sep="\t")
out = d[["lead_snp", "chr", "locus_start", "locus_stop", "source"]].copy()
out["PP.H4_p12_1e-05"] = d.H4
for p in P12_OTHER:
    k = p / P12_DEFAULT
    out[f"PP.H4_p12_{p:.0e}"] = k * d.H4 / (k * d.H4 + 1 - d.H4)
assert (out["PP.H4_p12_5e-05"] - d.H4_sens).abs().max() < 1e-6, "differs from coloc.abf at p12 = 5e-5"
out = out.sort_values(["chr", "locus_start"])
print(out.round(3).to_string(index=False))
out.to_csv(f"{DIR}/coloc_prior_sensitivity.tsv", sep="\t", index=False, float_format="%.6g", lineterminator="\n")
