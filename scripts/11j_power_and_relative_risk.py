#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): cases needed for the cross-trait prediction, and the relative risk of AD implied by the genetic correlation
# Manuscript: Sec 2.12, 3.12, 4
# Run on: Local (Windows; Python); reads only the exported aggregate table
# Main outputs: results/aou/power_and_relative_risk.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Two approximate calculations that put the genetic correlation (rg) in context.

1. Cases needed. Per standard deviation of a score built for trait A, the expected change in the
   liability to trait B is rg * sqrt(h2_B / h2_A) times the change in the liability to A. h2 is the
   SNP heritability on the liability scale. The noncentrality parameter (NCP) of the score's
   own-trait test in All of Us, per case, is therefore multiplied by rg^2 * h2_B / h2_A to
   approximate the NCP of its cross-trait test. This gives the power with the cases available and
   the number of cases needed for 80% power (two-sided 0.05), for each assumed SNP heritability of
   AD. It is an approximation, not the power calculation of Dudbridge (2013):
   - A change in liability is taken to give the same change in log odds for both disorders. This
     factor depends on the prevalence and differs from 1 by about 10-25%.
   - The own-trait signal of the AD score includes the APOE region, which contributes little to rg.
     The power of the AD score is therefore an upper estimate.

2. Relative risk. Under a liability-threshold model with liability correlation
   r = rg * sqrt(h2_SCZ * h2_AD), the risk of AD in people with SCZ is compared with the risk in
   people without SCZ, for a lifetime prevalence of 1% (SCZ) and of 5% or 10% (AD). The calculation
   is repeated with the upper 95% limit of rg and with the largest estimate (cross-trait intercept
   fixed at zero).
"""
import numpy as np
import pandas as pd
from scipy.stats import multivariate_normal, ncx2, norm

ROOT = "C:/AD_Schizo"
RG = 0.0777                      # results/ldsc/AD_SCZ_rg_free_intercept.log (SE 0.0282)
RG_OTHER = [(0.133, "upper 95% limit"),                       # 0.0777 + 1.96 * 0.0282
            (0.168, "cross-trait intercept fixed at zero")]   # results/ldsc, sensitivity analysis
ALPHA, POWER = 0.05, 0.80
K_SCZ, K_AD = 0.01, (0.05, 0.10)
# heritability on the liability scale
H2_SNP_SCZ, H2_SNP_AD = 0.24, (0.05, 0.15)
H2 = [("SNP heritability", H2_SNP_SCZ, h) for h in H2_SNP_AD] + \
     [("twin heritability", 0.80, 0.60), ("twin heritability", 0.80, 0.80)]   # (label, SCZ, AD)

rows = []
t = pd.read_csv(f"{ROOT}/results/aou/cross_prediction_main.tsv", sep="\t")
crit = norm.isf(ALPHA / 2)
need = (crit + norm.isf(1 - POWER)) ** 2
for prs in ("AD", "SCZ"):
    own = t[(t.prs_trait == prs) & (t.outcome == prs)].iloc[0]
    cross = t[(t.prs_trait == prs) & (t.outcome != prs)].iloc[0]
    for h_ad in H2_SNP_AD:
        h2 = {"SCZ": H2_SNP_SCZ, "AD": h_ad}
        slope = RG * np.sqrt(h2[cross.outcome] / h2[prs])
        ncp_per_case = (own.beta / own.se) ** 2 / own.n_case * slope ** 2
        rows.append({"analysis": "cross-trait prediction",
                     "setting": f"{prs} score -> {cross.outcome}; SNP heritability: SCZ {H2_SNP_SCZ}, AD {h_ad}",
                     "cases_analyzed": int(cross.n_case),
                     "power": ncx2.sf(crit ** 2, 1, ncp_per_case * cross.n_case),
                     "cases_for_80pct_power": round(need / ncp_per_case),
                     "OR_per_SD_implied_by_rg": np.exp(slope * own.beta),
                     "rg": RG})
for rg, note in [(RG, "")] + RG_OTHER:
    for label, h_scz, h_ad in H2:
        for k in K_AD:
            r = rg * np.sqrt(h_scz * h_ad)
            both = multivariate_normal.cdf([-norm.isf(K_SCZ), -norm.isf(k)], mean=[0, 0], cov=[[1, r], [r, 1]])
            rows.append({"analysis": "relative risk of AD given SCZ",
                         "setting": f"{label}: SCZ {h_scz}, AD {h_ad}; AD prevalence {k}" + (f"; rg {rg} ({note})" if note else ""),
                         "liability_correlation": r,
                         "relative_risk": (both / K_SCZ) / ((k - both) / (1 - K_SCZ)),
                         "rg": rg})
out = pd.DataFrame(rows)[["analysis", "setting", "cases_analyzed", "power", "cases_for_80pct_power",
                          "OR_per_SD_implied_by_rg", "liability_correlation", "relative_risk", "rg"]]
print(out.round(4).to_string(index=False))
out.to_csv(f"{ROOT}/results/aou/power_and_relative_risk.tsv", sep="\t", index=False, float_format="%.6g", lineterminator="\n")
