# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 10 (Cell-type heritability): R1: human single-cell reference (HPA) MAGMA gene-property analysis
# Manuscript: Sec 3.9; Table S16
# Run on: Local (Windows; Python)
# Main outputs: results/sc_ldsc/R1_human_hpa_magma_celltype.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""10e_human_celltype_magma.py  (R1 revision, Reviewer #1 comment 8; 2026-12-10)

Human single-cell reference for the cell-type analysis. The primary S-LDSC analysis used
mouse (Zeisel 2018 / Bryois 2020) marker sets; here we test human brain cell types from the
Human Protein Atlas single-cell-type atlas (rna_single_cell_type.tsv, nCPM per gene per
cell type; brain populations derived from human single-nucleus data) with MAGMA gene-property
analysis (FUMA cell-type approach; Watanabe et al. 2019):
    covariate = log2(nCPM+1) in the cell type, conditioning on the mean log2(nCPM+1) across
    all brain cell types ("Average"), one-sided (greater), per trait, BH-FDR across cell types.
Then compares AD vs SCZ per cell type using the per-trait gene-property Z (beta/se of
standardized effect) with an independent-sample difference test.
Output: results/sc_ldsc/R1_human_hpa_magma_celltype.tsv
"""
import gzip, subprocess, os
import numpy as np, pandas as pd
from scipy.stats import norm

ROOT = "C:/AD_Schizo"
OUT = f"{ROOT}/results/sc_ldsc/hpa_magma"; os.makedirs(OUT, exist_ok=True)
MAGMA = f"{ROOT}/tools/magma/magma.exe"
BRAIN = ["microglia", "brain excitatory neurons", "brain inhibitory neurons", "astrocytes",
         "oligodendrocytes", "oligodendrocyte progenitor cells", "other brain neurons",
         "bergmann glia", "ependymal cells", "choroid plexus epithelial cells"]

hpa = pd.read_csv(f"{ROOT}/reference/rna_single_cell_type.tsv", sep="\t")
hpa = hpa[hpa["Cell type"].isin(BRAIN)]
mat = hpa.pivot_table(index="Gene", columns="Cell type", values="nCPM", aggfunc="mean")
mat = np.log2(mat + 1)

# Ensembl -> Entrez via NCBI gene_info
ens2ent = {}
with gzip.open(f"{ROOT}/reference/Homo_sapiens.gene_info.gz", "rt") as f:
    next(f)
    for line in f:
        x = line.rstrip("\n").split("\t")
        for xr in x[5].split("|"):
            if xr.startswith("Ensembl:"):
                ens2ent.setdefault(xr[8:], x[1])
mat.index = [ens2ent.get(g) for g in mat.index]
mat = mat[mat.index.notna()]
mat = mat.groupby(level=0).mean()
mat["Average"] = mat[BRAIN].mean(axis=1)
mat.columns = [c.replace(" ", "_") for c in mat.columns]
cov = f"{OUT}/hpa_brain_log2ncpm.txt"
mat.index.name = "GENE"
mat.to_csv(cov, sep="\t")
print(f"covariate genes: {len(mat):,}")

rows = []
for trait in ("AD", "SCZ"):
    out = f"{OUT}/{trait}_hpa"
    cmd = [MAGMA, "--gene-results", f"{ROOT}/results/magma/{trait}_genes.genes.raw",
           "--gene-covar", cov, "--model", "condition-hide=Average", "direction=greater",
           "--out", out]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:]); raise SystemExit(1)
    g = pd.read_csv(out + ".gsa.out.txt", sep=r"\s+", comment="#")
    g["trait"] = trait
    rows.append(g)
res = pd.concat(rows)
res = res.rename(columns={"VARIABLE": "cell_type"})
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1); q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1); return out
res["FDR_within_trait"] = res.groupby("trait")["P"].transform(lambda s: bh(s.values))
w = res.pivot(index="cell_type", columns="trait", values=["BETA_STD", "SE", "BETA", "P", "FDR_within_trait"])
w.columns = [f"{a}_{b}" for a, b in w.columns]
# difference in standardized gene-property effect, scaled by each trait's own SE
w["z_diff_beta_std"] = (w.BETA_STD_AD - w.BETA_STD_SCZ) / np.sqrt(
    (w.SE_AD * w.BETA_STD_AD / w.BETA_AD) ** 2 + (w.SE_SCZ * w.BETA_STD_SCZ / w.BETA_SCZ) ** 2)
w["p_diff"] = 2 * norm.sf(np.abs(w.z_diff_beta_std)); w["fdr_diff"] = bh(w.p_diff.values)
w = w.reset_index().sort_values("z_diff_beta_std", ascending=False)
w.to_csv(f"{ROOT}/results/sc_ldsc/R1_human_hpa_magma_celltype.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(w[["cell_type", "BETA_STD_AD", "P_AD", "FDR_within_trait_AD", "BETA_STD_SCZ", "P_SCZ",
         "FDR_within_trait_SCZ", "z_diff_beta_std", "fdr_diff"]].round(5).to_string(index=False))
