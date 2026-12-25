# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): Regional association plots before/after H1/H2 conditioning
# Manuscript: Figure S2
# Run on: Local (Windows; Python)
# Main outputs: figures/FigureS2_chr17q21_regional.{tif,pdf,png}
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""13k_plot_mapt_region.py -- regional association plots for chr17q21.31 (R1, Reviewer #1 c2).
Panels: AD, SCZ (-log10 P, GRCh37; colored by r2 with H1/H2 tag rs8070723 from UKB LD),
        then both traits conditional on rs8070723 (HapMap3 SNPs), then a gene track.
Output: figures/FigureS2_chr17q21_regional.{tif,pdf}  (600 dpi TIFF)
"""
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap

ROOT = "C:/AD_Schizo"
D = f"{ROOT}/results/mapt_r1"
A = pd.read_csv(f"{D}/E_regional_AD.tsv", sep="\t")
S = pd.read_csv(f"{D}/E_regional_SCZ.tsv", sep="\t")
C = pd.read_csv(f"{D}/E_conditional_hm3.tsv", sep="\t")
# gene positions (NCBI build 37) from the MAGMA output, whose gene windows are the gene body +-10 kb
genes = pd.read_csv(f"{ROOT}/results/magma/AD_genes.genes.out.txt", sep=r"\s+", usecols=["GENE", "CHR", "START", "STOP"])
sym = pd.read_csv(f"{ROOT}/results/magma/AD_gene_pval.tsv", sep="\t", usecols=["gene", "ensembl"])   # column "ensembl" holds the Entrez ID
genes = genes.merge(sym, left_on="GENE", right_on="ensembl")
genes = pd.DataFrame({"chr": genes.CHR, "start": genes.START + 10000, "stop": genes.STOP - 10000, "sym": genes.gene})
LO, HI = 40.9e6, 45.4e6
genes = genes[(genes.chr.astype(str) == "17") & (genes.stop > LO) & (genes.start < HI)]
show = ["GRN", "PLEKHM1", "CRHR1", "MAPT", "KANSL1", "LRRC37A", "ARL17B", "NSF", "WNT3", "ITGA2B", "BRCA1", "NMT1", "GOSR2", "HEXIM1"]
genes = genes[genes.sym.isin(show)]
assert sorted(genes.sym) == sorted(show), set(show) - set(genes.sym)

bins = [-0.01, 0.2, 0.4, 0.6, 0.8, 1.01]
cols = ["#2b4c8c", "#64a6d9", "#3cb371", "#f0a030", "#d7301f"]
cmap, norm = ListedColormap(cols), BoundaryNorm(bins, len(cols))
TAG_POS = 44081064

# all four panels share one column of the grid, so that a position is at the same place in each; color bar in the second column
fig = plt.figure(figsize=(7.4, 9.6))
gs = fig.add_gridspec(4, 2, height_ratios=[3, 3, 2.2, 1.3], width_ratios=[1, 0.028], hspace=0.22, wspace=0.03)
axes = [fig.add_subplot(gs[0, 0])]
axes += [fig.add_subplot(gs[k, 0], sharex=axes[0]) for k in (1, 2, 3)]
for a in axes[:3]:
    a.tick_params(labelbottom=False)

def panel(ax, df, title):
    df = df.copy(); df["lp"] = -np.log10(df.p.clip(lower=1e-300))
    gray = df[df.r2_tag.isna()]
    ax.scatter(gray.pos37 / 1e6, gray.lp, s=4, c="#c8c8c8", lw=0, label="not in UKB HM3 LD panel")
    col = df[df.r2_tag.notna()]
    sc = ax.scatter(col.pos37 / 1e6, col.lp, s=9, c=col.r2_tag, cmap=cmap, norm=norm, lw=0)
    ax.axhline(-np.log10(5e-8), ls="--", c="k", lw=0.6)
    ax.axvline(TAG_POS / 1e6, c="purple", lw=0.6, ls=":")
    ax.set_ylabel("−log$_{10}$ P"); ax.set_title(title, loc="left", fontsize=9)
    return sc

sc = panel(axes[0], A, "A  AD (Bellenguez et al.)")
panel(axes[1], S, "B  SCZ (Trubetskoy et al.)")
for ax in axes[:2]:
    ax.text(TAG_POS / 1e6 - 0.02, ax.get_ylim()[1] * 0.93, "rs8070723 (H1/H2 tag)", color="purple", fontsize=7.5, ha="right")

ax = axes[2]
for trait, mk, c in [("AD", "o", "#2a78d6"), ("SCZ", "s", "#1baf7a")]:
    d = C[C.trait == trait]
    ax.scatter(d.pos / 1e6, -np.log10(d.p_cond.clip(lower=1e-300)), s=7, marker=mk, c=c, lw=0, label=f"{trait} | rs8070723")
ax.axhline(-np.log10(5e-8), ls="--", c="k", lw=0.6)
ax.set_ylabel("−log$_{10}$ P$_{cond}$"); ax.legend(fontsize=7, frameon=False, loc="upper left")
ax.set_title("C  Conditional on the H1/H2 tag rs8070723 (HapMap3 SNPs, UKB LD)", loc="left", fontsize=9)

ax = axes[3]
ax.set_ylim(-0.5, 2.5); ax.set_yticks([])
ax.set_title("D  Genes", loc="left", fontsize=9)
for i, (_, g) in enumerate(genes.sort_values("start").iterrows()):
    y = i % 3 * 0.8
    ax.plot([g.start / 1e6, g.stop / 1e6], [y, y], lw=3, c="#444")
    ax.text((g.start + g.stop) / 2e6, y + 0.25, g.sym, fontsize=6.5, ha="center", style="italic")
ax.axvspan(43.6, 44.9, color="purple", alpha=0.06)
ax.text(43.62, 2.2, "H1/H2 inversion (approx.)", fontsize=6.5, color="purple")
ax.set_xlabel("Chromosome 17 position (Mb, GRCh37)"); ax.set_xlim(LO / 1e6, HI / 1e6)

cb = fig.colorbar(sc, cax=fig.add_subplot(gs[0:2, 1]), ticks=[0.1, 0.3, 0.5, 0.7, 0.9])
cb.ax.set_yticklabels(["<0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", ">0.8"], fontsize=7)
cb.set_label("r$^2$ with rs8070723 (UKB EUR)", fontsize=8)
from PIL import Image
stem = f"{ROOT}/figures/FigureS2_chr17q21_regional"
fig.savefig(f"{stem}.pdf", dpi=600, bbox_inches="tight")
fig.savefig(f"{stem}.png", dpi=600, bbox_inches="tight")
Image.open(f"{stem}.png").convert("RGB").save(f"{stem}.tif", dpi=(600, 600), compression="tiff_lzw")
print("saved")
