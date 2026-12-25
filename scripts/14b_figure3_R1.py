# -*- coding: utf-8 -*-
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 16 (Figures): Figure 3 (R1): MAGMA, colocalization and SMR across chr17q21.31
# Manuscript: Figure 3
# Run on: Local (Windows; Python)
# Main outputs: Manuscript/Figures/Main/Figure3_17q21_R1.{png,tif,pdf}
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""Figure 3 (R1): regional sharing at chr17q21.31.
A  MAGMA gene-level -log10 P (MAPT, CRHR1, KANSL1), unchanged from v5.
B  Colocalization PP.H4: original lead-SNP windows (results/susie_coloc), the HapMap3 variants
   harmonized against the UK Biobank reference, and after conditioning on the H1/H2 inversion
   tag rs8070723 (results/mapt_r1). coloc.abf does not use LD; the third bar differs from the
   first two in the variant set, not in the LD reference (label corrected in R1, 2026-12-15).
C  SMR across the region: best P_SMR per gene (eQTL or sQTL, Brain Cortex) for every gene
   passing the Bonferroni threshold (0.05/120) in either trait; MAPT highlighted.
Writes Manuscript/Figures/Main/Figure3_17q21_R1.{png,tif,pdf}."""
import csv, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

REPO = "C:/AD_Schizo"
OUT = f"{REPO}/Manuscript/Figures/Main"
SURFACE, INK, INK2, MUTED, GRID, BASE = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
BLUE, AQUA, VIOLET, GREYV = "#2a78d6", "#1baf7a", "#4a3aa7", "#b9b4dc"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"],
                     "text.color": INK, "axes.edgecolor": BASE, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "figure.facecolor": "white",
                     "axes.facecolor": "white", "savefig.facecolor": "white"})
THR = 0.05 / 120


def style(ax, grid="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(BASE)
    ax.grid(axis=grid, color=GRID, linewidth=0.8, zorder=0); ax.set_axisbelow(True); ax.tick_params(length=0)


def rd(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# data
magma = {g["gene"]: g for g in rd(f"{REPO}/results/magma/shared_genes.tsv")}
D = rd(f"{REPO}/results/mapt_r1/D_conditional_H1H2_tag.tsv")[0]
C = rd(f"{REPO}/results/mapt_r1/C_coloc_abf_ukb.tsv")[0]
H4 = {r["lead_snp"]: float(r["H4"]) for r in rd(f"{REPO}/results/susie_coloc/coloc_H4_candidates.tsv")}
best = {}
for trait in ("AD", "SCZ"):
    for suf in ("", "_sQTL"):
        for r in rd(f"{REPO}/results/smr_heidi/{trait}_17q21_GRN_UBTF{suf}.smr"):
            try:
                p = float(r["p_SMR"])
            except ValueError:
                continue
            g = r["Gene"]
            if p < best.get((g, trait), 1.0):
                best[(g, trait)] = p
genes = sorted({g for (g, t), p in best.items() if p < THR},
               key=lambda g: -max(-math.log10(best.get((g, "AD"), 1)), -math.log10(best.get((g, "SCZ"), 1))))

fig = plt.figure(figsize=(11.5, 4.6), dpi=300)
gs = GridSpec(1, 3, width_ratios=[1.0, 1.15, 1.7], wspace=0.42, figure=fig)

# A
ax = fig.add_subplot(gs[0])
mg = ["MAPT", "CRHR1", "KANSL1"]; x = range(len(mg)); w = 0.36
ax.bar([i - w / 2 for i in x], [-math.log10(float(magma[g]["gene_p_ad"])) for g in mg], width=w, color=BLUE, label="AD", zorder=3)
ax.bar([i + w / 2 for i in x], [-math.log10(float(magma[g]["gene_p_scz"])) for g in mg], width=w, color=AQUA, label="SCZ", zorder=3)
ax.axhline(-math.log10(2.5e-6), color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
ax.set_xticks(list(x)); ax.set_xticklabels(mg, fontsize=9); ax.set_ylim(0, 9.6)
ax.set_ylabel("−log₁₀(P)", fontsize=9.5); ax.set_title("A. MAGMA gene-level", fontsize=10, weight="bold", loc="left")
style(ax); ax.legend(frameon=False, fontsize=8, loc="upper left")

# B
ax = fig.add_subplot(gs[1])
lab = ["rs2532240", "rs382362", "HapMap3\nvariants", "Cond. on\nrs8070723"]
val = [H4["rs2532240"], H4["rs382362"], float(C["PP.H4"]), float(D["coloc_PP.H4_after_conditioning"])]
cols = [VIOLET, VIOLET, VIOLET, GREYV]
bars = ax.bar(range(4), val, width=0.6, color=cols, zorder=3)
for b, v in zip(bars, val):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.02, (f"{v:.3f}" if v > 0.99 else f"{v:.2f}"), ha="center", va="bottom", fontsize=8.5, color=INK2)
ax.axhline(0.8, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
ax.set_xticks(range(4)); ax.set_xticklabels(lab, fontsize=8); ax.set_ylim(0, 1.08)
ax.set_ylabel("PP.H4", fontsize=9.5); ax.set_title("B. Colocalization", fontsize=10, weight="bold", loc="left")
style(ax)

# C
ax = fig.add_subplot(gs[2])
y = list(range(len(genes)))[::-1]; h = 0.38
ad = [-math.log10(best.get((g, "AD"), 1)) for g in genes]
sc = [-math.log10(best.get((g, "SCZ"), 1)) for g in genes]
ax.barh([v + h / 2 for v in y], ad, height=h, color=BLUE, label="AD", zorder=3)
ax.barh([v - h / 2 for v in y], sc, height=h, color=AQUA, label="SCZ", zorder=3)
ax.axvline(-math.log10(THR), color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
ax.text(-math.log10(THR) + 0.1, -0.95, "Bonferroni (120 tests)", fontsize=8, color=INK2, va="center")
ax.set_yticks(y); ax.set_yticklabels(genes, fontsize=8.5, color=INK)
for t in ax.get_yticklabels():
    if t.get_text() == "MAPT":
        t.set_fontweight("bold")
ax.set_xlabel("−log₁₀(P_SMR), best probe per gene", fontsize=9)
ax.set_title("C. SMR across the inversion region", fontsize=10, weight="bold", loc="left")
ax.set_ylim(-1.4, len(genes) - 0.4)
style(ax, grid="x"); ax.legend(frameon=False, fontsize=8, loc="lower right", bbox_to_anchor=(1.0, 0.04))

fig.suptitle("Regional sharing at chr17q21.31 (H1/H2 inversion region)", fontsize=11.5, weight="bold", x=0.01, ha="left", y=1.01)
for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/Figure3_17q21_R1.{ext}", dpi=300, bbox_inches="tight")
from PIL import Image
fig.savefig(f"{OUT}/tmp_600.png", dpi=600, bbox_inches="tight")
Image.open(f"{OUT}/tmp_600.png").convert("RGB").save(f"{OUT}/Figure3_17q21_R1.tif", dpi=(600, 600), compression="tiff_lzw")
os.remove(f"{OUT}/tmp_600.png")
print("genes in C:", genes)
