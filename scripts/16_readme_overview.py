#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 16 (Figures): Overview picture of the README
# Manuscript: not in the manuscript
# Run on: Local (Windows; Python)
# Main outputs: docs/img/overview.png
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Draws docs/img/overview.png from the released result files:
  A  results/magma/shared_gene_analysis/block_permutation_enrichment_1M.tsv
  B  results/susie_coloc/coloc_H4_candidates.tsv, results/mapt_r1/D_conditional_H1H2_tag.tsv
  C  results/aou/cross_prediction_main.tsv
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, GRAY, LIGHT, INK = "#257de0", "#e07b00", "#9aa1ac", "#d1d4d9", "#1b2230"


def rows(name):
    with open(ROOT / "results" / name, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(15.06, 4.62), dpi=150)

# A: genes significant in both disorders and the permutation null
ax = fig.add_axes([0.079, 0.13, 0.201, 0.78])
names = ["MAGMA", "S-PrediXcan", "S-MultiXcan"]
for y, (name, r) in enumerate(zip(names, rows("magma/shared_gene_analysis/block_permutation_enrichment_1M.tsv"))):
    assert name.split("-")[-1] in r["label"]
    obs, p95, mean, p = float(r["observed_overlap"]), float(r["null_p95"]), float(r["null_mean"]), float(r["empirical_p"])
    ax.barh(y, p95, height=0.12, color=LIGHT, zorder=1)
    ax.plot([mean, mean], [y - 0.21, y + 0.21], color=GRAY, lw=2.5, zorder=2)
    ax.plot(obs, y, "o", ms=12, color=BLUE, zorder=3)
    ax.text(max(obs, p95) + 9, y, f"P = {p:.3f}", va="center", color=INK)
ax.set(yticks=range(3), yticklabels=names, ylim=(2.6, -0.6), xlim=(0, 215), xlabel="Genes significant in both disorders")
ax.set_title("A  Gene overlap vs. chance", loc="left", fontweight="bold", color=INK, fontsize=12.5, pad=12)

# B: colocalization at chr17q21.31
ax = fig.add_axes([0.431, 0.13, 0.215, 0.78])
h4 = {r["lead_snp"]: float(r["H4"]) for r in rows("susie_coloc/coloc_H4_candidates.tsv")}
d = rows("mapt_r1/D_conditional_H1H2_tag.tsv")[0]
val = [h4["rs2532240"], h4["rs382362"], h4["rs199456"], float(d["coloc_PP.H4_after_conditioning"])]
lab = ["rs2532240", "rs382362", "rs199456", "Conditioned\non H1/H2 tag"]
ax.bar(range(4), val, width=0.58, color=[BLUE] * 3 + [ORANGE])
for x, v in enumerate(val):
    ax.text(x, v + 0.02, f"{v:.2f}", ha="center", va="bottom", color=INK)
ax.set(ylim=(0, 1.1), ylabel="Colocalization PP.H4", xlim=(-0.45, 3.5))
ax.set_xticks(range(4), lab, fontsize=9.5)
ax.set_title("B  chr17q21.31 colocalization", loc="left", fontweight="bold", color=INK, fontsize=12.5, pad=12)

# C: polygenic scores in All of Us
ax = fig.add_axes([0.783, 0.13, 0.201, 0.78])
t = {(r["prs_trait"], r["outcome"]): r for r in rows("aou/cross_prediction_main.tsv")}
order = [("AD", "AD"), ("SCZ", "SCZ"), ("AD", "SCZ"), ("SCZ", "AD")]
for y, k in enumerate(order):
    r = t[k]; col = BLUE if k[0] == k[1] else GRAY
    ax.plot([float(r["OR_lo"]), float(r["OR_hi"])], [y, y], color=col, lw=3.4, solid_capstyle="butt")
    ax.plot(float(r["OR"]), y, "o", ms=11, color=col)
    ax.text(2.0, y, f"{float(r['OR']):.2f}", va="center", ha="right", color=INK)
ax.axvline(1, color=INK, ls="--", lw=1.1)
ax.set(yticks=range(4), yticklabels=[f"{a} score \u2192 {b}" for a, b in order], ylim=(3.6, -0.6), xlim=(0.8, 2.0),
       xlabel="Odds ratio per SD (95% CI)")
ax.set_title("C  Polygenic scores in All of Us", loc="left", fontweight="bold", color=INK, fontsize=12.5, pad=12)

out = ROOT / "docs" / "img" / "overview.png"
fig.savefig(out)
print("Saved:", out.relative_to(ROOT))
