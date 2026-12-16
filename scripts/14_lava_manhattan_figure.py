#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 05 (Local genetic correlation): Draws Figure 1 from the LAVA results
# Manuscript: Figure 1
# Run on: Local (Windows; Python)
# Main outputs: Manuscript/Figures/Main/Figure1_LAVA_manhattan.png and .tif
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
14_lava_manhattan_figure.py

Draws Figure 1 from results/lava/LAVA_local_rg_all.tsv (script 05): -log10(P) of the local
genetic correlation of every block that was tested, by genomic position. The Bonferroni
threshold is 0.05 divided by the number of bivariate tests, read from the file. The blocks
that reach it are colored by the sign of rho and labelled with the text given for them in
GENE_LABELS below (a position, or a positional candidate gene chosen by the authors):
when the LAVA results change, GENE_LABELS must be revised, and the script stops if a
significant block has no label.

R1 (2026-12-15): redrawn from the rerun with the GRCh37 LD blocks of Berisa & Pickrell; the
script now also writes the TIFF used for submission (2850 x 1260 pixels, 300 dpi, LZW).
"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = r"C:\AD_Schizo"

# GRCh37 chromosome lengths (bp), chr1-22
CHR_LEN = {
    1: 249250621, 2: 243199373, 3: 198022430, 4: 191154276, 5: 180915260,
    6: 171115067, 7: 159138663, 8: 146364022, 9: 141213431, 10: 135534747,
    11: 135006516, 12: 133851895, 13: 115169878, 14: 107349540, 15: 102531392,
    16: 90354753, 17: 81195210, 18: 78077248, 19: 59128983, 20: 63025520,
    21: 48129895, 22: 51304566,
}

# Cumulative offset for each chromosome's start on the concatenated x-axis
offset = {}
cum = 0
for c in range(1, 23):
    offset[c] = cum
    cum += CHR_LEN[c]
GENOME_LEN = cum

# ---------------------------------------------------------------------
# Load results
# ---------------------------------------------------------------------
rows = []
n_entered_bivariate = 0
with open(f"{ROOT}/results/lava/LAVA_local_rg_all.tsv", encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        n_entered_bivariate += 1
        if r["p"] in ("", "NA"):
            continue  # LAVA returned no estimate for this block; it is not plotted but counts as a test
        rows.append({
            "chr": int(r["CHR"]),
            "start": int(r["START"]),
            "stop": int(r["STOP"]),
            "rho": float(r["rho"]),
            "p": float(r["p"]),
        })

# Bonferroni denominator = all blocks that entered bivariate testing, as in the manuscript,
# including a block for which LAVA returned no P value.
p_bonf = 0.05 / n_entered_bivariate
print(f"Loaded {len(rows)} plottable loci (of {n_entered_bivariate} tested); "
      f"Bonferroni threshold = {p_bonf:.3e}")

for r in rows:
    mid = (r["start"] + r["stop"]) / 2
    r["x"] = offset[r["chr"]] + mid
    r["neglogp"] = -__import__("math").log10(r["p"])

sig = [r for r in rows if r["p"] < p_bonf]
nonsig = [r for r in rows if r["p"] >= p_bonf]
print(f"Significant loci: {len(sig)}")

# Gene labels of the significant blocks, keyed by (chromosome, block start), and the position of
# each label relative to its point: (x offset as a fraction of the genome, y offset in -log10 P units).
GENE_LABELS = {
    # R1 rerun (2026-12-16): one significant block; it is labelled by position, because no
    # candidate gene is named for it in the manuscript
    (6, 112345014): "chr6:112.3–114.2 Mb",
}
LABEL_OFFSETS = {
    (6, 112345014): (0.045, 0.35),
}
missing = [(r["chr"], r["start"]) for r in sig if (r["chr"], r["start"]) not in GENE_LABELS]
if missing:
    raise SystemExit("significant block(s) without a label in GENE_LABELS: %s" % missing)

def label_for(r):
    return GENE_LABELS.get((r["chr"], r["start"]))

# ---------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]

fig, ax = plt.subplots(figsize=(19, 8.4), dpi=150)
fig.patch.set_facecolor("#fbfaf7")
ax.set_facecolor("#fbfaf7")

# Non-significant points, alternating grey shading by chromosome
COL_DARK = "#6b6b63"
COL_LIGHT = "#c9c6ba"
for r in nonsig:
    color = COL_DARK if r["chr"] % 2 == 1 else COL_LIGHT
    ax.scatter(r["x"], r["neglogp"], s=22, color=color, alpha=0.75,
               linewidths=0, zorder=2)

# Significant points: blue if rho>0, red if rho<0
COL_BLUE = "#2f6fb2"
COL_RED = "#c0392b"
for r in sig:
    color = COL_BLUE if r["rho"] > 0 else COL_RED
    ax.scatter(r["x"], r["neglogp"], s=170, color=color,
               edgecolors="white", linewidths=1.3, zorder=5)

# Bonferroni line
import math
neglog_bonf = -math.log10(p_bonf)
ax.axhline(neglog_bonf, color="black", linestyle="--", linewidth=1.4, zorder=3)
ax.text(GENOME_LEN * 0.985, neglog_bonf + 0.12,
        f"Bonferroni (P={p_bonf:.2g})".replace("e-0", "e-"),
        ha="right", va="bottom", fontsize=12, color="#333333")

# Gene labels with leader lines (simple offset-up-and-right placement,
# alternating sides to reduce overlap, matching original figure's look)
for r in sig:
    lbl = label_for(r)
    if lbl is None:
        continue
    fx, dy = LABEL_OFFSETS.get((r["chr"], r["start"]), (0, 0.4))
    tx, ty = r["x"] + fx * GENOME_LEN, r["neglogp"] + dy
    ax.annotate(lbl, xy=(r["x"], r["neglogp"]), xytext=(tx, ty),
                fontsize=13, color="#333333",
                arrowprops=dict(arrowstyle="-", color="#999999", lw=0.9),
                ha="center", va="bottom" if dy >= 0 else "top", zorder=6)

# Chromosome axis ticks/labels at chromosome midpoints
xticks, xlabels = [], []
for c in range(1, 23):
    mid = offset[c] + CHR_LEN[c] / 2
    xticks.append(mid)
    xlabels.append(str(c))
ax.set_xticks(xticks)
ax.set_xticklabels(xlabels, fontsize=12)
ax.set_xlim(-GENOME_LEN * 0.005, GENOME_LEN * 1.005)

ax.set_ylim(-0.15, max(r["neglogp"] for r in rows) + 0.9)
ax.set_ylabel(r"$-\log_{10}(P)$, local rg (LAVA)", fontsize=15)
ax.set_xlabel("Chromosome", fontsize=15)
ax.set_title("Local genetic correlation (LAVA) across the genome",
             fontsize=20, fontweight="bold", loc="left", pad=18)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)
ax.grid(axis="y", color="#e3e1d9", linewidth=0.9, zorder=0)
ax.tick_params(axis="y", labelsize=12)

# Legend entries only for the kinds of significant blocks that are present
legend_elems = []
if any(r["rho"] > 0 for r in sig):
    legend_elems.append(Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_BLUE,
                               markeredgecolor="white", markersize=13, label="Significant, ρ > 0"))
if any(r["rho"] < 0 for r in sig):
    legend_elems.append(Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_RED,
                               markeredgecolor="white", markersize=13, label="Significant, ρ < 0"))
if legend_elems:
    ax.legend(handles=legend_elems, loc="upper right", frameon=False, fontsize=13,
              bbox_to_anchor=(0.99, 0.99))

fig.tight_layout()
import os
out_dir = f"{ROOT}/Manuscript/Figures/Main"
os.makedirs(out_dir, exist_ok=True)
out_path = f"{out_dir}/Figure1_LAVA_manhattan.png"
fig.savefig(out_path, facecolor=fig.get_facecolor())
print("Saved:", out_path)
# Submission file: the same 2850 x 1260 pixels as RGB (no transparency channel), stored as
# LZW-compressed TIFF at 300 dpi (9.5 x 4.2 in)
from PIL import Image
tif_path = f"{out_dir}/Figure1_LAVA_manhattan.tif"
Image.open(out_path).convert("RGB").save(tif_path, compression="tiff_lzw", dpi=(300, 300))
print("Saved:", tif_path)
