# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 16 (Figures): Figures 2, 4 and S1 (Figure 1: 14_lava_manhattan_figure.py; Figure 3: 14b_figure3_R1.py)
# Manuscript: Figure 2; Figure 4; Figure S1
# Run on: Local (Windows; Python)
# Main outputs: Manuscript/Figures/Main/, Manuscript/Figures/Supplementary/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Generate publication figures for the AD-SCZ shared genetic architecture manuscript.
All data pulled directly from results/ files (no invented numbers).
Palette: blue = AD, green = SCZ in every figure; the loci of Figure 2 use blue, yellow, violet and dark green.
"""
import csv
import math
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

REPO = "C:/AD_Schizo"
OUT = f"{REPO}/Manuscript/Figures/Main"
OUT_SUPP = f"{REPO}/Manuscript/Figures/Supplementary"
MIXER = f"{REPO}/results/mixer/replicates"
os.makedirs(OUT, exist_ok=True)
os.makedirs(OUT_SUPP, exist_ok=True)

# ---- palette ----
SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRID = "#e1e0d9"
BASELINE = "#c3c2b7"

BLUE = "#2a78d6"     # slot1 - AD
AQUA = "#1baf7a"     # slot2 - SCZ
YELLOW = "#eda100"   # slot3
GREEN = "#008300"    # slot4
VIOLET = "#4a3aa7"   # slot5
RED = "#e34948"      # diverging pole / negative

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"],
    "text.color": INK_PRIMARY,
    "axes.edgecolor": BASELINE,
    "axes.labelcolor": INK_PRIMARY,
    "xtick.color": INK_MUTED,
    "ytick.color": INK_MUTED,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
})

def style_ax(ax, grid_axis="y"):
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_color(BASELINE)
        ax.spines[spine].set_linewidth(1.0)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)

def save(fig, stem):
    """PNG (300 dpi) and LZW-compressed RGB TIFF (600 dpi) with the same crop"""
    from PIL import Image
    fig.savefig(f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{stem}_600.png", dpi=600, bbox_inches="tight")
    Image.open(f"{stem}_600.png").convert("RGB").save(f"{stem}.tif", dpi=(600, 600), compression="tiff_lzw")
    os.remove(f"{stem}_600.png")
    plt.close(fig)


# ============================================================
# FIGURE 2: MAGMA 29 shared-gene scatter (AD vs SCZ -log10 p)
# ============================================================
genes = []
with open(f"{REPO}/results/magma/shared_genes.tsv") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        genes.append(row)

CLUSTER = {}
cluster_16p = "DOC2A TAOK2 INO80E YPEL3 KCTD13 HIRIP3 TMEM219 ALDOA ASPHD1 TBX6 PPP4C GDPD3 TLCD3B FIMP1".split()
cluster_17q = "MAPT CRHR1 KANSL1 STH SPPL2C ARL17B LRRC37A WNT3 NSF".split()
cluster_mhc = "HLA-DRA HLA-DQB1 BTNL2 TSBP1 TSBP1-AS1".split()
cluster_chr8 = ["CLU"]
for g in cluster_16p: CLUSTER[g] = "chr16p11.2"
for g in cluster_17q: CLUSTER[g] = "chr17q21.31"
for g in cluster_mhc: CLUSTER[g] = "MHC (chr6)"
for g in cluster_chr8: CLUSTER[g] = "chr8p21.1"

CLUSTER_COLOR = {
    "chr16p11.2": BLUE,
    "chr17q21.31": YELLOW,
    "MHC (chr6)": VIOLET,
    "chr8p21.1": GREEN,
}
CLUSTER_ORDER = ["chr16p11.2", "chr17q21.31", "MHC (chr6)", "chr8p21.1"]

fig, ax = plt.subplots(figsize=(6.6, 5.6), dpi=300)
thresh = -math.log10(2.5e-6)

xs_all, ys_all = [], []
for g in genes:
    lad = -math.log10(float(g["gene_p_ad"]))
    lscz = -math.log10(float(g["gene_p_scz"]))
    xs_all.append(lad); ys_all.append(lscz)
    cl = CLUSTER[g["gene"]]
    ax.scatter(lad, lscz, s=60, color=CLUSTER_COLOR[cl], edgecolor=SURFACE,
               linewidth=0.7, zorder=3, alpha=0.92)

# threshold lines
ax.axvline(thresh, color=INK_MUTED, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
ax.axhline(thresh, color=INK_MUTED, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
ax.text(thresh + 0.15, ax.get_ylim()[1] if False else max(ys_all) * 1.02, "P = 2.5×10⁻⁶",
        color=INK_MUTED, fontsize=8, va="top", ha="left")

# label a few key genes directly (selective labels only), with per-gene offsets to avoid collisions.
# Fixed 2026-08-03: KANSL1's original offset (7,-11) placed its label almost on top of
# TBX6's point (a different, chr16p11.2/blue gene at nearly the same AD significance,
# ~0.3 lower in SCZ significance) with no leader line, making it visually ambiguous which
# dot "KANSL1" referred to -- a real problem since this is the headline chr17q21.31 locus.
# Moved KANSL1's label further from the dense cluster and added a thin leader line to
# every labeled point so label-to-point correspondence is unambiguous regardless of local
# point density.
LABEL_OFFSETS = {
    "MAPT": (14, -18),
    "CRHR1": (-42, 10),
    "KANSL1": (16, 16),
    "CLU": (8, 2),
    "HLA-DRA": (8, 4),
    "TAOK2": (8, 4),
    "BTNL2": (8, -11),
}
for g in genes:
    if g["gene"] in LABEL_OFFSETS:
        lad = -math.log10(float(g["gene_p_ad"]))
        lscz = -math.log10(float(g["gene_p_scz"]))
        ax.annotate(g["gene"], (lad, lscz), textcoords="offset points", xytext=LABEL_OFFSETS[g["gene"]],
                    fontsize=8, color=INK_SECONDARY,
                    arrowprops=dict(arrowstyle="-", color=INK_MUTED, linewidth=0.6, shrinkA=0, shrinkB=3))

style_ax(ax, grid_axis="both")
ax.set_xlabel("AD gene-level significance  −log₁₀(P)", fontsize=10)
ax.set_ylabel("SCZ gene-level significance  −log₁₀(P)", fontsize=10)
ax.set_title("MAGMA gene-level association: 29 shared genes", fontsize=11, weight="bold", loc="left", pad=12)

handles = [plt.Line2D([0], [0], marker="o", linestyle="", color=CLUSTER_COLOR[c],
                       markeredgecolor=SURFACE, markersize=8, label=c) for c in CLUSTER_ORDER]
leg = ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=8.5, title="Locus", title_fontsize=9)
leg.get_title().set_color(INK_SECONDARY)

fig.tight_layout()
fig.savefig(f"{OUT}/Figure2_MAGMA_29genes_scatter.png", dpi=300)
plt.close(fig)
print("Figure 2 done")

# ============================================================
# FIGURE S1 (supplementary): MiXeR polygenic overlap, one dot per replicate
# ============================================================
# The 20 replicates differ only in the random seed, so the spread of the dots is optimization
# variability, not a confidence interval.
import glob
import json
reps = []
for fn in glob.glob(f"{MIXER}/AD_vs_SCZ.fit_rep*.json"):
    with open(fn) as f:
        ci = json.load(f)["ci"]
    reps.append({k: ci[k]["point_estimate"] for k in ("nc1u", "nc2u", "nc12", "pi12_over_pi1u", "pi12_over_pi2u")})
assert len(reps) == 20, len(reps)


def strip(ax, y, values, color, text, dx):
    """dots of the 20 replicates (small fixed vertical offsets) and their mean"""
    values = sorted(values)
    off = [0.0, 0.13, -0.13, 0.065, -0.065]
    ax.scatter(values, [y + off[k % 5] for k in range(len(values))], s=24, color=color, alpha=0.65, linewidth=0, zorder=3)
    m = sum(values) / len(values)
    ax.plot([m, m], [y - 0.3, y + 0.3], color=INK_PRIMARY, linewidth=1.6, zorder=4)
    ax.text(m, y + 0.36, text, ha=dx, va="bottom", fontsize=9, color=INK_PRIMARY)
    return m


fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.1), dpi=300, gridspec_kw={"width_ratios": [1.15, 1], "wspace": 0.38})
ax = axes[0]
means = [strip(ax, 2, [r["nc1u"] for r in reps], BLUE, "mean 1,038", "center"),
         strip(ax, 1, [r["nc2u"] for r in reps], AQUA, "mean 31,054", "center"),
         strip(ax, 0, [r["nc12"] for r in reps], INK_SECONDARY, "mean 846", "center")]
assert [round(m) for m in means] == [1038, 31054, 846], means
ax.set_xscale("log"); ax.set_xlim(100, 100000)
ax.set_yticks([2, 1, 0]); ax.set_yticklabels(["AD", "SCZ", "Shared"], fontsize=10)
ax.set_xlabel("Estimated causal variants (log scale)", fontsize=9.5)
ax.set_title("A. Number of causal variants", fontsize=10.5, weight="bold", loc="left", pad=8)

ax = axes[1]
m1 = strip(ax, 1, [100 * r["pi12_over_pi1u"] for r in reps], BLUE, "mean 82%", "center")
m2 = strip(ax, 0, [100 * r["pi12_over_pi2u"] for r in reps], AQUA, "mean 2.7%", "left")
assert round(m1) == 82 and round(m2, 1) == 2.7, (m1, m2)
ax.set_xlim(-3, 103); ax.xaxis.set_major_locator(mticker.MultipleLocator(20))
ax.set_yticks([1, 0]); ax.set_yticklabels(["AD variants\nshared with SCZ", "SCZ variants\nshared with AD"], fontsize=9.5)
ax.set_xlabel("Proportion of the trait's causal variants (%)", fontsize=9.5)
ax.set_title("B. Proportion shared", fontsize=10.5, weight="bold", loc="left", pad=8)

for ax, top in zip(axes, (2.75, 1.75)):
    style_ax(ax, grid_axis="x")
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.5, top)
    ax.tick_params(axis="x", labelsize=9, colors=INK_SECONDARY)
    ax.tick_params(axis="y", colors=INK_PRIMARY)
handles = [plt.Line2D([0], [0], marker="o", linestyle="", color=INK_MUTED, markersize=5.5, label="one replicate (20 random seeds)"),
           plt.Line2D([0], [0], marker="|", linestyle="", color=INK_PRIMARY, markersize=11, markeredgewidth=1.6, label="mean")]
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False, fontsize=9)
save(fig, f"{OUT_SUPP}/FigureS1_MiXeR_overlap")
print("Figure S1 done (supplementary)")

# ============================================================
# FIGURE 4 (main): cell-type S-LDSC, top cell types per trait (coefficient test)
# ============================================================
# R1 correction (2026-12): the cell types are ranked and tested on the one-sided P value of
# the S-LDSC coefficient (conditional on the baseline-LD annotations), not on Enrichment_p.
# Bars show -log10(P). Filled bars pass FDR<5% within the trait across the 265 cell types;
# pale bars do not. The dashed line is the Bonferroni threshold (0.05/265).
bryois = []
with open(f"{REPO}/results/sc_ldsc/bryois_lvl5_all.tsv") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        bryois.append(row)

N_CT = len([b for b in bryois if b["trait"] == "AD"])
ad_top = sorted([b for b in bryois if b["trait"] == "AD"], key=lambda x: float(x["coeff_p"]))[:8]
scz_top = sorted([b for b in bryois if b["trait"] == "SCZ"], key=lambda x: float(x["coeff_p"]))[:8]

def mlog(d):
    return -math.log10(float(d["coeff_p"]))

# Both panels share one x-axis range so that the two traits can be compared directly.
bonf_line = -math.log10(0.05 / N_CT)
shared_max = max(max(mlog(d) for d in (ad_top + scz_top)), bonf_line) * 1.10

def pale(hex_color, alpha=0.30):
    """Mix a colour with the chart surface (used for bars that do not pass FDR<5%)."""
    c = [int(hex_color[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(SURFACE[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(alpha * x + (1 - alpha) * y):02x}" for x, y in zip(c, b))

fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.0), dpi=300, sharex=False)

for ax, data, color, title in [
    (axes[0], ad_top, BLUE, "AD: top cell types"),
    (axes[1], scz_top, AQUA, "SCZ: top cell types"),
]:
    data = data[::-1]
    labels = [d["cell_type"] for d in data]
    vals = [mlog(d) for d in data]
    sig = [float(d["coeff_fdr"]) < 0.05 for d in data]
    ypos = list(range(len(labels)))
    ax.barh(ypos, vals, color=[color if s_ else pale(color) for s_ in sig],
            edgecolor=color, linewidth=0.8, height=0.6, zorder=3)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlim(0, shared_max)
    ax.axvline(bonf_line, color=INK_MUTED, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_color(BASELINE)
    ax.grid(axis="x", color=GRID, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, colors=INK_SECONDARY)
    ax.set_xlabel("−log10(P), S-LDSC coefficient (one-sided)", fontsize=9.5)
    n_sig = sum(1 for b in bryois if b["trait"] == title[:3].strip() and float(b["coeff_fdr"]) < 0.05)
    ax.set_title(f"{title} ({n_sig} of {N_CT} at FDR<5%)", fontsize=10.5, weight="bold",
                 loc="left", pad=8, color=INK_PRIMARY)

axes[1].text(bonf_line, len(scz_top) - 0.42, " Bonferroni", fontsize=8, color=INK_SECONDARY,
             ha="left", va="bottom")
fig.suptitle(f"Cell-type-specific heritability (Bryois sc-LDSC, {N_CT} brain cell types)",
             fontsize=11, weight="bold", x=0.02, ha="left", y=1.02)
fig.tight_layout()
save(fig, f"{OUT}/Figure4_Bryois_celltype")
print("Figure 4 done")

print(f"\nMain figures written to {OUT}; supplementary to {OUT_SUPP}")
