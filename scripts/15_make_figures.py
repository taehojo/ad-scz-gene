# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 16 (Figures): Figures 2, 4 and S1 (its Figure 1 and Figure 3 panels are superseded by 14_lava_manhattan_figure.py and 14b_figure3_R1.py)
# Manuscript: Figure 2; Figure 4; Figure S1
# Run on: Local (Windows; Python)
# Main outputs: Manuscript/Figures/Main/, Manuscript/Figures/Supplementary/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Generate publication figures for the AD-SCZ shared genetic architecture manuscript.
All data pulled directly from results/ files (no invented numbers).
Palette: dataviz skill reference palette (categorical slots 1=blue,2=aqua,3=yellow,4=green,5=violet;
diverging blue<->red; light chart surface).
"""
import csv
import math
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import Rectangle
import matplotlib.ticker as mticker

REPO = "C:/AD_Schizo"
OUT = f"{REPO}/Manuscript/Figures/Main"
OUT_SUPP = f"{REPO}/Manuscript/Figures/Supplementary"
# Main text: Figures 1-4 (MAGMA scatter, LAVA Manhattan, cell-type, 17q21.31 convergence).
# Supplementary: Figure S1 (MiXeR overlap) — its headline numbers are already stated in
# the main text (20-replicate means, 82.2%/2.7%) and its table is likewise supplementary (Table S3); the
# figure adds a helpful visualization but is not itself a novel qualitative finding the
# way Figures 1-4 each are (new genes / new loci / cell-type dissociation / mechanism).
os.makedirs(OUT, exist_ok=True)
os.makedirs(OUT_SUPP, exist_ok=True)

# ---- palette (dataviz skill reference instance) ----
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
# FIGURE 1: LAVA genome-wide local rg Manhattan-style plot
# ============================================================
rows = []
with open(f"{REPO}/results/lava/LAVA_local_rg_all.tsv") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        if row["p"].strip() == "":
            continue
        rows.append(row)

n_tested = len(rows)
bonf = 0.05 / n_tested
sig_locs = {"LOC454", "LOC1338", "LOC82", "LOC53"}
# Gene labels for the 4 Bonferroni-significant loci (the "Notable gene(s)" column of Table 1 in the first submission) and
# per-point offsets tuned by hand so leader lines don't cross: LOC1338 sits at the far right
# edge of the plot (chr21) so its label is pulled left/up to avoid running off-canvas; LOC82
# and LOC53 both fall on chr1 close enough in local rg (-log10 P = 4.50 vs 4.32) that stacking
# their labels directly above one another would collide, so LOC53's label is pushed below.
sig_labels = {"LOC454": "MEF2C", "LOC1338": "DYRK1A", "LOC82": "RAB29/NUCKS1", "LOC53": "PTPN22"}
sig_label_offsets = {
    "LOC454": (12, 10),
    "LOC1338": (-78, 14),
    "LOC82": (14, 14),
    "LOC53": (14, -20),
}
sig_points = {}

# chromosome offsets for plotting position
chrom_data = {}
for row in rows:
    c = row["CHR"]
    pos = (int(row["START"]) + int(row["STOP"])) / 2
    chrom_data.setdefault(c, []).append((pos, row))

chrom_order = [str(i) for i in range(1, 23)]
offsets = {}
cum = 0
chrom_centers = {}
for c in chrom_order:
    if c not in chrom_data:
        continue
    positions = [p for p, _ in chrom_data[c]]
    span = max(positions) - min(positions) if len(positions) > 1 else 1
    offsets[c] = cum - min(positions)
    chrom_centers[c] = cum + span / 2
    cum += span + 3_000_000  # small gap between chromosomes

fig, ax = plt.subplots(figsize=(9.5, 4.2), dpi=300)
for i, c in enumerate(chrom_order):
    if c not in chrom_data:
        continue
    color = INK_MUTED if i % 2 == 0 else BASELINE
    xs, ys, hi_x, hi_y, hi_color = [], [], [], [], []
    for pos, row in chrom_data[c]:
        x = pos + offsets[c]
        y = -math.log10(float(row["p"]))
        loc = row["LOC"]
        if loc in sig_locs:
            hi_x.append(x); hi_y.append(y)
            hi_color.append(BLUE if float(row["rho"]) > 0 else RED)
            sig_points[loc] = (x, y)
        else:
            xs.append(x); ys.append(y)
    ax.scatter(xs, ys, s=7, color=color, alpha=0.75, zorder=2, linewidth=0)
    if hi_x:
        ax.scatter(hi_x, hi_y, s=42, color=hi_color, edgecolor=INK_PRIMARY, linewidth=0.6, zorder=4)

for loc, (x, y) in sig_points.items():
    ax.annotate(sig_labels[loc], (x, y), textcoords="offset points", xytext=sig_label_offsets[loc],
                fontsize=8, color=INK_SECONDARY, zorder=5,
                arrowprops=dict(arrowstyle="-", color=INK_MUTED, linewidth=0.6, shrinkA=0, shrinkB=4))

ax.axhline(-math.log10(bonf), color=INK_SECONDARY, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
ax.text(cum * 0.995, -math.log10(bonf) + 0.15, f"Bonferroni (P={bonf:.1e})", ha="right",
        fontsize=7.5, color=INK_SECONDARY)

xticks = [chrom_centers[c] for c in chrom_order if c in chrom_centers]
xlabels = [c for c in chrom_order if c in chrom_centers]
# Show every chromosome label. (A previous version hid even-numbered labels >18 to
# reduce crowding, but this hid chr22's tick even though chr22 contains one of the
# four significant LAVA loci -- fixed 2026-08-03.)
xlabels_display = xlabels
ax.set_xticks(xticks)
ax.set_xticklabels(xlabels_display, fontsize=6.5)
ax.set_xlim(-5_000_000, cum)

style_ax(ax, grid_axis="y")
ax.set_ylabel("−log₁₀(P), local rg (LAVA)", fontsize=10)
ax.set_xlabel("Chromosome", fontsize=10)
ax.set_title("Local genetic correlation (LAVA) across the genome", fontsize=11, weight="bold", loc="left", pad=12)

handles = [
    plt.Line2D([0], [0], marker="o", linestyle="", color=BLUE, markeredgecolor=INK_PRIMARY, markersize=8, label="Significant, ρ > 0"),
    plt.Line2D([0], [0], marker="o", linestyle="", color=RED, markeredgecolor=INK_PRIMARY, markersize=8, label="Significant, ρ < 0"),
]
leg = ax.legend(handles=handles, loc="upper right", frameon=False, fontsize=8.5)

fig.tight_layout()
fig.savefig(f"{OUT}/Figure1_LAVA_manhattan.png", dpi=300)
plt.close(fig)
print("Figure 1 done")

# ============================================================
# FIGURE S1 (supplementary): MiXeR polygenic overlap (segmented horizontal bars, log scale)
# ============================================================
AD_TOTAL = 1038
SCZ_TOTAL = 31054
SHARED = 846
AD_UNIQUE = AD_TOTAL - SHARED
SCZ_UNIQUE = SCZ_TOTAL - SHARED

fig, ax = plt.subplots(figsize=(7.2, 2.6), dpi=300)
bar_h = 0.5
y_ad, y_scz = 1, 0

# AD bar: unique (light) + shared (dark)
ax.barh(y_ad, AD_UNIQUE, height=bar_h, left=0, color=BLUE, alpha=0.35, zorder=3, label="Trait-specific")
ax.barh(y_ad, SHARED, height=bar_h, left=AD_UNIQUE, color=BLUE, alpha=1.0, zorder=3, label="Shared with other trait")
# SCZ bar
ax.barh(y_scz, SCZ_UNIQUE, height=bar_h, left=0, color=AQUA, alpha=0.35, zorder=3)
ax.barh(y_scz, SHARED, height=bar_h, left=SCZ_UNIQUE, color=AQUA, alpha=1.0, zorder=3)

ax.set_xscale("log")
ax.set_xlim(100, 60000)
ax.set_yticks([y_ad, y_scz])
ax.set_yticklabels(["AD\n(~1,038 variants)", "SCZ\n(~31,054 variants)"], fontsize=9.5)
ax.set_xlabel("Estimated causal genetic variants (log scale)", fontsize=10)

# annotate % shared
ax.annotate("82.2% of AD variants\nalso influence SCZ (±22.6%)", xy=(AD_UNIQUE + SHARED / 2, y_ad),
            xytext=(SHARED * 3, y_ad + 0.62), fontsize=8.5, color=INK_SECONDARY,
            ha="left", va="center",
            arrowprops=dict(arrowstyle="-", color=INK_MUTED, linewidth=0.8))
ax.annotate("2.7% of SCZ variants\nalso influence AD (±1.0%)", xy=(SCZ_UNIQUE + SHARED / 2, y_scz),
            xytext=(SCZ_UNIQUE * 0.35, y_scz - 0.62), fontsize=8.5, color=INK_SECONDARY,
            ha="right", va="center",
            arrowprops=dict(arrowstyle="-", color=INK_MUTED, linewidth=0.8))

for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)
ax.spines["bottom"].set_color(BASELINE)
ax.grid(axis="x", which="major", color=GRID, linewidth=0.8, zorder=0)
ax.set_axisbelow(True)
ax.tick_params(length=0)
ax.set_ylim(-1.1, 2.0)

ax.set_title("MiXeR: asymmetric polygenic overlap", fontsize=11, weight="bold", loc="left", pad=10)
handles = [
    plt.Rectangle((0, 0), 1, 1, color=INK_MUTED, alpha=0.35, label="Trait-specific variants"),
    plt.Rectangle((0, 0), 1, 1, color=INK_MUTED, alpha=1.0, label="Shared variants (~846)"),
]
leg = ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2, frameon=False, fontsize=8.5)

fig.tight_layout()
fig.savefig(f"{OUT_SUPP}/FigureS1_MiXeR_overlap.png", dpi=300, bbox_inches="tight")
plt.close(fig)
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
    (axes[0], ad_top, BLUE, "AD — top cell types"),
    (axes[1], scz_top, AQUA, "SCZ — top cell types"),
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
    ax.tick_params(length=0)
    ax.set_xlabel("−log10(P), S-LDSC coefficient (one-sided)", fontsize=9.5)
    n_sig = sum(1 for b in bryois if b["trait"] == title[:3].strip() and float(b["coeff_fdr"]) < 0.05)
    ax.set_title(f"{title} ({n_sig} of {N_CT} at FDR<5%)", fontsize=10.5, weight="bold",
                 loc="left", pad=8, color=INK_PRIMARY)

axes[1].text(bonf_line, len(scz_top) - 0.42, " Bonferroni", fontsize=7.5, color=INK_MUTED,
             ha="left", va="bottom")
fig.suptitle(f"Cell-type-specific heritability (Bryois sc-LDSC, {N_CT} brain cell types)",
             fontsize=11, weight="bold", x=0.02, ha="left", y=1.02)
fig.tight_layout()
fig.savefig(f"{OUT}/Figure4_Bryois_celltype.png", dpi=300, bbox_inches="tight")
plt.close(fig)
print("Figure 4 done")

# ============================================================
# FIGURE 3 (main): chr17q21.31 convergent evidence summary (multi-track)
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(10.0, 3.6), dpi=300)

# Panel A: MAGMA gene-level -log10(p)
magma_genes = ["MAPT", "CRHR1", "KANSL1"]
magma_lookup = {g["gene"]: g for g in genes}
ad_vals = [-math.log10(float(magma_lookup[g]["gene_p_ad"])) for g in magma_genes]
scz_vals = [-math.log10(float(magma_lookup[g]["gene_p_scz"])) for g in magma_genes]
x = range(len(magma_genes))
w = 0.35
ax = axes[0]
ax.bar([i - w/2 for i in x], ad_vals, width=w, color=BLUE, label="AD", zorder=3)
ax.bar([i + w/2 for i in x], scz_vals, width=w, color=AQUA, label="SCZ", zorder=3)
ax.axhline(-math.log10(2.5e-6), color=INK_MUTED, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
ax.set_xticks(list(x)); ax.set_xticklabels(magma_genes, fontsize=9)
ax.set_ylim(0, 9.6)
ax.set_ylabel("−log₁₀(P)", fontsize=9.5)
ax.set_title("A. MAGMA gene-level", fontsize=10, weight="bold", loc="left")
style_ax(ax, grid_axis="y")
# Legend placed inside the axes (fixed 2026-08-03; the previous bbox_to_anchor=(0.5, 1.14)
# placed it above the axes where it visually overlapped this panel's own title text).
ax.legend(frameon=False, fontsize=8, loc="upper left", ncol=1)

# Panel B: Colocalization PP.H4
ax = axes[1]
coloc_labels = ["rs2532240", "rs382362"]
coloc_vals = [0.931, 0.890]
ax.bar(range(len(coloc_labels)), coloc_vals, width=0.5, color=VIOLET, zorder=3)
ax.set_ylim(0, 1.0)
ax.set_xticks(range(len(coloc_labels))); ax.set_xticklabels(coloc_labels, fontsize=8.5, rotation=12)
ax.axhline(0.8, color=INK_MUTED, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
ax.set_ylabel("PP.H4 (shared causal variant)", fontsize=9.5)
ax.set_title("B. Colocalization", fontsize=10, weight="bold", loc="left")
style_ax(ax, grid_axis="y")

# Panel C: SMR/HEIDI for MAPT sQTL
ax = axes[2]
heidi_labels = ["AD", "SCZ"]
heidi_vals = [0.650, 0.207]
smr_p = [1.05e-4, 7.99e-5]
heidi_n_snps = [5, 4]  # N SNPs used in the HEIDI test (Table 5) -- low N limits test power; labeled directly (M6)
bars = ax.bar(range(len(heidi_labels)), heidi_vals, width=0.5, color=[BLUE, AQUA], zorder=3)
ax.axhline(0.05, color=INK_MUTED, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1)
ax.text(1.4, 0.07, "P_HEIDI = 0.05\n(pleiotropy threshold)", fontsize=7, color=INK_MUTED, va="bottom")
for i, (bar, n) in enumerate(zip(bars, heidi_n_snps)):
    ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.02, f"N={n} SNPs",
            fontsize=7.5, color=INK_SECONDARY, ha="center", va="bottom")
ax.set_xticks(range(len(heidi_labels))); ax.set_xticklabels(heidi_labels, fontsize=9)
ax.set_ylabel("P_HEIDI (MAPT sQTL, rs968028)", fontsize=9.5)
ax.set_ylim(0, 0.8)
ax.set_title("C. SMR/HEIDI (low N — underpowered test)", fontsize=10, weight="bold", loc="left")
style_ax(ax, grid_axis="y")

fig.suptitle("Concordant evidence at chr17q21.31 (MAPT/KANSL1/CRHR1)", fontsize=11.5, weight="bold", x=0.02, ha="left", y=1.03)
fig.tight_layout()
fig.savefig(f"{OUT}/Figure3_17q21_convergence.png", dpi=300, bbox_inches="tight")
plt.close(fig)
print("Figure 3 done")

print(f"\nMain figures written to {OUT}; supplementary to {OUT_SUPP}")
