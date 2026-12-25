#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): LD-block permutation test (1,000,000 permutations) of the MAGMA and TWAS overlaps
# Manuscript: Sec 3.4, 3.7
# Run on: Local (Windows; Python)
# Main outputs: results/magma/shared_gene_analysis/block_permutation_enrichment_1M.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
09i_block_permutation_enrichment_1M.py

The two hypergeometric tests of shared genes (MAGMA 29-gene overlap, TWAS 144/115-gene
overlaps) treat every gene as an independent draw, but most shared genes lie in a few
regions of extended LD (16p11.2, 17q21.31, MHC). This script tests the overlaps against a
null that keeps neighbouring genes together: genes are grouped by LD block, and in each
permutation whole blocks are drawn at random, separately for AD and SCZ, until each trait's
observed number of significant genes is reached (the last block is subsampled if needed).
The empirical P value is (number of permutations with overlap >= observed + 1) / (N + 1).
N = 1,000,000 permutations (Monte Carlo SE about 0.0002-0.0003 near P = 0.05).

R1 correction (2026-12-15): how genes are assigned to blocks
-----------------------------------------------------------
1. Build. The block file used for the reported run (reference/hess/hess_loci.bed, 1,361
   blocks) is the GRCh38 map of MacDonald et al. (github.com/jmacdon/LDblocks_GRCh38,
   deCODE_EUR_LD_blocks.bed), not the GRCh37 map of Berisa & Pickrell (2016). Gene positions
   here are GRCh37, so genes were placed with boundaries from another build. The block file
   must now be GRCh37; the script stops if a block lies beyond the end of a GRCh37
   chromosome. Use the same block file as 05_lava_local_rg.R.
2. Gene identifiers. Gene positions were looked up by gene symbol in NCBI37.gene.loc.
   The MAGMA tables carry current symbols (for example TLCD3B, listed as FAM57B in NCBI37.3)
   and the TWAS tables carry GENCODE v26 names, so every gene whose symbol differs was
   treated as its own single-gene unit and permuted independently of its neighbours.
   MAGMA genes are now placed by Entrez ID, using the GRCh37 positions in MAGMA's own
   output (results/magma/*_genes.genes.out.txt), and TWAS genes by Ensembl gene ID, using
   the GENCODE v26 gene models mapped to GRCh37 (GTEx v8 is built on GENCODE v26).
3. Reporting. For each test the output lists how many genes were placed in blocks, how many
   blocks contain at least one gene, and how many genes are single-gene units because they
   have no position or lie outside every block.
The permutation procedure itself is unchanged.

2026-12-24: the TWAS overlaps were 105 and 87 genes before the variant IDs were corrected in 12a.
The MAGMA test runs first on the random stream, so its result does not depend on the TWAS input.

Usage:  python 09i_block_permutation_enrichment_1M.py            (1,000,000 permutations)
        python 09i_block_permutation_enrichment_1M.py --n-perm 2000   (quick check; the
        output then goes to block_permutation_enrichment_test.tsv, not the reported table)
"""
import argparse
import gzip
import re

import numpy as np
import pandas as pd

ROOT = "C:/AD_Schizo"
rng = np.random.default_rng(20260814)
_ap = argparse.ArgumentParser()
_ap.add_argument("--n-perm", type=int, default=1_000_000)
N_PERM = _ap.parse_args().n_perm

# Inputs. All three reference files are in GRCh37 coordinates.
BLOCK_FILE = f"{ROOT}/reference/ld_blocks/berisa_pickrell_EUR_hg19.bed"   # same file as 05_lava_local_rg.R (config.R: LD_BLOCK_FILE)
MAGMA_GENES_OUT = [f"{ROOT}/results/magma/AD_genes.genes.out.txt",        # Entrez ID, CHR, START, STOP (gene +/- 10 kb, GRCh37)
                   f"{ROOT}/results/magma/SCZ_genes.genes.out.txt"]
GENCODE_GTF = f"{ROOT}/reference/gencode/gencode.v26lift37.annotation.gtf.gz"  # GTEx v8 gene models on GRCh37

GRCH37_CHR_LEN = {str(i + 1): n for i, n in enumerate([
    249250621, 243199373, 198022430, 191154276, 180915260, 171115067, 159138663, 146364022,
    141213431, 135534747, 135006516, 133851895, 115169878, 107349540, 102531392, 90354753,
    81195210, 78077248, 59128983, 63025520, 48129895, 51304566])}

# ---------------------------------------------------------------------------
# 1) LD blocks (GRCh37)
# ---------------------------------------------------------------------------
blocks = pd.read_csv(BLOCK_FILE, sep="\t")
blocks.columns = [c.strip() for c in blocks.columns]
# the ldetect-format files pad fields with spaces around the tabs (e.g. "chr1 "); strip them
blocks["chr"] = blocks["chr"].astype(str).str.replace("chr", "", regex=False).str.strip()
blocks = blocks[blocks["chr"].isin(GRCH37_CHR_LEN)].copy()
blocks["start"] = blocks["start"].astype(int)
blocks["stop"] = blocks["stop"].astype(int)
blocks = blocks.reset_index(drop=True)
blocks["block_id"] = blocks.index
print(f"Loaded {len(blocks)} autosomal LD blocks from {BLOCK_FILE}")

beyond = blocks[blocks["stop"] > blocks["chr"].map(GRCH37_CHR_LEN)]
if len(beyond):
    raise SystemExit(
        f"{len(beyond)} block(s) end beyond the GRCh37 chromosome length "
        f"(e.g. chr{beyond.iloc[0]['chr']}:{beyond.iloc[0]['start']}-{beyond.iloc[0]['stop']}). "
        "The block file is not in GRCh37 coordinates; gene positions here are GRCh37.")

_block_index = {}
for chrom, sub in blocks.groupby("chr"):
    sub = sub.sort_values("start")
    _block_index[chrom] = (sub["start"].values, sub["stop"].values, sub["block_id"].values)


def block_of(chrom, mid):
    """block_id of the block containing chr:mid, or None."""
    if chrom not in _block_index:
        return None
    starts, stops, ids = _block_index[chrom]
    i = np.searchsorted(starts, mid, side="right") - 1
    if i >= 0 and mid < stops[i]:
        return int(ids[i])
    return None

# ---------------------------------------------------------------------------
# 2) Gene positions (GRCh37): midpoint of the gene
# ---------------------------------------------------------------------------
ENTREZ_POS = {}
for _path in MAGMA_GENES_OUT:
    _t = pd.read_csv(_path, sep=r"\s+")
    for e, c, a, b in zip(_t["GENE"], _t["CHR"], _t["START"], _t["STOP"]):
        # the +/- 10 kb window is symmetric, so its midpoint is the gene midpoint
        ENTREZ_POS.setdefault(int(e), (str(c), (int(a) + int(b)) // 2))


def read_gencode_positions(gtf):
    """Ensembl gene ID (without version) -> (chr, midpoint) from the 'gene' records of a GTF."""
    pos = {}
    opener = gzip.open if gtf.endswith(".gz") else open
    with opener(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 9)
            if len(c) < 9 or c[2] != "gene":
                continue
            m = re.search(r'gene_id "([^"]+)"', c[8])
            if not m:
                continue
            gid = m.group(1).split(".")[0]
            pos.setdefault(gid, (c[0].replace("chr", ""), (int(c[3]) + int(c[4])) // 2))
    return pos


def assign_blocks(genes, position_of):
    """Map each gene to a unit. Genes inside a block share that block's id (>= 0). A gene
    without a position, or outside every block, becomes its own unit (negative id) and is
    therefore permuted on its own. Returns the mapping and the counts for the output table."""
    out, next_singleton = {}, -1
    n_no_pos = n_outside = 0
    for g in genes:
        pos = position_of(g)
        b = block_of(*pos) if pos is not None else None
        if b is None:
            if pos is None:
                n_no_pos += 1
            else:
                n_outside += 1
            out[g] = next_singleton
            next_singleton -= 1
        else:
            out[g] = b
    counts = dict(n_genes_in_blocks=len(genes) - n_no_pos - n_outside,
                  n_blocks_with_genes=len({b for b in out.values() if b >= 0}),
                  n_single_no_position=n_no_pos, n_single_outside_blocks=n_outside)
    return out, counts


def block_permutation_test(universe, ad_sig, scz_sig, observed_overlap, position_of, n_perm=N_PERM, label=""):
    universe = sorted(universe)
    gene_block, unit_counts = assign_blocks(universe, position_of)
    block_to_genes = {}
    for g, b in gene_block.items():
        block_to_genes.setdefault(b, []).append(g)
    block_ids = list(block_to_genes.keys())
    block_sizes = np.array([len(block_to_genes[b]) for b in block_ids])
    n_blocks = len(block_ids)
    K = len(ad_sig)
    n = len(scz_sig)
    print(f"\n=== {label} ===")
    print(f"  universe genes: {len(universe)}  ->  {n_blocks} units: "
          f"{unit_counts['n_blocks_with_genes']} LD blocks holding {unit_counts['n_genes_in_blocks']} genes, "
          f"{unit_counts['n_single_no_position']} single genes without a position, "
          f"{unit_counts['n_single_outside_blocks']} single genes outside every block "
          f"(largest block: {block_sizes.max()} genes)")
    print(f"  observed: AD-sig={K}, SCZ-sig={n}, overlap={observed_overlap}")

    def draw_sig_set(target_n):
        order = rng.permutation(n_blocks)
        chosen_genes = []
        total = 0
        for bi in order:
            b = block_ids[bi]
            genes = block_to_genes[b]
            if total + len(genes) <= target_n:
                chosen_genes.extend(genes)
                total += len(genes)
            else:
                remaining = target_n - total
                if remaining > 0:
                    chosen_genes.extend(rng.choice(genes, size=remaining, replace=False))
                    total = target_n
                break
        return set(chosen_genes)

    null_overlaps = np.empty(n_perm, dtype=np.int32)
    for i in range(n_perm):
        ad_perm = draw_sig_set(K)
        scz_perm = draw_sig_set(n)
        null_overlaps[i] = len(ad_perm & scz_perm)

    p_emp = (np.sum(null_overlaps >= observed_overlap) + 1) / (n_perm + 1)
    print(f"  block-permutation null: mean={null_overlaps.mean():.2f}, "
          f"median={np.median(null_overlaps):.1f}, max={null_overlaps.max()}, "
          f"95th pct={np.percentile(null_overlaps, 95):.1f}")
    print(f"  empirical P (overlap >= {observed_overlap}): {p_emp:.5f}  (n_perm={n_perm})")
    return dict(
        label=label, universe_n=len(universe), n_units=n_blocks, **unit_counts,
        largest_block=int(block_sizes.max()), K=K, n=n,
        observed_overlap=observed_overlap, null_mean=round(float(null_overlaps.mean()), 3),
        null_p95=float(np.percentile(null_overlaps, 95)), null_max=int(null_overlaps.max()),
        empirical_p=p_emp, n_perm=n_perm,
    )


results = []

# ---------------------------------------------------------------------------
# TEST 1: MAGMA 29-gene overlap
# ---------------------------------------------------------------------------
ad = pd.read_csv(f"{ROOT}/results/magma/AD_gene_pval.tsv", sep="\t")
scz = pd.read_csv(f"{ROOT}/results/magma/SCZ_gene_pval.tsv", sep="\t")
P_THRESH = 2.5e-6
ad_genes = set(ad["gene"])
scz_genes = set(scz["gene"])
universe_magma = ad_genes & scz_genes
ad_sig_magma = set(ad[ad["gene_p"] < P_THRESH]["gene"]) & universe_magma
scz_sig_magma = set(scz[scz["gene_p"] < P_THRESH]["gene"]) & universe_magma
overlap_magma = ad_sig_magma & scz_sig_magma
assert len(overlap_magma) == 29, f"MAGMA overlap drifted from canonical 29: {len(overlap_magma)}"

# The gene tables label the Entrez ID column "ensembl"; it holds MAGMA's Entrez gene IDs.
SYMBOL_TO_ENTREZ = {}
for tab in (ad, scz):
    for sym, eid in zip(tab["gene"], tab["ensembl"]):
        SYMBOL_TO_ENTREZ.setdefault(sym, int(eid))

def magma_position(symbol):
    return ENTREZ_POS.get(SYMBOL_TO_ENTREZ.get(symbol))

results.append(block_permutation_test(
    universe_magma, ad_sig_magma, scz_sig_magma, len(overlap_magma), magma_position,
    label="MAGMA 29-gene overlap (AD P<2.5e-6, SCZ P<2.5e-6)"
))

# ---------------------------------------------------------------------------
# TEST 2: TWAS 144-gene overlap (S-PrediXcan, brain-only, best-tissue-per-gene)
# ---------------------------------------------------------------------------
BRAIN_TISSUES = [
    "Brain_Amygdala", "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Caudate_basal_ganglia", "Brain_Cerebellar_Hemisphere",
    "Brain_Cerebellum", "Brain_Cortex", "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus", "Brain_Hypothalamus",
    "Brain_Nucleus_accumbens_basal_ganglia", "Brain_Putamen_basal_ganglia",
    "Brain_Spinal_cord_cervical_c-1", "Brain_Substantia_nigra",
]

def bh_fdr(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    idx = np.argsort(pvals)
    ranked = np.empty(n)
    ranked[idx] = np.arange(1, n + 1)
    fdr = pvals * n / ranked
    fdr_adj = np.minimum.accumulate(fdr[idx][::-1])[::-1]
    fdr[idx] = fdr_adj
    return np.clip(fdr, 0, 1)

all_sp = pd.read_csv(f"{ROOT}/results/twas/spredixcan_all.tsv.gz", sep="\t", compression="gzip")
brain = all_sp[all_sp.tissue.isin(BRAIN_TISSUES)].copy()

sig = {}
best_tables = {}
for trait in ["AD", "SCZ"]:
    sub = brain[brain.trait == trait].dropna(subset=["pvalue"]).copy()
    sub["fdr"] = bh_fdr(sub["pvalue"].values)
    best = sub.sort_values("pvalue").groupby("gene_name").first().reset_index()
    best_tables[trait] = best
    sig[trait] = set(best.loc[best.fdr < 0.05, "gene_name"])

bg_twas = set(best_tables["AD"].gene_name) & set(best_tables["SCZ"].gene_name)
ad_sig_twas = sig["AD"] & bg_twas
scz_sig_twas = sig["SCZ"] & bg_twas
overlap_twas = ad_sig_twas & scz_sig_twas
assert len(overlap_twas) == 144, f"TWAS overlap drifted from canonical 144: {len(overlap_twas)}"

# TWAS genes are matched by Ensembl gene ID (GTEx v8 = GENCODE v26)
ENSEMBL_POS = read_gencode_positions(GENCODE_GTF)
NAME_TO_ENSEMBL = {}
for gid, name in zip(all_sp["gene"], all_sp["gene_name"]):
    NAME_TO_ENSEMBL.setdefault(name, str(gid).split(".")[0])

def twas_position(gene_name):
    pos = ENSEMBL_POS.get(NAME_TO_ENSEMBL.get(gene_name))
    return pos if pos is not None and pos[0] in GRCH37_CHR_LEN else None

results.append(block_permutation_test(
    bg_twas, ad_sig_twas, scz_sig_twas, len(overlap_twas), twas_position,
    label="TWAS 144-gene overlap (S-PrediXcan, brain-only, FDR<5%)"
))

# ---------------------------------------------------------------------------
# TEST 3: TWAS 115-gene overlap (S-MultiXcan, brain-only by construction)
# ---------------------------------------------------------------------------
sm = pd.read_csv(f"{ROOT}/results/twas/smultixcan_all.tsv.gz", sep="\t")
sm["pvalue"] = pd.to_numeric(sm["pvalue"], errors="coerce")
ad_sm = sm[sm.trait == "AD"].dropna(subset=["pvalue"]).copy()
scz_sm = sm[sm.trait == "SCZ"].dropna(subset=["pvalue"]).copy()
ad_sm["fdr"] = bh_fdr(ad_sm["pvalue"].values)
scz_sm["fdr"] = bh_fdr(scz_sm["pvalue"].values)
bg_sm = set(ad_sm.gene_name) & set(scz_sm.gene_name)
ad_sig_sm = set(ad_sm.loc[ad_sm.fdr < 0.05, "gene_name"]) & bg_sm
scz_sig_sm = set(scz_sm.loc[scz_sm.fdr < 0.05, "gene_name"]) & bg_sm
overlap_sm = ad_sig_sm & scz_sig_sm
assert len(overlap_sm) == 115, f"S-MultiXcan overlap drifted from canonical 115: {len(overlap_sm)}"

for gid, name in zip(sm["gene"], sm["gene_name"]):
    NAME_TO_ENSEMBL.setdefault(name, str(gid).split(".")[0])

results.append(block_permutation_test(
    bg_sm, ad_sig_sm, scz_sig_sm, len(overlap_sm), twas_position,
    label="TWAS 115-gene overlap (S-MultiXcan, FDR<5%)"
))

out_name = "block_permutation_enrichment_1M.tsv" if N_PERM == 1_000_000 else "block_permutation_enrichment_test.tsv"
out = pd.DataFrame(results)
out.insert(1, "block_file", BLOCK_FILE.split("/")[-1])
out.insert(2, "n_blocks_in_file", len(blocks))
out.to_csv(f"{ROOT}/results/magma/shared_gene_analysis/{out_name}", sep="\t", index=False)
print(f"\nSaved: results/magma/shared_gene_analysis/{out_name}")
