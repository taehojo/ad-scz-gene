#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): supporting tests of the MAGMA and TWAS overlaps that keep the observed clusters of significant genes
# Manuscript: Sec 2.12, 3.4, 3.7
# Run on: Local (Windows; Python)
# Main outputs: results/magma/shared_gene_analysis/cluster_preserving_enrichment.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
09k_cluster_preserving_enrichment.py

The primary permutation test of the shared genes (09i) draws whole LD blocks and calls every gene
in a drawn block significant. In the data only part of the genes in a block are significant, so
that null has larger clusters than the data and a wide upper tail. This script asks whether the
result depends on that choice. Two nulls keep the clusters of significant genes that were
actually observed in each trait and move only their position:

  1. block move: every LD block that holds k significant genes of a trait hands them to a random
     block with a similar number of genes (within 150 ranks of block size), where k neighbouring
     genes are called significant; AD and SCZ are moved independently (100,000 permutations). No
     block receives two clusters; if a cluster finds no free block, the draw is started again;
  2. circular shift: genes are ordered along the genome and the AD labels are shifted against the
     SCZ labels by every possible number of genes (no random numbers).

Genes, thresholds, LD blocks and gene positions are the same as in 09i. P = (number of null
overlaps >= observed + 1) / (number of null overlaps + 1). The LD-block test in 09i remains the
primary result; these two are supporting analyses and are always reported together with it.

2026-12-24: the TWAS overlaps were 105 and 87 genes before the variant IDs were corrected in 12a.
The MAGMA test runs first on the random stream, so its result does not depend on the TWAS input.
With the larger gene sets, a draw can reach a point where a remaining cluster has no free block
within its window. The script then never ended; it now starts that draw again and counts these cases
(block_move_redraws). No such draw occurred with the earlier gene sets, whose results are unchanged.
"""
import gzip
import re
import sys

import numpy as np
import pandas as pd

ROOT = "C:/AD_Schizo"
SEED, N_PERM, RANK_WINDOW = 20261222, 100_000, 150
BLOCK_FILE = f"{ROOT}/reference/ld_blocks/berisa_pickrell_EUR_hg19.bed"
GENCODE_GTF = f"{ROOT}/reference/gencode/gencode.v26lift37.annotation.gtf.gz"
OUT = f"{ROOT}/results/magma/shared_gene_analysis/cluster_preserving_enrichment.tsv"
BRAIN_PREFIX = "Brain_"
AUTOSOMES = {str(i) for i in range(1, 23)}
rng = np.random.default_rng(SEED)
sys.stdout.reconfigure(encoding="utf-8")

blocks = pd.read_csv(BLOCK_FILE, sep="\t")
blocks.columns = [c.strip() for c in blocks.columns]
blocks["chr"] = blocks["chr"].astype(str).str.replace("chr", "", regex=False).str.strip()
blocks = blocks[blocks["chr"].isin(AUTOSOMES)].reset_index(drop=True)


def bh_fdr(p):
    p = np.asarray(p, float)
    i = np.argsort(p)
    q = np.empty(len(p))
    q[i] = np.minimum.accumulate((p[i] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def place(genes, pos):
    """Genes in genome order with their LD block; a gene without a position is its own unit."""
    d = pd.DataFrame({"gene": sorted(genes)})
    p = [pos(g) for g in d.gene]
    d["chr"] = [x[0] if x and x[0] in AUTOSOMES else "" for x in p]
    d["mid"] = [x[1] if x and x[0] in AUTOSOMES else -1 for x in p]
    d["block"] = -1
    for c, b in blocks.groupby("chr"):
        b = b.sort_values("start")
        m = (d.chr == c).to_numpy()
        i = np.searchsorted(b.start.astype(int), d.mid[m], side="right") - 1
        ok = (i >= 0) & (d.mid[m].to_numpy() < b.stop.astype(int).to_numpy()[np.clip(i, 0, None)])
        d.loc[m, "block"] = np.where(ok, b.index.to_numpy()[np.clip(i, 0, None)], -1)
    lone = (d.block < 0).to_numpy()
    d.loc[lone, "block"] = 10 ** 6 + np.arange(lone.sum())
    d["c"] = pd.to_numeric(d.chr, errors="coerce").fillna(99)
    return d.sort_values(["c", "mid", "gene"], kind="stable").reset_index(drop=True)


def test(label, genes, sig_ad, sig_scz, pos, expect):
    d = place(genes, pos)
    a, s = d.gene.isin(sig_ad).to_numpy(), d.gene.isin(sig_scz).to_numpy()
    obs = int((a & s).sum())
    assert (int(a.sum()), int(s.sum()), obs) == expect, (label, a.sum(), s.sum(), obs)
    n = len(d)
    # circular shift, all shifts at once (cross-correlation)
    ov = np.rint(np.fft.irfft(np.conj(np.fft.rfft(a.astype(float))) * np.fft.rfft(s.astype(float)), n=n))[1:]
    # block move: genes sorted by unit, then genome order
    o = np.argsort(pd.factorize(d.block)[0], kind="stable")
    a, s, unit = a[o], s[o], pd.factorize(d.block)[0][o]
    size = np.bincount(unit)
    first = np.concatenate([[0], np.cumsum(size)[:-1]])
    order = np.argsort(size, kind="stable")
    rank = np.empty(len(size), int)
    rank[order] = np.arange(len(size))

    def dead_end(todo, k, used):
        """True if a remaining cluster has no unused block of sufficient size within its window."""
        for b in todo:
            near = order[max(rank[b] - RANK_WINDOW, 0):rank[b] + RANK_WINDOW + 1]
            if not (~used[near] & (size[near] >= k[b])).any():
                return True
        return False

    redraws = [0]

    def moved(k):
        hit = np.flatnonzero(k)
        todo = None
        while todo is None or todo.size:
            if todo is not None:
                redraws[0] += 1
            target, used, todo, rounds = np.full(len(size), -1), np.zeros(len(size), bool), hit, 0
            while todo.size:
                t = order[np.clip(rank[todo] + rng.integers(-RANK_WINDOW, RANK_WINDOW + 1, todo.size),
                                  0, len(size) - 1)]
                new = np.zeros(todo.size, bool)
                new[np.unique(t, return_index=True)[1]] = True
                ok = new & ~used[t] & (size[t] >= k[todo])
                used[t[ok]] = True
                target[todo[ok]] = t[ok]
                todo = todo[~ok]
                rounds += 1
                if rounds % 100 == 0 and dead_end(todo, k, used):
                    break
        kk, t = k[hit], target[hit]
        start = first[t] + (rng.random(len(hit)) * (size[t] - kk + 1)).astype(int)
        v = np.zeros(n, bool)
        v[np.repeat(start, kk) + np.arange(kk.sum()) - np.repeat(np.cumsum(kk) - kk, kk)] = True
        return v

    ka, ks = np.bincount(unit, weights=a).astype(int), np.bincount(unit, weights=s).astype(int)
    null = np.array([np.count_nonzero(moved(ka) & moved(ks)) for _ in range(N_PERM)])
    r = dict(label=label, universe_n=n, K=int(a.sum()), n=int(s.sum()), observed_overlap=obs,
             blocks_with_sig_AD=int((ka > 0).sum()), blocks_with_sig_SCZ=int((ks > 0).sum()),
             blocks_with_shared_genes=int(len(np.unique(unit[a & s]))),
             block_move_null_mean=round(float(null.mean()), 3), block_move_null_p95=float(np.percentile(null, 95)),
             block_move_p=(np.sum(null >= obs) + 1) / (N_PERM + 1), block_move_n_perm=N_PERM,
             shift_null_mean=round(float(ov.mean()), 3), shift_null_p95=float(np.percentile(ov, 95)),
             shift_p=(np.sum(ov >= obs) + 1) / (len(ov) + 1), shift_n=len(ov),
             block_move_redraws=redraws[0])
    print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    return r


out = []
# MAGMA, 29 genes: positions by Entrez ID from MAGMA's own output
entrez = {}
for t in ("AD", "SCZ"):
    g = pd.read_csv(f"{ROOT}/results/magma/{t}_genes.genes.out.txt", sep=r"\s+")
    for e, c, x, y in zip(g.GENE, g.CHR, g.START, g.STOP):
        entrez.setdefault(int(e), (str(c), (int(x) + int(y)) // 2))
ad, scz = (pd.read_csv(f"{ROOT}/results/magma/{t}_gene_pval.tsv", sep="\t") for t in ("AD", "SCZ"))
sym = {}
for t in (ad, scz):
    for g, e in zip(t["gene"], t["ensembl"]):   # the column named "ensembl" holds Entrez gene IDs
        sym.setdefault(g, int(e))
both = set(ad["gene"]) & set(scz["gene"])
out.append(test("MAGMA 29-gene overlap (AD P<2.5e-6, SCZ P<2.5e-6)", both,
                set(ad.gene[ad.gene_p < 2.5e-6]), set(scz.gene[scz.gene_p < 2.5e-6]),
                lambda g: entrez.get(sym.get(g)), (170, 632, 29)))

# TWAS, 144 and 115 genes: positions by Ensembl gene ID (GENCODE v26 on GRCh37)
ens = {}
with gzip.open(GENCODE_GTF, "rt") as f:
    for line in f:
        c = line.split("\t", 9)
        if len(c) >= 9 and c[2] == "gene":
            ens.setdefault(re.search(r'gene_id "([^".]+)', c[8]).group(1),
                           (c[0].replace("chr", ""), (int(c[3]) + int(c[4])) // 2))
sp = pd.read_csv(f"{ROOT}/results/twas/spredixcan_all.tsv.gz", sep="\t",
                 usecols=["gene", "gene_name", "pvalue", "tissue", "trait"])
sm = pd.read_csv(f"{ROOT}/results/twas/smultixcan_all.tsv.gz", sep="\t",
                 usecols=["gene", "gene_name", "pvalue", "trait"])
sm["pvalue"] = pd.to_numeric(sm.pvalue, errors="coerce")
name = {}
for t in (sp, sm):
    for gid, g in zip(t.gene, t.gene_name):
        name.setdefault(g, str(gid).split(".")[0])
sp = sp[sp.tissue.str.startswith(BRAIN_PREFIX)]
for tab, label, expect in ((sp, "TWAS 144-gene overlap (S-PrediXcan, brain-only, FDR<5%)", (551, 2453, 144)),
                           (sm, "TWAS 115-gene overlap (S-MultiXcan, FDR<5%)", (482, 2180, 115))):
    tested, sig = {}, {}
    for t in ("AD", "SCZ"):
        x = tab[tab.trait == t].dropna(subset=["pvalue"])
        q = bh_fdr(x.pvalue)
        tested[t], sig[t] = set(x.gene_name), set(x.gene_name[q < 0.05])
    out.append(test(label, tested["AD"] & tested["SCZ"], sig["AD"], sig["SCZ"],
                    lambda g: ens.get(name.get(g)), expect))

pd.DataFrame(out).to_csv(OUT, sep="\t", index=False, float_format="%.6g", lineterminator="\n")
print("Saved:", OUT)
