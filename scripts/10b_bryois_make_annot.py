#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 10 (Cell-type heritability): Helper called by 10b: BED -> LDSC .annot.gz
# Manuscript: -
# Run on: Local (Windows; Python)
# Main outputs: reference/bryois_sc_ldsc/annot/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Custom make_annot for LDSC — no pybedtools required.
Creates LDSC .annot.gz files from a BED file and a BIM file.

BED:  0-based, half-open [start, end)
BIM:  1-based positions
Rule: SNP at position p (1-based) is in region [start, end) when start < p <= end
"""

import sys
import gzip
import argparse
import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--bed-file",   required=True)
    p.add_argument("--bimfile",    required=True)
    p.add_argument("--annot-file", required=True)
    return p.parse_args()


def snps_in_regions(snp_bp: np.ndarray, starts: np.ndarray, ends: np.ndarray) -> np.ndarray:
    """Binary-search approach: O(N log N) after merging overlapping intervals."""
    if len(starts) == 0:
        return np.zeros(len(snp_bp), dtype=np.int8)

    order = np.argsort(starts)
    s, e = starts[order], ends[order]

    ms, me = [s[0]], [e[0]]
    for i in range(1, len(s)):
        if s[i] <= me[-1]:
            if e[i] > me[-1]:
                me[-1] = e[i]
        else:
            ms.append(s[i])
            me.append(e[i])
    ms = np.array(ms, dtype=np.int64)
    me = np.array(me, dtype=np.int64)

    idx = np.searchsorted(ms, snp_bp, side="right") - 1
    result = np.zeros(len(snp_bp), dtype=np.int8)
    valid = idx >= 0
    result[valid] = (snp_bp[valid] <= me[idx[valid]]).astype(np.int8)
    return result


def main():
    args = parse_args()

    bed = pd.read_csv(
        args.bed_file, sep="\t", header=None, comment="#",
        names=["chr", "start", "end"], usecols=[0, 1, 2],
        dtype={"start": np.int64, "end": np.int64},
    )
    bed["chr_s"] = bed["chr"].astype(str).str.lstrip("chr")
    bed = bed[bed["chr_s"].str.match(r"^\d+$")].copy()
    bed["chr_i"] = bed["chr_s"].astype(int)

    bim = pd.read_csv(
        args.bimfile, sep=r"\s+", header=None,
        names=["CHR", "SNP", "CM", "BP", "A1", "A2"],
    )

    annot = np.zeros(len(bim), dtype=np.int8)
    for chrom in bim["CHR"].unique():
        mask = (bim["CHR"] == chrom).values
        bed_c = bed[bed["chr_i"] == chrom]
        if len(bed_c) == 0:
            continue
        annot[mask] = snps_in_regions(
            bim.loc[mask, "BP"].values,
            bed_c["start"].values,
            bed_c["end"].values,
        )

    out = bim[["CHR", "BP", "SNP", "CM"]].copy()
    out["ANNOT"] = annot

    with gzip.open(args.annot_file, "wt") as f:
        out.to_csv(f, sep="\t", index=False)

    print(f"  {annot.sum()}/{len(annot)} SNPs annotated: {args.annot_file}", flush=True)


if __name__ == "__main__":
    main()
