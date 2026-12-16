# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 06 (Colocalization): coloc (Wakefield ABF) at MAGMA/TWAS loci, including chr17q23 (ACE)
# Manuscript: Sec 3.5; Table 3
# Run on: Local (Windows; Python)
# Main outputs: results/coloc/coloc_results_CANONICAL.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Step 13a: Bayesian Colocalization Analysis
Giambartolomei et al. 2014 (coloc) method using Wakefield Approximate Bayes Factors
Tests whether AD and SCZ share the same causal variant at each MAGMA/TWAS locus.
"""
import argparse
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from coloc_common import (load_ad_bellenguez, load_scz_pgc3_hg38, merge_traits,
                          lead_summary, run_coloc)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")

ROOT    = Path("C:/AD_Schizo")
RAW     = ROOT / "data" / "raw"
RESULTS = ROOT / "results" / "coloc"
RESULTS.mkdir(parents=True, exist_ok=True)

RAW_AD  = RAW / "bellenguez2022_AD.tsv.gz"                       # GRCh38
RAW_SCZ = RAW / "pgc3_SCZ.tsv.gz"                                # GRCh37
CHAIN   = ROOT / "reference" / "liftover" / "hg19ToHg38.over.chain.gz"

# The Bayes factors, the posterior probabilities (priors p1 = p2 = 1e-4, p12 = 1e-5), the
# variant key used to merge the two GWAS and the file readers are in coloc_common.py, which
# 13g and 13h use as well. See that file for the R1 correction of the merge (2026-12-15):
# the two GWAS are now matched on chromosome, position and the unordered, strand-normalized
# allele pair, so variants whose effect allele is the reference allele are no longer dropped.

# ──────────────────────────────────────────────────────────
# 4. Define loci from MAGMA + TWAS shared genes
# ──────────────────────────────────────────────────────────
def define_loci():
    """
    Group MAGMA shared genes into loci (merge within 1Mb of each other).
    Returns list of (locus_name, chrom, center_hg38, gene_list).
    """
    magma_f = ROOT / "results" / "magma" / "shared_gene_analysis" / \
              "01_shared_genes_annotated.tsv"
    if not magma_f.exists():
        logging.error("MAGMA file not found")
        return []

    mg = pd.read_csv(magma_f, sep="\t")
    # Need chromosome positions — use NCBI gene positions from MAGMA output
    # The file has: gene, ensembl, chr, ...
    # We need start/end positions. Let's use the MAGMA annotated gene file.
    # Fallback: use known positions for our key genes
    # Try to get gene coords from MAGMA gene analysis output
    magma_annot = ROOT / "results" / "magma" / "ad_scz_magma.genes.annot"
    if not magma_annot.exists():
        magma_annot = next(ROOT.glob("results/magma/*.genes.annot"), None)

    gene_coords = {}
    if magma_annot and Path(magma_annot).exists():
        with open(magma_annot) as f:
            for line in f:
                if line.startswith("GENE") or line.startswith("#"):
                    continue
                parts = line.strip().split()
                if len(parts) >= 4:
                    gene_id = parts[0]
                    try:
                        chrom = int(parts[1])
                        start = int(parts[2])
                        stop  = int(parts[3])
                        gene_coords[gene_id] = (chrom, start, stop)
                    except Exception:
                        pass

    # Known loci from our analysis (hg38 coordinates)
    KNOWN_LOCI = [
        ("MHC",       6,  29_000_000,  34_000_000, ["HLA-DQA1","HLA-DQB1","HLA-DRA","BTNL2","SPI1"]),
        ("16p11.2",  16,  28_500_000,  30_100_000, ["INO80E","PPP4C","TAOK2","ASPHD1","TBX6","HIRIP3"]),
        ("17q21_MAPT",17,  43_500_000,  46_000_000, ["MAPT","KANSL1","CRHR1","LRRC37A"]),
        ("BIN1",      2, 127_000_000, 128_500_000, ["BIN1"]),
        ("ACE",      17,  63_400_000,  63_700_000, ["ACE"]),
        ("GRN_19q",  19,  50_000_000,  50_600_000, ["GRN","TMEM106B"]),
        ("JAZF1_7p", 7,   27_700_000,  28_600_000, ["JAZF1"]),
        ("PPP4C_16",  16,  28_500_000,  30_100_000, None),  # same as 16p11.2 — skip duplicate
    ]
    # Deduplicate by (chrom, start)
    seen = set()
    loci = []
    for name, chrom, start, end, genes in KNOWN_LOCI:
        key = (chrom, start)
        if key in seen or genes is None:
            continue
        seen.add(key)
        loci.append((name, chrom, start, end, genes))

    return loci

# ──────────────────────────────────────────────────────────
# 5. Run coloc for all loci
# ──────────────────────────────────────────────────────────
def run_coloc_all(only=None):
    loci = define_loci()
    if only:
        loci = [l for l in loci if l[0] == only]
        if not loci:
            logging.error(f"No locus named {only}")
            return
    logging.info(f"Testing {len(loci)} loci")

    results = []
    for locus_name, chrom, start, end, genes in loci:
        logging.info(f"  Locus {locus_name} chr{chrom}:{start:,}-{end:,} ...")

        # Load AD data (hg38 already)
        ad_df = load_ad_bellenguez(RAW_AD, chrom, start, end)
        if len(ad_df) < 10:
            logging.warning(f"    AD: only {len(ad_df)} SNPs — skipping")
            continue

        # Load SCZ data (hg19→hg38 liftover)
        scz_df = load_scz_pgc3_hg38(RAW_SCZ, CHAIN, chrom, start, end)
        if len(scz_df) < 10:
            logging.warning(f"    SCZ: only {len(scz_df)} SNPs — skipping")
            continue

        # Same variants in both GWAS (position + unordered, strand-normalized allele pair)
        merged = merge_traits(ad_df, scz_df)
        n_snps = len(merged)
        if n_snps < 5:
            logging.warning(f"    Only {n_snps} shared SNPs after merge — skipping")
            continue

        pp = run_coloc(merged)
        lead = lead_summary(merged)

        row = {
            "locus":       locus_name,
            "chr":         chrom,
            "start":       start,
            "end":         end,
            "genes":       ",".join(genes) if genes else "",
            "n_snps":      n_snps,
            "n_snps_AD":   len(ad_df),
            "n_snps_SCZ":  len(scz_df),
            "lead_AD":     lead["lead_AD"],
            "lead_SCZ":    lead["lead_SCZ"],
            "same_lead":   lead["same_lead"],
            "min_P_AD":    lead["min_P_AD"],
            "min_P_SCZ":   lead["min_P_SCZ"],
        }
        row.update(pp)
        results.append(row)

        logging.info(f"    PP.H4={pp['PP.H4']:.3f}  PP.H3={pp['PP.H3']:.3f}  "
                     f"PP.H0={pp['PP.H0']:.3f}")

    if not results:
        logging.warning("No loci had sufficient data for coloc")
        return

    out = pd.DataFrame(results).sort_values("PP.H4", ascending=False)
    # Canonical output name (2026-06-22): the formula above is now correct,
    # so this script's own output is the single source of truth -- no
    # separate "_FIXED" companion file needed going forward.
    out_name = "coloc_results_CANONICAL.tsv" if not only else f"coloc_results_{only}_only.tsv"
    out.to_csv(RESULTS / out_name, sep="\t", index=False)
    logging.info(f"\nSaved {out_name} ({len(out)} loci)")

    print("\n" + "="*70)
    print("COLOCALIZATION RESULTS (sorted by PP.H4)")
    print("="*70)
    print(out[["locus","genes","n_snps","PP.H4","PP.H3","PP.H1","PP.H2","min_P_AD","min_P_SCZ"]].to_string())

    # Summary
    h4_strong = out[out["PP.H4"] >= 0.8]
    h4_moderate = out[(out["PP.H4"] >= 0.5) & (out["PP.H4"] < 0.8)]
    print(f"\nStrong coloc (PP.H4>=0.8):    {len(h4_strong)} loci: {list(h4_strong['locus'])}")
    print(f"Moderate coloc (PP.H4>=0.5):  {len(h4_moderate)} loci: {list(h4_moderate['locus'])}")

# ──────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--locus", help="Run only a specific locus name")
    args = ap.parse_args()
    run_coloc_all(args.locus)
