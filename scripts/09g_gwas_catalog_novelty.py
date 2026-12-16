# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): Extracts GWAS Catalog records for the 29 genes; the reported classification is the manually reviewed gwas_catalog_novelty_TIERED_2026-07-04.tsv
# Manuscript: Sec 2.3; Table 2; Table S6
# Run on: Local (Windows; Python)
# Main outputs: results/magma/shared_gene_analysis/gwas_catalog_novelty*.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Real GWAS Catalog novelty check for the 29 real-MAGMA shared AD-SCZ genes.
Supersedes the unsourced "7 novel / 15 SCZ-known / 4 AD-known / 3 both-known"
claim in an earlier internal draft, which had no backing script or saved output
(found during an internal audit, 2026-07-04).

Data: EBI GWAS Catalog full associations download (2026-06-22 release),
reference/gwas_catalog/gwas-catalog-download-associations-v1.0-full.tsv
Downloaded fresh 2026-07-04 (not previously present in the repo).

Method: for each of the 29 shared genes, scan MAPPED_GENE only (word-boundary
gene-symbol match), restricted to genome-wide-significant rows (P-VALUE < 5e-8,
standard GWAS Catalog convention), and check whether DISEASE/TRAIT contains
"Alzheimer" (AD) and/or "Schizophrenia" (SCZ).

CORRECTED 2026-07-04 (v2, same day as v1): v1 also scanned REPORTED GENE(S),
which for CNV-region (16p11.2) and MHC-region papers lists every gene in the
whole associated region/haplotype block, not just the likely-causal gene —
e.g. a BTNL2-driven MHC association's REPORTED GENE(S) field lists ~40
neighboring genes including TSBP1, giving TSBP1 a false "known" hit. Found by
cross-checking against talk_15min.html's independently-sourced gene-by-gene
novelty table, which disagreed with v1 on 9/29 genes. MAPPED_GENE is GWAS
Catalog's own curated gene assignment (nearest/overlapping gene) and does not
have this problem to nearly the same degree, though dense regions can still
list 2-3 flanking genes when a SNP sits between them.

SUPERSEDED 2026-07-04 (same day): both v1 and v2's *aggregate* counts turned
out to be wrong in different directions — v2's naive "MAPPED_GENE only" rule
also throws away legitimate short/specific REPORTED GENE(S) calls (e.g. ALDOA,
ASPHD1 are individually named in Ripke et al. 2014's own reported-gene list
for the 16p11.2 signal, just not as any row's MAPPED_GENE). The real fix
needed manual per-gene review of the actual matched records, not another
matching-rule tweak. Final, manually-verified classification is in
results/magma/shared_gene_analysis/gwas_catalog_novelty_TIERED_2026-07-04.tsv
(included in this repository's results/) — use that file, not this
script's output, for the manuscript. This script is kept only as the
data-extraction step that made the manual review possible.
"""
import csv
import re
import sys

REPO = "C:/AD_Schizo"
GENE_FILE = f"{REPO}/results/magma/shared_genes.tsv"
CATALOG = f"{REPO}/reference/gwas_catalog/gwas-catalog-download-associations-v1.0-full.tsv"
OUT = f"{REPO}/results/magma/shared_gene_analysis/gwas_catalog_novelty.tsv"

with open(GENE_FILE) as f:
    r = csv.DictReader(f, delimiter="\t")
    genes = [row["gene"] for row in r]
assert len(genes) == 29, f"expected 29 shared genes, got {len(genes)}"

gene_pat = {g: re.compile(r"(?<![A-Za-z0-9])" + re.escape(g) + r"(?![A-Za-z0-9])") for g in genes}
hit_ad = {g: [] for g in genes}
hit_scz = {g: [] for g in genes}

csv.field_size_limit(sys.maxsize)
n_rows = 0
with open(CATALOG, encoding="utf-8", errors="replace") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        n_rows += 1
        pval = row.get("P-VALUE", "")
        try:
            if pval == "" or float(pval) >= 5e-8:
                continue
        except ValueError:
            continue
        trait = row.get("DISEASE/TRAIT", "") or ""
        is_ad = "alzheimer" in trait.lower()
        is_scz = "schizophrenia" in trait.lower()
        if not (is_ad or is_scz):
            continue
        genefield = row.get("MAPPED_GENE", "") or ""
        for g in genes:
            if gene_pat[g].search(genefield):
                if is_ad:
                    hit_ad[g].append((row.get("PUBMEDID", ""), trait, pval))
                if is_scz:
                    hit_scz[g].append((row.get("PUBMEDID", ""), trait, pval))

print(f"Scanned {n_rows} GWAS Catalog rows.", file=sys.stderr)

with open(OUT, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["gene", "ad_prior_hits", "scz_prior_hits", "category", "example_ad_pmid", "example_scz_pmid"])
    counts = {"novel": 0, "scz_known_ad_new": 0, "ad_known_scz_new": 0, "both_known": 0}
    for g in genes:
        a, s = hit_ad[g], hit_scz[g]
        if a and s:
            cat = "both_known"
        elif s and not a:
            cat = "scz_known_ad_new"
        elif a and not s:
            cat = "ad_known_scz_new"
        else:
            cat = "novel"
        counts[cat] += 1
        w.writerow([g, len(a), len(s), cat,
                    a[0][0] if a else "", s[0][0] if s else ""])

print(counts, file=sys.stderr)
