# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 09 (Gene-based association (MAGMA)): Assigns the prior-evidence tiers of the 29 shared genes from the GWAS Catalog (2026-06-22 release)
# Manuscript: Sec 2.3, 3.4; Table 4; Table S6
# Run on: Local (Windows; Python)
# Main outputs: results/magma/shared_gene_analysis/gwas_catalog_novelty*.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
09g_gwas_catalog_novelty.py

Prior genome-wide-significant evidence for AD and SCZ in the GWAS Catalog, for each of the 29 genes
that MAGMA finds in both traits.

Input: GWAS Catalog, all associations v1.0, release 2026-06-22
  https://ftp.ebi.ac.uk/pub/databases/gwas/releases/2026/06/22/gwas-catalog-associations-full.zip
  (66,595,518 bytes, sha256 2fe85966df445dd2730caa7c02f9c3cc5d2aa35d674d05f1581fda4f21e13f97),
  unpacked to reference/gwas_catalog/.

Rules (Methods 2.3)
  entry       P-VALUE < 5e-8, and "Alzheimer" or "schizophrenia" in DISEASE/TRAIT. Traits measured in
              patients, such as drug response, are left out.
  gene name   a whole symbol. MAPPED_GENE and REPORTED GENE(S) are split at " - ", "," and ";", so
              KCTD13-DT is not KCTD13 and TSBP1-AS1 is not TSBP1. Former HGNC symbols count, and the
              readthrough gene LINC02210-CRHR1 counts for CRHR1.
  confirmed   the gene is in MAPPED_GENE of an entry (it contains the SNP or flanks an intergenic SNP).
  locus_only  the gene is only in a REPORTED GENE(S) list of at most 16 genes. Longer lists are not
              counted; those that name one of the 29 genes have 29 to 126 genes and lie in the MHC.
  none        no such entry.

Correction of 2026-12-24. The first version read "-" in MAPPED_GENE as the end of a gene name, so it
counted the entries of KCTD13-DT for KCTD13 (5 for SCZ) and those of TSBP1-AS1 for TSBP1 (6 for AD).
The tier file of 2026-07-04, which was made by hand from that output, also missed the former symbol
C16orf92 of FIMP1 and gave SPPL2C a tier for P=6.7e-8. The tiers are now written by this script.

Outputs (results/magma/shared_gene_analysis/)
  gwas_catalog_novelty.tsv                      counts and tiers per gene
  gwas_catalog_novelty_TIERED_2026-12-24.tsv    tiers with their sources (Table 4, Table S6)
  gwas_catalog_novelty_ENTRIES_2026-12-24.tsv   every matching entry, counted or not, with the reason
"""
import csv
import re
import sys
from collections import Counter

REPO = "C:/AD_Schizo"
GENE_FILE = f"{REPO}/results/magma/shared_genes.tsv"
CATALOG = f"{REPO}/reference/gwas_catalog/gwas-catalog-download-associations-v1.0-full.tsv"
OUTDIR = f"{REPO}/results/magma/shared_gene_analysis"
OUT = f"{OUTDIR}/gwas_catalog_novelty.tsv"
OUT_TIERS = f"{OUTDIR}/gwas_catalog_novelty_TIERED_2026-12-24.tsv"
OUT_ENTRIES = f"{OUTDIR}/gwas_catalog_novelty_ENTRIES_2026-12-24.tsv"

P_MAX = 5e-8      # genome-wide significance, strictly below
MAX_LIST = 16     # longest REPORTED GENE(S) list that is counted

# Former symbols of the 29 genes (HGNC, 2026-12-24); the other 17 genes have none.
FORMER = {
    "ARL17B": ["ARL17"], "CLU": ["CLI", "APOJ"], "CRHR1": ["CRHR"], "FIMP1": ["C16orf92"],
    "HLA-DQB1": ["HLA-DQB"], "HLA-DRA": ["HLA-DRA1"], "INO80E": ["CCDC95"], "KANSL1": ["KIAA1267"],
    "MAPT": ["DDPAC", "MAPTL"], "TLCD3B": ["FAM57B"], "TSBP1": ["C6orf10"], "WNT3": ["INT4"],
}
# LINC02210-CRHR1 is a readthrough gene that includes CRHR1. LRRC27A is no HGNC symbol: the entry of
# PMID 25778476 writes it for LRRC37A, the gene named in the article (Jun et al., KANSL1/LRRC37A).
OTHER_NAMES = {"CRHR1": ["LINC02210-CRHR1"], "LRRC37A": ["LRRC27A"]}

# GWAS of the disorder itself, including by-proxy cases, APOE strata and age of onset.
OWN_TRAITS = {
    "alzheimer's disease", "alzheimer's disease (late onset)", "late-onset alzheimer's disease",
    "alzheimer's disease in apoe e4+ carriers", "alzheimer's disease in apoe e4- carriers",
    "alzheimer's disease (adjusted for apoe e4 dosage)", "alzheimer's disease (age of onset)",
    "alzheimer's disease (age of onset) in apoe e4 non-carriers",
    "alzheimer's disease (age of onset) (adjusted for apoe e4 carrier status)",
    "alzheimer's disease or family history of alzheimer's disease",
    "family history of alzheimer's disease", "maternal history of alzheimer's disease",
    "alzheimer's disease or related dementias",
    "alzheimer's disease, proxy alzheimer's disease or related dementias",
    "schizophrenia",
}
IN_PATIENTS = ("clozapine", "antipsychotic", "response to")

# Reports outside the Catalog tiers. They do not change a tier.
WU = "PMID 36805283 (Wu Y 2023), SMR with single-cell brain eQTL data"
OTHER_AD = {
    "SPPL2C": "PMID 33637690 (He L 2021), rs12373123, age of onset, APOE e4 non-carriers, P=6.67E-8; in the Catalog as 7E-8",
    "NSF": "PMID 33637690 (He L 2021), rs199533, age of onset, P=1E-7 in APOE e4 non-carriers and 4E-7 in all; both in the Catalog. "
           "PMID 32651314 (Fan KH 2020), rs199533, exome study of cases and controls without APOE e4, P=2.88E-7",
    "STH": "PMID 12032355 (Conrad C 2002), candidate-gene study of Q7R in late-onset AD; later studies differ, meta-analysis PMID 28211174 (Huang R 2017)",
    "LRRC37A": WU, "MAPT": WU, "ARL17B": WU,
    "ALDOA": "PMID 42951976 (Uffelmann E 2026), rs9939774, P=1E-9; added to the Catalog after the release used",
    "TLCD3B": "PMID 42951976 (Uffelmann E 2026), rs9939774, P=1E-9; added to the Catalog after the release used",
}
OTHER_SCZ = {"NSF": WU, "LRRC37A": WU, "MAPT": WU, "ARL17B": WU, "ASPHD1": WU}


def symbols(field):
    """Whole gene symbols of a Catalog gene field."""
    return [s.strip() for s in re.split(r"\s+-\s+|\s*[,;]\s*|\s+x\s+", field or "") if s.strip()]


def trait_class(trait):
    t = trait.replace("\u2019", "'").strip().lower()
    if t in OWN_TRAITS:
        return "own"
    if any(w in t for w in IN_PATIENTS):
        return "in_patients"
    if "polygenic risk score" in t:
        return "polygenic_score"
    return "cross_trait"


with open(GENE_FILE, encoding="utf-8") as f:
    genes = [row["gene"] for row in csv.DictReader(f, delimiter="\t")]
assert len(genes) == 29, f"expected 29 shared genes, got {len(genes)}"
names = {g: {g, *FORMER.get(g, []), *OTHER_NAMES.get(g, [])} for g in genes}

csv.field_size_limit(10**9)
entries = []
n_rows = 0
with open(CATALOG, encoding="utf-8", errors="replace", newline="") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        n_rows += 1
        trait = row["DISEASE/TRAIT"] or ""
        disorders = [d for d, w in (("AD", "alzheimer"), ("SCZ", "schizophrenia")) if w in trait.lower()]
        if not disorders:
            continue
        try:
            p = float(row["P-VALUE"])
        except ValueError:
            continue
        mapped, reported = symbols(row["MAPPED_GENE"]), symbols(row["REPORTED GENE(S)"])
        cls = trait_class(trait)
        for g in genes:
            in_map = sorted(names[g] & set(mapped))
            in_rep = sorted(names[g] & set(reported))
            near = [s for s in mapped if s.startswith(g + "-") and s not in names[g]]
            if in_map:
                level, name = "MAPPED_GENE", in_map[0]
            elif in_rep:
                level, name = "REPORTED GENE(S)", in_rep[0]
            elif near:
                level, name = "none", near[0]
            else:
                continue
            if p >= P_MAX:
                reason = "P not below 5e-8"
            elif cls == "in_patients":
                reason = "measured in patients"
            elif level == "none":
                reason = "mapped to another gene"
            elif level == "REPORTED GENE(S)" and len(reported) > MAX_LIST:
                reason = f"list of more than {MAX_LIST} genes"
            else:
                reason = ""
            for d in disorders:
                entries.append({
                    "gene": g, "disorder": d, "level": level, "counted": "no" if reason else "yes",
                    "reason_not_counted": reason, "pmid": row["PUBMEDID"],
                    "first_author": row["FIRST AUTHOR"], "date": row["DATE"], "journal": row["JOURNAL"],
                    "trait": trait, "trait_class": cls, "snp": row["SNPS"], "p_value": row["P-VALUE"],
                    "name_in_catalog": name, "mapped_gene": row["MAPPED_GENE"],
                    "n_reported_genes": len(reported) if in_rep else "",
                })
print(f"{n_rows} Catalog rows read, {len(entries)} matching entries for the 29 genes", file=sys.stderr)


def study(e):
    s = f"PMID {e['pmid']} ({e['first_author']} {e['date'][:4]}"
    if e["name_in_catalog"] != e["gene"]:
        s += f", as {e['name_in_catalog']}"
    if e["trait_class"] != "own":
        s += ", " + e["trait_class"].replace("_", "-")
    return s + ")"


def summarize(g, d):
    """Tier, source text and counts of one gene for one disorder."""
    ok = [e for e in entries if e["gene"] == g and e["disorder"] == d and e["counted"] == "yes"]
    hits = [e for e in ok if e["level"] == "MAPPED_GENE"]
    lists = [e for e in ok if e["n_reported_genes"] != "" and e["n_reported_genes"] <= MAX_LIST]
    tier, base = ("confirmed", hits) if hits else ("locus_only", lists) if lists else ("none", [])
    source = ""
    if base:
        what = f"MAPPED_GENE, {len(hits)} entries" if hits else f"REPORTED GENE(S) only, {len(lists)} lists"
        if len(base) == 1:
            what = what.replace("entries", "entry").replace("lists", "list")
        source = what + ": " + ", ".join(dict.fromkeys(study(e) for e in sorted(base, key=lambda e: e["date"])))
    cross = "" if not base else "no" if any(e["trait_class"] == "own" for e in base) else "yes"
    return {"tier": tier, "source": source, "hits": hits, "lists": lists, "cross_only": cross}


def group(ad, scz):
    if ad == scz == "confirmed":
        return "both_gene_level"
    if ad == "confirmed" and scz == "locus_only":
        return "ad_gene_level_scz_locus_level"
    if ad == "none" and scz != "none":
        return "scz_only"
    if scz == "none" and ad != "none":
        return "ad_only"
    return "none" if ad == scz == "none" else "other"


ad = {g: summarize(g, "AD") for g in genes}
scz = {g: summarize(g, "SCZ") for g in genes}
groups = {g: group(ad[g]["tier"], scz[g]["tier"]) for g in genes}


def write(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


write(OUT, ["gene", "ad_prior_hits", "scz_prior_hits", "category", "example_ad_pmid", "example_scz_pmid",
            "ad_tier", "scz_tier", "ad_lists_counted", "scz_lists_counted",
            "ad_cross_trait_only", "scz_cross_trait_only"],
      [[g, len(ad[g]["hits"]), len(scz[g]["hits"]), groups[g],
        ad[g]["hits"][0]["pmid"] if ad[g]["hits"] else "", scz[g]["hits"][0]["pmid"] if scz[g]["hits"] else "",
        ad[g]["tier"], scz[g]["tier"], len(ad[g]["lists"]), len(scz[g]["lists"]),
        ad[g]["cross_only"], scz[g]["cross_only"]] for g in genes])

# *_cross_trait_only = yes: all entries at the level of the tier are cross-trait or polygenic-score GWAS.
write(OUT_TIERS, ["gene", "ad_tier", "scz_tier", "ad_source", "scz_source",
                  "ad_cross_trait_only", "scz_cross_trait_only", "ad_other_reports", "scz_other_reports"],
      [[g, ad[g]["tier"], scz[g]["tier"], ad[g]["source"], scz[g]["source"],
        ad[g]["cross_only"], scz[g]["cross_only"], OTHER_AD.get(g, ""), OTHER_SCZ.get(g, "")] for g in genes])

fields = list(entries[0])
entries.sort(key=lambda e: (e["gene"], e["disorder"], e["counted"] == "no", e["level"], e["date"], e["pmid"],
                            e["snp"], e["trait"]))
write(OUT_ENTRIES, fields, [[e[k] for k in fields] for e in entries])

counts = Counter(groups.values())
assert sum(counts.values()) == 29 and "other" not in counts, counts
for k in ("both_gene_level", "ad_gene_level_scz_locus_level", "scz_only", "ad_only", "none"):
    print(f"{k}\t{counts[k]}\t{', '.join(g for g in genes if groups[g] == k)}")
print("AD tier from cross-trait or polygenic-score GWAS only:", ", ".join(g for g in genes if ad[g]["cross_only"] == "yes"))
print("SCZ tier from cross-trait GWAS only:", ", ".join(g for g in genes if scz[g]["cross_only"] == "yes"))
long_lists = {e["n_reported_genes"] for e in entries if e["reason_not_counted"].startswith("list of more")}
short_lists = {e["n_reported_genes"] for e in entries if e["counted"] == "yes" and e["level"] == "REPORTED GENE(S)"}
print(f"genes in the counted lists: {min(short_lists)} to {max(short_lists)}; "
      f"in the lists not counted: {min(long_lists)} to {max(long_lists)}")
print("trait names of the matching entries:")
for (c, t), n in sorted(Counter((e["trait_class"], e["trait"]) for e in entries).items()):
    print(f"  {c}\t{n}\t{t}")
