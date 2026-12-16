# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 15 (Drug targets): Open Targets query for the MAGMA and TWAS shared genes
# Manuscript: Sec 2.11, 3.11; Table S3
# Run on: Local (Windows; Python)
# Main outputs: results/drug_targets/drug_target_raw.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Step 13b: Drug Target Enrichment Analysis
Maps shared AD-SCZ genes to approved/clinical-stage drugs via Open Targets API.
Identifies drug repurposing candidates, especially CNS-relevant drugs.
"""
import json
import logging
import urllib.request
import urllib.parse
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%H:%M:%S")

ROOT    = Path("C:/AD_Schizo")
RESULTS = ROOT / "results" / "drug_targets"
RESULTS.mkdir(parents=True, exist_ok=True)

# Open Targets GraphQL API
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

# ──────────────────────────────────────────────────────────
# 1. Load shared gene sets
# ──────────────────────────────────────────────────────────
def load_shared_genes():
    # MAGMA 36 shared genes
    magma_f = ROOT / "results" / "magma" / "shared_gene_analysis" / "01_shared_genes_annotated.tsv"
    magma_genes = []
    if magma_f.exists():
        mg = pd.read_csv(magma_f, sep="\t")
        magma_genes = mg["gene"].tolist()

    # TWAS shared genes (S-PrediXcan, brain-tissue-only as of 2026-08-03 -- see 12d_twas_brain_only_sensitivity.py)
    twas_f = ROOT / "results" / "twas" / "twas_shared_genes.tsv"
    twas_genes = []
    if twas_f.exists():
        tw = pd.read_csv(twas_f, sep="\t")
        twas_genes = tw["gene_name"].dropna().unique().tolist()

    all_shared = sorted(set(magma_genes) | set(twas_genes))
    logging.info(f"MAGMA: {len(magma_genes)} | TWAS: {len(twas_genes)} | Union: {len(all_shared)}")
    return magma_genes, twas_genes, all_shared

# ──────────────────────────────────────────────────────────
# 2. Query Open Targets for drug associations
# ──────────────────────────────────────────────────────────
def query_opentargets_gene(gene_symbol: str) -> list:
    """Query Open Targets for known drugs targeting a gene."""
    query = """
    query GeneKnownDrugs($symbol: String!) {
      target(ensemblId: $symbol) {
        id
        approvedSymbol
        approvedName
        knownDrugs {
          count
          rows {
            drug { name maxClinicalTrialPhase }
            disease { name }
            phase
            mechanismOfAction
          }
        }
      }
    }
    """
    # First resolve gene symbol to Ensembl ID
    search_query = """
    query SearchGene($q: String!) {
      search(queryString: $q, entityNames: ["target"]) {
        hits { id entity object { ... on Target { approvedSymbol approvedName } } }
      }
    }
    """
    try:
        body = json.dumps({"query": search_query,
                           "variables": {"q": gene_symbol}}).encode()
        req = urllib.request.Request(OT_URL, data=body,
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read())
        hits = data.get("data", {}).get("search", {}).get("hits", [])
        ensembl_id = None
        for h in hits:
            if (h.get("object", {}).get("approvedSymbol", "").upper()
                    == gene_symbol.upper()):
                ensembl_id = h["id"]
                break
        if not ensembl_id and hits:
            ensembl_id = hits[0]["id"]
        if not ensembl_id:
            return []

        # Now get drugs
        body2 = json.dumps({"query": query,
                            "variables": {"symbol": ensembl_id}}).encode()
        req2 = urllib.request.Request(OT_URL, data=body2,
                                      headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req2, timeout=15) as resp2:
            data2 = json.loads(resp2.read())
        target = data2.get("data", {}).get("target") or {}
        kd = target.get("knownDrugs") or {}
        rows = kd.get("rows", [])
        return rows
    except Exception as e:
        logging.debug(f"  OT query failed for {gene_symbol}: {e}")
        return []

# ──────────────────────────────────────────────────────────
# 3. Build curated drug-target knowledge base (fallback)
# ──────────────────────────────────────────────────────────
CURATED_DRUG_TARGETS = {
    # Gene: [(drug_name, phase, disease, mechanism)]
    "ACE":    [("Ramipril",      4, "Hypertension/CVD",   "ACE inhibitor"),
               ("Lisinopril",    4, "Hypertension/HF",    "ACE inhibitor"),
               ("Captopril",     4, "Hypertension",       "ACE inhibitor"),
               ("Perindopril",   3, "AD prevention trial","ACE inhibitor")],
    "MAPT":   [("Gosuranemab",   2, "AD/PSP",             "Anti-tau antibody"),
               ("Semorinemab",   2, "AD",                 "Anti-tau antibody"),
               ("BIIB080",       2, "AD",                 "Anti-tau ASO")],
    "BIN1":   [],  # No direct drug target yet
    "PPP4C":  [],
    "INO80E": [],
    "TAOK2":  [],  # No clinical-stage drug; pre-clinical kinase inhibitor research only
    "BTNL2":  [],
    "HLA-DRA":[],
    "SPI1":   [],
    # CHRNA2 (α2 subunit): Nicotine/Varenicline act on nAChRs broadly (primary target α4β2/α7);
    # CHRNA2 is a component subunit — not a primary specific target of these drugs.
    # Listed as pharmacological relevance, not direct targeting.
    "CHRNA2": [("Varenicline",   4, "Smoking cessation",  "nAChR partial agonist (α4β2 primary; α2 subunit expressed)")],
    "MAPK3":  [("Ulixertinib",   2, "Cancer",             "ERK inhibitor"),
               ("SCH772984",     1, "Cancer",             "ERK inhibitor")],
    "GRN":    [("AL001",         3, "FTD/GRN",            "PGRN-restoring antibody"),
               ("PR006A",        2, "GRN-FTD",            "Gene therapy")],
    "GDPD3":  [],
    "HLA-DQB1":[],
    "TBX6":   [],
    "CRHR1":  [("Pexacerfont",   2, "Anxiety/depression", "CRF1 antagonist"),
               ("Verucerfont",   2, "AUD",                "CRF1 antagonist")],
    "KANSL1": [],
    "JAZF1":  [],
    "POLR2E": [],
    "PLEKHM1":[],
}

# ──────────────────────────────────────────────────────────
# 4. Main analysis
# ──────────────────────────────────────────────────────────
def run():
    magma_genes, twas_genes, all_shared = load_shared_genes()
    shared_set  = set(all_shared)
    magma_set   = set(magma_genes)
    twas_set    = set(twas_genes)

    logging.info("Querying Open Targets for drug associations...")
    records = []
    # Use curated data first, then try OT API for additional genes
    queried = set()
    for gene in sorted(all_shared):
        in_magma = gene in magma_set
        in_twas  = gene in twas_set

        # Check curated database first
        curated = CURATED_DRUG_TARGETS.get(gene, None)
        if curated is not None:
            if curated:
                for drug, phase, disease, moa in curated:
                    records.append({
                        "gene": gene, "in_magma": in_magma, "in_twas": in_twas,
                        "drug": drug, "max_phase": phase, "disease": disease,
                        "mechanism": moa, "source": "curated"
                    })
            else:
                records.append({
                    "gene": gene, "in_magma": in_magma, "in_twas": in_twas,
                    "drug": None, "max_phase": None, "disease": None,
                    "mechanism": None, "source": "curated_no_drug"
                })
            queried.add(gene)

    # Try OT API for genes not in curated list
    ot_genes = [g for g in all_shared if g not in queried]
    logging.info(f"Querying Open Targets API for {len(ot_genes)} additional genes...")
    for gene in ot_genes:
        rows = query_opentargets_gene(gene)
        if rows:
            for row in rows[:5]:  # top 5 per gene
                drug = row.get("drug", {})
                dis  = row.get("disease", {})
                records.append({
                    "gene": gene, "in_magma": gene in magma_set,
                    "in_twas": gene in twas_set,
                    "drug": drug.get("name"),
                    "max_phase": drug.get("maxClinicalTrialPhase"),
                    "disease": dis.get("name"),
                    "mechanism": row.get("mechanismOfAction"),
                    "source": "OpenTargets"
                })
        else:
            records.append({
                "gene": gene, "in_magma": gene in magma_set,
                "in_twas": gene in twas_set,
                "drug": None, "max_phase": None, "disease": None,
                "mechanism": None, "source": "OpenTargets_no_drug"
            })

    df = pd.DataFrame(records)
    df.to_csv(RESULTS / "drug_target_raw.tsv", sep="\t", index=False)

    # ── Summary ──
    druggable = df[df["drug"].notna() & (df["max_phase"].notna())]
    approved  = druggable[druggable["max_phase"].astype(float) >= 4]
    clinical  = druggable[(druggable["max_phase"].astype(float) >= 2) &
                          (druggable["max_phase"].astype(float) < 4)]

    print("\n" + "="*70)
    print("DRUG TARGET ANALYSIS RESULTS")
    print("="*70)
    print(f"Total shared genes queried:  {len(all_shared)}")
    print(f"Genes with drug associations:{druggable['gene'].nunique()}")
    print(f"  Approved drugs (Phase 4):  {approved['gene'].nunique()} genes")
    print(f"  Clinical trials (Ph 2-3):  {clinical['gene'].nunique()} genes")
    print()

    print("── Approved drug targets ──")
    for gene in sorted(approved["gene"].unique()):
        subset = approved[approved["gene"] == gene]
        tag = "(MAGMA)" if gene in magma_set else "(TWAS)"
        for _, row in subset.iterrows():
            print(f"  {gene} {tag}: {row['drug']} [{row['mechanism']}] — {row['disease']}")
        print()

    print("── Phase 2-3 clinical drug targets ──")
    for gene in sorted(clinical["gene"].unique()):
        subset = clinical[clinical["gene"] == gene]
        tag = "(MAGMA)" if gene in magma_set else "(TWAS)"
        for _, row in subset.iterrows():
            print(f"  {gene} {tag}: {row['drug']} [Ph{int(row['max_phase'])}] "
                  f"[{row['mechanism']}] — {row['disease']}")
        print()

    # ── Enrichment test ──
    # Is the shared gene set enriched for druggable genes?
    # Background: ~4,479 druggable genes in genome (DrugEBIlity estimate)
    # NOTE (2026-06-17 methodology review): n_genome/n_druggable_genome below are
    # round-number approximations, not pulled from a cited reference file, and the
    # candidate-side "druggable" count mixes two different annotation completeness
    # levels (curated dict checked first, Open Targets API as fallback for the rest)
    # -- so this Fisher's test is a rough sanity check, not a rigorously-posed
    # enrichment test. Not currently quoted in presentation.html; treat any future
    # reuse of this p-value with that caveat.
    n_genome   = 20_000
    n_druggable_genome = 4_500  # approximate
    n_shared   = len(all_shared)
    n_shared_druggable = druggable["gene"].nunique()

    # Fisher's exact: [[druggable shared, non-druggable shared],
    #                  [druggable not-shared, non-druggable not-shared]]
    a = n_shared_druggable
    b = n_shared - n_shared_druggable
    c = n_druggable_genome - a
    d = n_genome - n_druggable_genome - b
    odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    print(f"── Drug target enrichment ──")
    print(f"  Shared genes druggable: {a}/{n_shared} ({100*a/n_shared:.1f}%)")
    print(f"  Background:             {n_druggable_genome}/{n_genome} ({100*n_druggable_genome/n_genome:.1f}%)")
    print(f"  Fisher OR={odds:.2f}, p={p:.4f}")

    # Save clean summary
    summary = druggable.groupby("gene").agg(
        max_phase=("max_phase","max"),
        drugs=("drug",lambda x: "|".join(x.dropna().unique())),
        mechanisms=("mechanism", lambda x: "|".join(x.dropna().unique())),
        diseases=("disease", lambda x: "|".join(x.dropna().unique()[:3])),
    ).reset_index()
    summary["in_magma"] = summary["gene"].isin(magma_set)
    summary["in_twas"]  = summary["gene"].isin(twas_set)
    summary = summary.sort_values("max_phase", ascending=False)
    summary.to_csv(RESULTS / "drug_targets_summary.tsv", sep="\t", index=False)
    logging.info(f"Saved drug_targets_summary.tsv")

if __name__ == "__main__":
    run()
