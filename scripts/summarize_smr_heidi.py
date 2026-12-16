# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (SMR/HEIDI): Collects all SMR/HEIDI results into one table
# Manuscript: Table S8
# Run on: WSL2 / Linux
# Main outputs: results/smr_heidi/smr_heidi_summary.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
import glob
import csv

rows = []
for f in sorted(glob.glob("/mnt/c/AD_Schizo/results/smr_heidi/*.smr")):
    fname = f.split("/")[-1].replace(".smr", "")
    trait, locus = fname.split("_", 1)
    with open(f) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            p_smr = float(r["p_SMR"])
            p_heidi = r["p_HEIDI"]
            p_heidi_val = None if p_heidi == "NA" else float(p_heidi)
            if p_smr >= 0.05:
                call = "ns"
            elif p_heidi_val is None:
                call = "SMR_sig_HEIDI_NA"
            elif p_heidi_val > 0.05:
                call = "pleiotropy"
            else:
                call = "linkage"
            rows.append({
                "trait": trait,
                "locus": locus,
                "gene": r["Gene"],
                "topSNP": r["topSNP"],
                "p_SMR": r["p_SMR"],
                "p_HEIDI": r["p_HEIDI"],
                "nsnp_HEIDI": r["nsnp_HEIDI"],
                "call": call,
            })

with open("/mnt/c/AD_Schizo/results/smr_heidi/smr_heidi_summary.tsv", "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=["trait","locus","gene","topSNP","p_SMR","p_HEIDI","nsnp_HEIDI","call"], delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

# print counts
from collections import Counter
c = Counter(r["call"] for r in rows)
print(c)
pleio = [r for r in rows if r["call"] == "pleiotropy"]
print(f"\n{len(pleio)} pleiotropy calls:")
for r in pleio:
    print(r["trait"], r["locus"], r["gene"], r["p_SMR"], r["p_HEIDI"])
