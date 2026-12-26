#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): R1: EHR follow-up span, death date and narrower case-definition fields
# Manuscript: Sec 2.11; Table S17
# Run on: All of Us Researcher Workbench
# Main outputs: bucket: revision/phenotype_revision_extra.tsv (individual-level; never exported)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
11b2_aou_revision_pheno.py  (ADJ R1 revision, Reviewer #1 comment 7; written 2026-12-09)
Extra phenotype fields needed for the revision analyses (11i). Does NOT modify the
canonical phenotype file from 11b; writes a separate file joined on person_id.

Run on: AoU Workbench terminal, AFTER 11b (same EUR definition, same config).
Output: {WORKSPACE_BUCKET}/revision/phenotype_revision_extra.tsv

Fields (one row per person in the EUR pre-filter):
  birth_date                 DATE(person.birth_datetime)
  first_ehr_date/last_ehr_date  min/max visit_occurrence.visit_start_date (EHR coverage)
  n_visit_days               distinct visit_start_date count
  death_date                 death.death_date (if any)
  first_ad_date, n_ad_dx     G30/F00 (same codes as 11b; NO age filter here)
  first_g30_date, n_g30_dx   G30 only (narrow AD definition)
  n_f20_dx, first_f20_date   F20 only (narrow SCZ definition)
  n_f25_dx                   F25 count
  n_scz_any_dx               F20/F25 count (any >=1 -> "single-code" contamination flag)
  any_other_dementia         F01/F02/F03/G31 (already used by 11b as control exclusion)
"""

import json, os, subprocess
import pandas as pd
from google.cloud import bigquery

WORKSPACE_BUCKET = os.environ["WORKSPACE_BUCKET"]
# The Workbench does not set WORKSPACE_CDR. Set it before running this script, with the value
# shown in the Resources tab of the workspace: export WORKSPACE_CDR="<project>.<dataset>"
WORKSPACE_CDR = os.environ["WORKSPACE_CDR"]
client = bigquery.Client()

OUT_LOCAL  = "/home/jupyter/phenotype_revision_extra.tsv"
OUT_BUCKET = f"{WORKSPACE_BUCKET}/revision/phenotype_revision_extra.tsv"

_cfg_local = "/home/jupyter/config_aou.json"
if not os.path.exists(_cfg_local):
    subprocess.run(["gsutil", "cp", f"{WORKSPACE_BUCKET}/scripts/config_aou.json", _cfg_local], check=True)
cfg = json.load(open(_cfg_local))

EUR_SUBQ = f"""
    SELECT person_id FROM `{WORKSPACE_CDR}.cb_search_person`
    WHERE race = '{cfg["EUR_RACE"]}' AND ethnicity = '{cfg["EUR_ETHNICITY"]}'
      AND has_whole_genome_variant = 1
"""

def q(sql, label):
    df = client.query(sql).to_dataframe()
    print(f"  {label}: {len(df):,} rows")
    return df

def codes(prefixes):
    return " OR ".join(f"co.condition_source_value LIKE '{p}%'" for p in prefixes)

def dx_summary(prefixes, tag):
    return q(f"""
        SELECT co.person_id,
               MIN(co.condition_start_date) AS first_{tag}_date,
               COUNT(DISTINCT co.condition_occurrence_id) AS n_{tag}_dx
        FROM `{WORKSPACE_CDR}.condition_occurrence` co
        WHERE ({codes(prefixes)}) AND co.person_id IN ({EUR_SUBQ})
        GROUP BY co.person_id""", tag)

print("=== [11b2] revision phenotype extras ===")
base = q(f"""
    SELECT p.person_id, DATE(p.birth_datetime) AS birth_date
    FROM `{WORKSPACE_CDR}.person` p WHERE p.person_id IN ({EUR_SUBQ})""", "person")

ehr = q(f"""
    SELECT v.person_id,
           MIN(v.visit_start_date) AS first_ehr_date,
           MAX(v.visit_start_date) AS last_ehr_date,
           COUNT(DISTINCT v.visit_start_date) AS n_visit_days
    FROM `{WORKSPACE_CDR}.visit_occurrence` v
    WHERE v.person_id IN ({EUR_SUBQ})
    GROUP BY v.person_id""", "EHR visit span")

death = q(f"""
    SELECT d.person_id, MIN(d.death_date) AS death_date
    FROM `{WORKSPACE_CDR}.death` d WHERE d.person_id IN ({EUR_SUBQ})
    GROUP BY d.person_id""", "death")

ad    = dx_summary(["G30", "F00"], "ad")
g30   = dx_summary(["G30"], "g30")
f20   = dx_summary(["F20"], "f20")
f25   = dx_summary(["F25"], "f25")
sczany = dx_summary(["F20", "F25"], "scz_any")
odem  = dx_summary(["F01", "F02", "F03", "G31"], "other_dementia")

df = base
for extra in (ehr, death, ad, g30, f20, f25, sczany, odem):
    df = df.merge(extra, on="person_id", how="left")
for c in [c for c in df.columns if c.startswith("n_")]:
    df[c] = df[c].fillna(0).astype(int)

# CDR data cutoff proxy: latest EHR visit date observed anywhere in this extract
cutoff = pd.to_datetime(df["last_ehr_date"]).max()
df["cdr_cutoff_proxy"] = cutoff
print(f"  CDR cutoff proxy (max visit date): {cutoff.date()}")
print(f"  with any EHR visit: {(df['n_visit_days'] > 0).sum():,} / {len(df):,}")

df.to_csv(OUT_LOCAL, sep="\t", index=False)
subprocess.run(["gsutil", "cp", OUT_LOCAL, OUT_BUCKET], check=True)
print(f"saved: {OUT_BUCKET}")
