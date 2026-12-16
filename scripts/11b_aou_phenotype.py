#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 11 (All of Us PRS validation): EUR cohort, AD/SCZ case and control definitions (BigQuery)
# Manuscript: Sec 2.12; Table S14
# Run on: All of Us Researcher Workbench
# Main outputs: bucket: prs/phenotype_aou.tsv (individual-level; never exported)
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
11b_aou_phenotype.py
AoU Researcher Workbench phenotype extraction (BigQuery)
Run on: AoU Workbench JupyterLab terminal (NOT Windows local)

Run: python 11b_aou_phenotype.py
Output: {WORKSPACE_BUCKET}/prs/phenotype_aou.tsv

Table names follow the AoU CDR schema (written for v7; the reported run used Controlled Tier v8, C2024Q3R9).
To avoid BigQuery parameter-size limits, a subquery pattern is used instead of
IN UNNEST(@ids).
"""

import json
import os
import subprocess
import pandas as pd
import numpy as np
from google.cloud import bigquery

WORKSPACE_BUCKET = os.environ["WORKSPACE_BUCKET"]
WORKSPACE_CDR    = os.environ["WORKSPACE_CDR"]
client = bigquery.Client()

OUT_LOCAL  = "/home/jupyter/phenotype_aou.tsv"
OUT_BUCKET = f"{WORKSPACE_BUCKET}/prs/phenotype_aou.tsv"

# ── Load the shared settings file (config_aou.json) ───────────────────────────
_config_local = "/home/jupyter/config_aou.json"
if not os.path.exists(_config_local):
    subprocess.run(["gsutil", "cp",
                    f"{WORKSPACE_BUCKET}/scripts/config_aou.json", _config_local],
                   check=True)
with open(_config_local) as _f:
    _cfg = json.load(_f)

MIN_DX_AD         = int(_cfg["MIN_DX_AD"])
MIN_DX_SCZ        = int(_cfg["MIN_DX_SCZ"])
MIN_AD_AGE        = int(_cfg["MIN_AD_AGE"])
EUR_RACE          = _cfg["EUR_RACE"]
EUR_ETHNICITY     = _cfg["EUR_ETHNICITY"]
EUR_ANCESTRY_PRED      = _cfg["EUR_ANCESTRY_PRED"]
ANCESTRY_PREDS_RELPATH = _cfg["ANCESTRY_PREDS_RELPATH"]
GOOGLE_PROJECT         = os.environ["GOOGLE_PROJECT"]
CDR_STORAGE_PATH       = os.environ["CDR_STORAGE_PATH"]

print("=== [11b] AoU phenotype extraction start ===")
print(f"  parameters: MIN_DX_AD={MIN_DX_AD}, MIN_DX_SCZ={MIN_DX_SCZ}, MIN_AD_AGE={MIN_AD_AGE}")


def run_bq(sql, label=""):
    """Run a BigQuery query and return a DataFrame. Raises on failure."""
    try:
        df = client.query(sql).to_dataframe()
        if label:
            print(f"  {label}: {len(df):,} rows")
        return df
    except Exception as e:
        raise RuntimeError(f"BigQuery failed [{label}]: {e}") from e


def gsutil_cp(src, dst):
    """Run gsutil cp; raises on failure."""
    result = subprocess.run(["gsutil", "cp", src, dst],
                            capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"gsutil cp failed: {result.stderr}")


# ── European-ancestry subquery (cb_search_person: self-reported, with WGS) ──────
EUR_SUBQ = f"""
    SELECT person_id
    FROM `{WORKSPACE_CDR}.cb_search_person`
    WHERE race = '{EUR_RACE}'
      AND ethnicity = '{EUR_ETHNICITY}'
      AND has_whole_genome_variant = 1
"""
print(f"  ancestry source: cb_search_person ({EUR_RACE}, {EUR_ETHNICITY}, has WGS)")

# ── ancestry_preds.tsv: genomic EUR ancestry + PCs ────────────────────────
import ast as _ast
_ancestry_local = "/home/jupyter/ancestry_preds.tsv"
if not os.path.exists(_ancestry_local):
    subprocess.run(
        ["gsutil", "-u", GOOGLE_PROJECT, "cp",
         f"{CDR_STORAGE_PATH}/{ANCESTRY_PREDS_RELPATH}",
         _ancestry_local],
        check=True
    )
_apreds    = pd.read_csv(_ancestry_local, sep="\t")
_eur       = _apreds[_apreds["ancestry_pred_other"] == EUR_ANCESTRY_PRED].copy()
_pc_arrays = _eur["pca_features"].apply(_ast.literal_eval)
_n_pcs     = len(_pc_arrays.iloc[0])
PC_COLS    = [f"pc{i+1}" for i in range(_n_pcs)]
_pc_df     = pd.DataFrame(_pc_arrays.tolist(), columns=PC_COLS, index=_eur.index)
eur_pcs    = pd.concat(
    [_eur[["research_id"]].rename(columns={"research_id": "person_id"}), _pc_df],
    axis=1
).reset_index(drop=True)
print(f"  Genomic EUR (ancestry_preds): {len(eur_pcs):,} participants, PCs: {_n_pcs}")

# ── 1. Demographics (age, sex) ──────────────────────────────────────────────────
SQL_DEMO = f"""
SELECT
  p.person_id,
  EXTRACT(YEAR FROM CURRENT_DATE()) - p.year_of_birth  AS age_current,
  CASE
    WHEN p.sex_at_birth_concept_id = 45880669 THEN 1  -- Male   (verified in CDR v8 concept table 2026-12-10)
    WHEN p.sex_at_birth_concept_id = 45878463 THEN 0  -- Female (was swapped before R1; verified 2026-12-10)
    ELSE NULL
  END AS sex_male
FROM `{WORKSPACE_CDR}.person` p
WHERE p.person_id IN ({EUR_SUBQ})
"""
demo = run_bq(SQL_DEMO, "demographics")

# ── 2. AD cases (ICD-10 G30.x; F00.x) ───────────────────────────────────────────
SQL_AD = f"""
SELECT
  co.person_id,
  MIN(EXTRACT(YEAR FROM co.condition_start_date)
      - p.year_of_birth) AS age_at_first_ad,
  COUNT(DISTINCT co.condition_occurrence_id) AS n_ad_dx
FROM `{WORKSPACE_CDR}.condition_occurrence` co
JOIN `{WORKSPACE_CDR}.person` p USING (person_id)
WHERE
  (co.condition_source_value LIKE 'G30%'
   OR co.condition_source_value LIKE 'F00%')
  AND co.person_id IN ({EUR_SUBQ})
GROUP BY co.person_id
HAVING
  COUNT(DISTINCT co.condition_occurrence_id) >= {MIN_DX_AD}
  AND MIN(EXTRACT(YEAR FROM co.condition_start_date)
          - p.year_of_birth) >= {MIN_AD_AGE}
"""
ad_cases = run_bq(SQL_AD, f"AD cases (>={MIN_DX_AD} records, onset age>={MIN_AD_AGE})")

# ── 3. SCZ cases (ICD-10 F20.x; includes F25.x schizoaffective disorder) ────────
SQL_SCZ = f"""
SELECT
  co.person_id,
  MIN(co.condition_start_date) AS first_scz_date,
  COUNT(DISTINCT co.condition_occurrence_id) AS n_scz_dx,
  MAX(CASE WHEN co.condition_source_value LIKE 'F25%' THEN 1 ELSE 0 END) AS has_schizoaffective
FROM `{WORKSPACE_CDR}.condition_occurrence` co
WHERE
  (co.condition_source_value LIKE 'F20%'
   OR co.condition_source_value LIKE 'F25%')
  AND co.person_id IN ({EUR_SUBQ})
GROUP BY co.person_id
HAVING COUNT(DISTINCT co.condition_occurrence_id) >= {MIN_DX_SCZ}
"""
scz_cases = run_bq(SQL_SCZ, f"SCZ cases (>={MIN_DX_SCZ} records)")
print(f"    - including schizoaffective disorder (F25): {scz_cases['has_schizoaffective'].sum():,}")

# ── 4. Exclusions ───────────────────────────────────────────────────────────────
# Excluded from AD controls: other dementias (F01 vascular, F02 other diseases, F03 unspecified, G31 other degenerative)
SQL_OTHER_DEMENTIA = f"""
SELECT DISTINCT co.person_id
FROM `{WORKSPACE_CDR}.condition_occurrence` co
WHERE (co.condition_source_value LIKE 'F01%'
    OR co.condition_source_value LIKE 'F02%'
    OR co.condition_source_value LIKE 'F03%'
    OR co.condition_source_value LIKE 'G31%')
  AND co.person_id IN ({EUR_SUBQ})
"""
other_dementia = run_bq(SQL_OTHER_DEMENTIA, "other dementia (excluded from AD controls)")

# Excluded from SCZ controls: other psychoses (F21-F24, F28-F29, F31 bipolar, F32 depression)
SQL_OTHER_PSYCHOSIS = f"""
SELECT DISTINCT co.person_id
FROM `{WORKSPACE_CDR}.condition_occurrence` co
WHERE (co.condition_source_value LIKE 'F21%'
    OR co.condition_source_value LIKE 'F22%'
    OR co.condition_source_value LIKE 'F23%'
    OR co.condition_source_value LIKE 'F24%'
    OR co.condition_source_value LIKE 'F28%'
    OR co.condition_source_value LIKE 'F29%'
    OR co.condition_source_value LIKE 'F31%'
    OR co.condition_source_value LIKE 'F32%')
  AND co.person_id IN ({EUR_SUBQ})
"""
other_psychosis = run_bq(SQL_OTHER_PSYCHOSIS, "other psychosis (excluded from SCZ controls)")

# ── 5. PCs (loaded from ancestry_preds.tsv, genomic EUR) ────────────────────────
pcs          = eur_pcs   # already parsed when ancestry_preds was loaded
pcs_from_cdr = True

# ── 6. Assemble the phenotype table ─────────────────────────────────────────────
pheno = demo.copy()
pheno["AD"]               = pheno["person_id"].isin(ad_cases["person_id"]).astype(int)
pheno["SCZ"]              = pheno["person_id"].isin(scz_cases["person_id"]).astype(int)
pheno["comorbid_AD_SCZ"]  = ((pheno["AD"] == 1) & (pheno["SCZ"] == 1)).astype(int)
pheno["exclude_AD_ctrl"]  = pheno["person_id"].isin(other_dementia["person_id"]).astype(int)
pheno["exclude_SCZ_ctrl"] = pheno["person_id"].isin(other_psychosis["person_id"]).astype(int)
pheno["pcs_from_cdr"]     = int(pcs_from_cdr)

# genomic EUR ancestry filter (cb_search_person pre-filter -> ancestry_preds filter)
pheno = pheno[pheno["person_id"].isin(eur_pcs["person_id"])].reset_index(drop=True)

pheno = pheno.merge(
    ad_cases[["person_id", "age_at_first_ad", "n_ad_dx"]],
    on="person_id", how="left"
)
pheno = pheno.merge(
    scz_cases[["person_id", "n_scz_dx", "has_schizoaffective"]],
    on="person_id", how="left"
)
pheno = pheno.merge(pcs, on="person_id", how="left")

# ── 7. Summary (console only, inside the workspace; not for export) ─────────────
print("\n=== Phenotype summary ===")
print(f"  All EUR:                {len(pheno):,}")
print(f"  AD cases:               {pheno['AD'].sum():,}")
print(f"  SCZ cases:              {pheno['SCZ'].sum():,}")
print(f"  AD+SCZ comorbid:        {pheno['comorbid_AD_SCZ'].sum():,}")
n_ad_ctrl  = ((pheno['AD']==0) & (pheno['SCZ']==0) & (pheno['exclude_AD_ctrl']==0)).sum()
n_scz_ctrl = ((pheno['AD']==0) & (pheno['SCZ']==0) & (pheno['exclude_SCZ_ctrl']==0)).sum()
print(f"  AD analysis controls:   {n_ad_ctrl:,}")
print(f"  SCZ analysis controls:  {n_scz_ctrl:,}")

# ── 8. Save ─────────────────────────────────────────────────────────────────────
pheno.to_csv(OUT_LOCAL, sep="\t", index=False)
gsutil_cp(OUT_LOCAL, OUT_BUCKET)   # raises on failure
print(f"\nSaved: {OUT_BUCKET}")
print(f"Columns ({len(pheno.columns)}): {list(pheno.columns)}")
