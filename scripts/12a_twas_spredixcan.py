# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (TWAS): S-PrediXcan (per tissue) and S-MultiXcan with GTEx v8 MASHR models
# Manuscript: Sec 2.6, 3.7
# Run on: Local (Windows; Python)
# Main outputs: results/twas/spredixcan_all.tsv.gz, smultixcan_all.tsv.gz
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
TWAS Pipeline: S-PrediXcan + S-MultiXcan
GTEx v8 MASHR eQTL models, 13 brain tissues + Whole Blood
Traits: AD (Bellenguez 2022), SCZ (PGC3 EUR)
"""
import argparse
import gzip
import logging
import os
import shutil
import sqlite3
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                    datefmt="%H:%M:%S")

ROOT      = Path("C:/AD_Schizo")
REF       = ROOT / "reference"
MODELS    = REF / "twas_models"
METAXCAN  = ROOT / "tools" / "MetaXcan" / "software"
RESULTS   = ROOT / "results" / "twas"
SP_DIR    = RESULTS / "spredixcan"
SM_DIR    = RESULTS / "smultixcan"
DATA      = ROOT / "data" / "processed"

# GTEx v8 MASHR eQTL model download base
# Source: PredictDB / Zenodo record 3518299
ZENODO_BASE = "https://zenodo.org/records/3518299/files"

# TWAS_PYTHON: path to python.exe of the twas_env conda environment. Set it as an environment variable
# (e.g. set TWAS_PYTHON=C:\path\to\miniconda3\envs\twas_env\python.exe); if unset, the
# current session's python is used (this fails if that environment lacks the S-PrediXcan dependencies).
TWAS_PYTHON = os.environ.get("TWAS_PYTHON", sys.executable)

BRAIN_TISSUES = [
    "Brain_Amygdala",
    "Brain_Anterior_cingulate_cortex_BA24",
    "Brain_Caudate_basal_ganglia",
    "Brain_Cerebellar_Hemisphere",
    "Brain_Cerebellum",
    "Brain_Cortex",
    "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus",
    "Brain_Hypothalamus",
    "Brain_Nucleus_accumbens_basal_ganglia",
    "Brain_Putamen_basal_ganglia",
    "Brain_Spinal_cord_cervical_c-1",
    "Brain_Substantia_nigra",
]
EXTRA_TISSUES = ["Whole_Blood"]
ALL_TISSUES   = BRAIN_TISSUES + EXTRA_TISSUES

TRAITS = {
    "AD":  ROOT / "data" / "twas_input" / "AD_twas.tsv.gz",
    "SCZ": ROOT / "data" / "twas_input" / "SCZ_twas.tsv.gz",
}

# ──────────────────────────────────────────────────────────
# 1. MetaXcan setup
# ──────────────────────────────────────────────────────────
def setup_metaxcan():
    tools = ROOT / "tools" / "MetaXcan"
    if (tools / "software" / "SPrediXcan.py").exists():
        logging.info("MetaXcan already cloned.")
        return
    tools.parent.mkdir(parents=True, exist_ok=True)
    logging.info("Cloning MetaXcan from GitHub...")
    subprocess.run(
        ["git", "clone", "--depth", "1",
         "https://github.com/hakyimlab/MetaXcan", str(tools)],
        check=True
    )
    logging.info("MetaXcan cloned.")

# ──────────────────────────────────────────────────────────
# 2. Model download
# ──────────────────────────────────────────────────────────
def _download_file(url: str, dest: Path) -> bool:
    if dest.exists() and dest.stat().st_size > 10_000:
        return True
    logging.info(f"  Downloading {dest.name} ...")
    try:
        tmp = dest.with_suffix(".tmp")
        urllib.request.urlretrieve(url, tmp)
        tmp.rename(dest)
        return True
    except Exception as e:
        logging.warning(f"  FAILED {dest.name}: {e}")
        if dest.with_suffix(".tmp").exists():
            dest.with_suffix(".tmp").unlink()
        return False

def download_models():
    import tarfile
    MODELS.mkdir(parents=True, exist_ok=True)

    # Check if already extracted (at least one brain .db exists)
    if (MODELS / "mashr_Brain_Cortex.db").exists():
        logging.info("MASHR models already extracted.")
    else:
        # Download mashr_eqtl.tar (262 MB, contains all tissue .db + .txt.gz)
        tar_url  = f"{ZENODO_BASE}/mashr_eqtl.tar?download=1"
        tar_dest = MODELS / "mashr_eqtl.tar"
        logging.info("Downloading mashr_eqtl.tar (~262 MB)...")
        ok = _download_file(tar_url, tar_dest)
        if not ok:
            logging.warning(
                "Failed to download mashr_eqtl.tar.\n"
                "Please download from https://zenodo.org/record/3518299\n"
                f"and place mashr_eqtl.tar in: {MODELS}"
            )
            return False
        logging.info("Extracting mashr_eqtl.tar...")
        with tarfile.open(tar_dest) as tf:
            tf.extractall(MODELS)
        # Files may land in a subdirectory — move them up
        for subdir in MODELS.iterdir():
            if subdir.is_dir():
                for f in subdir.iterdir():
                    dest = MODELS / f.name
                    if not dest.exists():
                        shutil.move(str(f), str(dest))
                try:
                    subdir.rmdir()
                except Exception:
                    pass
        logging.info("mashr_eqtl.tar extracted.")

    # S-MultiXcan covariance (34.9 MB)
    sm_cov = "gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz"
    sm_dest = MODELS / sm_cov
    if not sm_dest.exists():
        logging.info(f"Downloading {sm_cov} (~35 MB)...")
        ok = _download_file(f"{ZENODO_BASE}/{sm_cov}?download=1", sm_dest)
        if not ok:
            logging.warning(f"Failed to download {sm_cov}")
    else:
        logging.info(f"{sm_cov} already present.")

    # Verify brain models exist
    found = sum(1 for t in BRAIN_TISSUES
                if (MODELS / f"mashr_{t}.db").exists())
    logging.info(f"Brain tissue models found: {found}/{len(BRAIN_TISSUES)}")
    return found > 0

# ──────────────────────────────────────────────────────────
# 3. Sumstats harmonization
# ──────────────────────────────────────────────────────────
def prepare_sumstats():
    """
    Reconstruct GWAS files with varID (chr_pos_ref_alt_b38) from raw source files.
    GTEx v8 MASHR models and covariance files use varID format — rsID-only files
    give 0% SNP matching.
    varID convention: chr{CHR}_{POS}_{non_effect}_{effect}_b38
    """
    import pandas as pd
    staging = ROOT / "data" / "twas_input"
    staging.mkdir(exist_ok=True)

    # ── AD: Bellenguez 2022 (hg38) ──────────────────────────────────────
    dest_ad = staging / "AD_twas.tsv.gz"
    if dest_ad.exists():
        logging.info("  AD sumstats already staged.")
    else:
        logging.info("  Staging AD sumstats from raw (adding varID)...")
        raw_ad = ROOT / "data" / "raw" / "bellenguez2022_AD.tsv.gz"
        df = pd.read_csv(raw_ad, sep="\t",
                         usecols=["variant_id", "chromosome", "base_pair_location",
                                  "effect_allele", "other_allele", "beta",
                                  "standard_error", "p_value"],
                         dtype=str)
        df = df.rename(columns={
            "variant_id":         "rsid",
            "effect_allele":      "A1",
            "other_allele":       "A2",
            "beta":               "BETA",
            "standard_error":     "SE",
            "p_value":            "P",
        })
        df["BETA"] = pd.to_numeric(df["BETA"], errors="coerce")
        df["SE"]   = pd.to_numeric(df["SE"],   errors="coerce")
        df["P"]    = pd.to_numeric(df["P"],    errors="coerce")
        df = df.dropna(subset=["BETA","SE","P","chromosome","base_pair_location"])
        # varID: chr{CHR}_{POS}_{A2(non-eff)}_{A1(eff)}_b38
        df["SNP"] = ("chr" + df["chromosome"].astype(str).str.strip() + "_"
                     + df["base_pair_location"].astype(str).str.strip() + "_"
                     + df["A2"].str.upper() + "_"
                     + df["A1"].str.upper() + "_b38")
        df[["SNP","A1","A2","BETA","SE","P","rsid"]].to_csv(
            dest_ad, sep="\t", index=False, compression="gzip")
        logging.info(f"  AD: {len(df):,} SNPs staged with varID.")

    # ── SCZ: PGC3 EUR (GRCh37 → liftover to hg38) ─────────────────────
    dest_scz = staging / "SCZ_twas.tsv.gz"
    if dest_scz.exists():
        logging.info("  SCZ sumstats already staged.")
    else:
        logging.info("  Staging SCZ sumstats (hg19→hg38 liftover + varID)...")
        raw_scz = ROOT / "data" / "raw" / "pgc3_SCZ.tsv.gz"

        # Download hg19ToHg38 chain file if needed
        chain_dir  = REF / "liftover"
        chain_dir.mkdir(parents=True, exist_ok=True)
        chain_dest = chain_dir / "hg19ToHg38.over.chain.gz"
        if not chain_dest.exists():
            logging.info("  Downloading hg19ToHg38 chain file (~4 MB)...")
            chain_url = ("http://hgdownload.soe.ucsc.edu/goldenPath/hg19/"
                         "liftOver/hg19ToHg38.over.chain.gz")
            _download_file(chain_url, chain_dest)

        from pyliftover import LiftOver
        lo = LiftOver(str(chain_dest))
        logging.info("  Chain file loaded. Reading SCZ sumstats...")

        # VCF-like format; skip ## comment lines
        rows = []
        import gzip as _gz
        with _gz.open(raw_scz, "rt", encoding="utf-8", errors="replace") as f:
            header = None
            for line in f:
                if line.startswith("##"):
                    continue
                if header is None:
                    header = line.strip().split("\t")
                    continue
                rows.append(line.strip().split("\t"))
        df = pd.DataFrame(rows, columns=header)
        df = df.rename(columns={
            "CHROM": "CHR", "ID": "rsid",
            "A1": "A1", "A2": "A2",
            "BETA": "BETA", "SE": "SE", "PVAL": "P",
        })
        df["BETA"] = pd.to_numeric(df["BETA"], errors="coerce")
        df["SE"]   = pd.to_numeric(df["SE"],   errors="coerce")
        df["P"]    = pd.to_numeric(df["P"],    errors="coerce")
        df["POS"]  = pd.to_numeric(df["POS"],  errors="coerce")
        df = df.dropna(subset=["BETA","SE","P","CHR","POS"])

        n_total = len(df)
        logging.info(f"  Lifting over {n_total:,} SNPs hg19 → hg38...")
        chroms = df["CHR"].tolist()
        positions = df["POS"].tolist()
        pos_hg38 = []
        for i, (chrom, pos) in enumerate(zip(chroms, positions)):
            result = lo.convert_coordinate(f"chr{chrom}", int(pos) - 1)
            pos_hg38.append(result[0][1] + 1 if result else None)
            if (i + 1) % 1_000_000 == 0:
                logging.info(f"    {i+1:,}/{n_total:,} done...")
        df["POS_hg38"] = pos_hg38
        n_before = len(df)
        df = df.dropna(subset=["POS_hg38"])
        logging.info(f"  Liftover: {len(df):,}/{n_before:,} SNPs mapped to hg38.")

        # PGC3 convention: A1=REF, A2=ALT; GTEx varID = chr_pos_REF_ALT_b38
        # BETA is coded with respect to A1 (REF); SPrediXcan harmonizes sign internally
        df["SNP"] = ("chr" + df["CHR"].astype(str).str.strip() + "_"
                     + df["POS_hg38"].astype(int).astype(str) + "_"
                     + df["A1"].str.upper() + "_"
                     + df["A2"].str.upper() + "_b38")
        df[["SNP","A1","A2","BETA","SE","P","rsid"]].to_csv(
            dest_scz, sep="\t", index=False, compression="gzip")
        logging.info(f"  SCZ: {len(df):,} SNPs staged with hg38 varID.")

# ──────────────────────────────────────────────────────────
# 4. S-PrediXcan
# ──────────────────────────────────────────────────────────
def run_spredixcan(tissue: str, trait: str) -> tuple:
    out_f = SP_DIR / f"{trait}_{tissue}.csv"
    if out_f.exists() and out_f.stat().st_size > 200:
        return tissue, trait, "skip"

    model_db  = MODELS / f"mashr_{tissue}.db"
    cov_file  = MODELS / f"mashr_{tissue}.txt.gz"
    gwas_file = ROOT / "data" / "twas_input" / f"{trait}_twas.tsv.gz"

    for p in [model_db, cov_file, gwas_file]:
        if not p.exists():
            return tissue, trait, f"missing:{p.name}"

    cmd = [
        TWAS_PYTHON, str(METAXCAN / "SPrediXcan.py"),
        "--model_db_path",            str(model_db),
        "--model_db_snp_key",         "varID",
        "--covariance",               str(cov_file),
        "--gwas_file",                str(gwas_file),
        "--snp_column",               "SNP",
        "--effect_allele_column",     "A1",
        "--non_effect_allele_column", "A2",
        "--beta_column",              "BETA",
        "--se_column",                "SE",
        "--pvalue_column",            "P",
        "--keep_non_rsid",
        "--output_file",              str(out_f),
    ]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if r.returncode != 0:
            err = r.stderr[-400:] if r.stderr else r.stdout[-400:]
            return tissue, trait, f"error:{err}"
        return tissue, trait, "ok"
    except subprocess.TimeoutExpired:
        return tissue, trait, "timeout"
    except Exception as e:
        return tissue, trait, f"exception:{e}"

def run_all_spredixcan(njobs: int = 4):
    SP_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [(t, tr) for t in ALL_TISSUES for tr in TRAITS]
    logging.info(f"S-PrediXcan: {len(jobs)} jobs, {njobs} parallel workers")
    with ThreadPoolExecutor(max_workers=njobs) as ex:
        futs = {ex.submit(run_spredixcan, t, tr): (t, tr) for t, tr in jobs}
        done, errors = 0, 0
        for fut in as_completed(futs):
            tissue, trait, status = fut.result()
            done += 1
            if status not in ("ok", "skip"):
                logging.warning(f"  {trait} {tissue}: {status}")
                errors += 1
            if done % 10 == 0:
                logging.info(f"  Progress: {done}/{len(jobs)} ({errors} errors)")
    logging.info(f"S-PrediXcan complete: {done} jobs, {errors} errors.")

# ──────────────────────────────────────────────────────────
# 5. S-MultiXcan (cross-tissue meta-analysis)
# ──────────────────────────────────────────────────────────
def run_smultixcan(trait: str):
    out_f = SM_DIR / f"{trait}_smultixcan.txt"
    if out_f.exists() and out_f.stat().st_size > 500:
        logging.info(f"  {trait} S-MultiXcan already done.")
        return

    sm_cov = MODELS / "gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz"
    if not sm_cov.exists():
        logging.warning(f"  S-MultiXcan covariance missing: {sm_cov.name}")
        return

    gwas_file = ROOT / "data" / "twas_input" / f"{trait}_twas.tsv.gz"

    # Build model list (brain tissues only for SMulTiXcan)
    model_dbs = [str(MODELS / f"mashr_{t}.db") for t in BRAIN_TISSUES
                 if (MODELS / f"mashr_{t}.db").exists()]
    if not model_dbs:
        logging.warning(f"  No brain tissue models found for S-MultiXcan.")
        return

    cmd = [
        TWAS_PYTHON, str(METAXCAN / "SMulTiXcan.py"),
        "--models_folder",        str(MODELS),
        "--models_name_filter",   r"mashr_Brain.*\.db$",
        "--models_name_pattern",  r"mashr_(Brain_[\w-]+)\.db",
        "--snp_covariance",       str(sm_cov),
        "--metaxcan_folder",      str(SP_DIR),
        "--metaxcan_filter",      f"{trait}_Brain",
        "--metaxcan_file_name_parse_pattern",
            rf"{trait}_(Brain_[\w-]+)\.csv",
        "--gwas_file",            str(gwas_file),
        "--snp_column",           "SNP",
        "--effect_allele_column", "A1",
        "--non_effect_allele_column", "A2",
        "--beta_column",          "BETA",
        "--se_column",            "SE",
        "--pvalue_column",        "P",
        "--cutoff_condition_number", "30",
        "--keep_non_rsid",
        "--model_db_snp_key",     "varID",
        "--output",               str(out_f),
    ]
    logging.info(f"  Running S-MultiXcan for {trait}...")
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        if r.returncode != 0:
            logging.warning(f"  S-MultiXcan {trait} error:\n{r.stderr[-600:]}")
        elif not out_f.exists():
            logging.warning(f"  S-MultiXcan {trait}: exited 0 but no output file. stderr: {r.stderr[-400:]}")
        else:
            logging.info(f"  S-MultiXcan {trait} done.")
    except Exception as e:
        logging.warning(f"  S-MultiXcan {trait} exception: {e}")

# ──────────────────────────────────────────────────────────
# 6. Parse & summarize results
# ──────────────────────────────────────────────────────────
def parse_results():
    import pandas as pd
    import numpy as np

    def bh_fdr(pvals):
        n = len(pvals)
        idx = np.argsort(pvals)
        ranked = np.empty(n)
        ranked[idx] = np.arange(1, n + 1)
        fdr = pvals * n / ranked
        # running minimum from right
        fdr_adj = np.minimum.accumulate(fdr[idx][::-1])[::-1]
        fdr[idx] = fdr_adj
        return np.clip(fdr, 0, 1)

    # ── S-PrediXcan per-tissue results ──
    records = []
    for tissue in ALL_TISSUES:
        for trait in TRAITS:
            f = SP_DIR / f"{trait}_{tissue}.csv"
            if not f.exists():
                continue
            try:
                df = pd.read_csv(f)
                df["tissue"] = tissue
                df["trait"]  = trait
                records.append(df)
            except Exception:
                pass

    if not records:
        logging.warning("No S-PrediXcan results found.")
        return

    all_sp = pd.concat(records, ignore_index=True)
    all_sp.to_csv(RESULTS / "spredixcan_all.tsv.gz",
                  sep="\t", index=False, compression="gzip")
    logging.info(f"Saved spredixcan_all.tsv.gz: {len(all_sp):,} rows")

    # FDR per trait (across all tissues × genes)
    for trait in TRAITS:
        sub = all_sp[all_sp.trait == trait].copy()
        sub = sub.dropna(subset=["pvalue"])
        sub["fdr"] = bh_fdr(sub["pvalue"].values)
        sub.to_csv(RESULTS / f"spredixcan_{trait}_fdr.tsv.gz",
                   sep="\t", index=False, compression="gzip")

    # Shared TWAS hits: FDR<0.05 in BOTH AD and SCZ
    sig = {}
    for trait in TRAITS:
        f = RESULTS / f"spredixcan_{trait}_fdr.tsv.gz"
        if not f.exists():
            continue
        df = pd.read_csv(f, sep="\t")
        # best result per gene symbol (min pvalue across tissues)
        best = df.sort_values("pvalue").groupby("gene_name").first().reset_index()
        sig[trait] = set(best.loc[best.fdr < 0.05, "gene_name"])
        logging.info(f"  {trait}: {len(sig[trait])} FDR<5% genes")

    if len(sig) == 2:
        shared = sig["AD"] & sig["SCZ"]
        logging.info(f"  Shared TWAS hits (FDR<5% both): {len(shared)}")

        # Cross-reference with the current MAGMA shared-gene list (count is
        # whatever 09b's last run produced -- do not hardcode "36"; that was
        # the pre-correction Sidak-proxy count and is stale)
        magma_f = ROOT / "results" / "magma" / "shared_gene_analysis" / \
                  "01_shared_genes_annotated.tsv"
        if magma_f.exists():
            magma = set(pd.read_csv(magma_f, sep="\t")["gene"])
            overlap = shared & magma
            logging.info(f"  Overlap with MAGMA {len(magma)} genes: {len(overlap)}: {sorted(overlap)}")

        # Save shared genes table
        rows = []
        for trait in TRAITS:
            f = RESULTS / f"spredixcan_{trait}_fdr.tsv.gz"
            if not f.exists():
                continue
            df = pd.read_csv(f, sep="\t")
            best = df.sort_values("pvalue").groupby("gene_name").first().reset_index()
            best = best[best["gene_name"].isin(shared)][
                ["gene", "gene_name", "tissue", "zscore", "pvalue", "fdr"]
            ].copy()
            best["trait"] = trait
            rows.append(best)
        if rows:
            out = pd.concat(rows).sort_values(["gene", "trait"])
            out.to_csv(RESULTS / "twas_shared_genes.tsv", sep="\t", index=False)
            logging.info(f"  Saved twas_shared_genes.tsv")

    # ── S-MultiXcan results ──
    sm_records = []
    for trait in TRAITS:
        f = SM_DIR / f"{trait}_smultixcan.txt"
        if not f.exists():
            continue
        df = pd.read_csv(f, sep="\t")
        df["trait"] = trait
        df["fdr"]   = bh_fdr(df["pvalue"].fillna(1).values)
        sm_records.append(df)

    if sm_records:
        sm_all = pd.concat(sm_records, ignore_index=True)
        sm_all.to_csv(RESULTS / "smultixcan_all.tsv.gz",
                      sep="\t", index=False, compression="gzip")
        logging.info(f"Saved smultixcan_all.tsv.gz: {len(sm_all):,} rows")

        for trait in TRAITS:
            sub = sm_all[sm_all.trait == trait]
            n_sig = (sub["fdr"] < 0.05).sum()
            logging.info(f"  S-MultiXcan {trait}: {n_sig} FDR<5% genes")

# ──────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-setup",    action="store_true")
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--skip-spredixcan", action="store_true")
    ap.add_argument("--skip-smultixcan", action="store_true")
    ap.add_argument("--parse-only",    action="store_true")
    ap.add_argument("--njobs", type=int, default=4)
    args = ap.parse_args()

    if args.parse_only:
        parse_results()
        return

    if not args.skip_setup:
        setup_metaxcan()

    if not args.skip_download:
        ok = download_models()
        if not ok:
            logging.warning("Some models missing. Continuing with available files.")

    prepare_sumstats()

    if not args.skip_spredixcan:
        run_all_spredixcan(njobs=args.njobs)

    if not args.skip_smultixcan:
        SM_DIR.mkdir(parents=True, exist_ok=True)
        for trait in TRAITS:
            run_smultixcan(trait)

    parse_results()
    logging.info("TWAS pipeline complete.")

if __name__ == "__main__":
    main()
