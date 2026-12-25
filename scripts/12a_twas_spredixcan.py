# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 12 (TWAS): S-PrediXcan (per tissue) and S-MultiXcan with GTEx v8 MASHR models
# Manuscript: Sec 2.6, 3.7
# Run on: Local (Windows; Python)
# Main outputs: results/twas/spredixcan_all.tsv.gz, smultixcan_all.tsv.gz, model_variant_coverage.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
TWAS Pipeline: S-PrediXcan + S-MultiXcan
GTEx v8 MASHR eQTL models, 13 brain tissues + Whole Blood
Traits: AD (Bellenguez 2022), SCZ (PGC3 EUR)

R1 correction (2026-12-24): variant IDs
---------------------------------------
The models identify a variant by its GTEx v8 varID, chr{CHR}_{POS}_{REF}_{ALT}_b38. The AD file was
staged with IDs of the form chr_pos_other-allele_effect-allele. These differ from the varID whenever
the effect allele is the reference allele (43% of the rows of the AD file), and MetaXcan drops a
variant whose ID is not in the model. Of the 102,601 variants in the 14 tissue models, 53,086 were
used for AD, although 93,256 are in the AD file.
1. Variants are now matched to the varID by chromosome, position and the pair of alleles in either
   order. The effect allele, beta and SE stay as they are in the GWAS: S-PrediXcan compares the
   effect allele with the ALT allele of the model and changes the sign where they differ. An
   insertion and a deletion at one position can have the same two alleles, so REF and ALT of an
   indel must also agree (variant_alternate_id of the AD file).
2. SCZ positions are lifted from GRCh37. A position that moves to another chromosome or contig is
   dropped, and the alleles are complemented where the segment is on the opposite strand in GRCh38.
   This adds 500 variants (85,249 before, 85,749 now). The SCZ file has no indels. Two GRCh37
   positions that arrive at the same GRCh38 position are left out (one variant, in none of the
   14 tissue models).
3. Only variants of the models are staged. MetaXcan ignores all others, and S-MultiXcan would
   otherwise need the whole GWAS file in memory.
model_variant_coverage.tsv lists the number of model variants found for each trait and tissue.

Effect of the correction (13 brain tissues): genes with FDR < 5% in both traits 105 -> 144
(S-PrediXcan) and 87 -> 115 (S-MultiXcan); genes tested in both traits 16,648 -> 18,277.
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
from collections import Counter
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
# S-MultiXcan needs numpy < 2 (it imports numpy.core.product). Versions of the rerun of 2026-12-24:
# Python 3.9.13, numpy 1.26.4, pandas 2.2.3, scipy 1.12.0.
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

SM_COV = "gtex_v8_expression_mashr_snp_smultixcan_covariance.txt.gz"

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
        # the archive holds eqtl/mashr/mashr_{tissue}.db and .txt.gz; only the tissues used here are kept
        wanted = {f"mashr_{t}{ext}" for t in ALL_TISSUES for ext in (".db", ".txt.gz")}
        with tarfile.open(tar_dest) as tf:
            for member in tf:
                name = Path(member.name).name
                if member.isfile() and name in wanted:
                    with tf.extractfile(member) as src, open(MODELS / name, "wb") as dst:
                        shutil.copyfileobj(src, dst)
        logging.info("mashr_eqtl.tar extracted.")

    # S-MultiXcan covariance (34.9 MB)
    sm_cov = SM_COV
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
COMPLEMENT = str.maketrans("ACGT", "TGCA")

def load_model_variants():
    """
    Variants of the 14 tissue models and of the S-MultiXcan covariance file.
    Returns {(chromosome, position, allele, allele): varID} with the two alleles in sorted order,
    and {tissue: set of varIDs}. No position carries two model variants, so the pair of alleles
    identifies the varID in either order; the function stops if that is not the case.
    """
    by_tissue = {}
    for tissue in ALL_TISSUES:
        con = sqlite3.connect(str(MODELS / f"mashr_{tissue}.db"))
        by_tissue[tissue] = {r[0] for r in con.execute("SELECT DISTINCT varID FROM weights")}
        con.close()
    ids = set().union(*by_tissue.values())
    with gzip.open(MODELS / SM_COV, "rt") as f:
        next(f)
        for line in f:
            _, v1, v2, _ = line.split()
            ids.update((v1, v2))
    key = {}
    for v in ids:
        chrom, pos, ref, alt, _ = v.split("_")
        k = (chrom[3:], int(pos), *sorted((ref, alt)))
        if k in key:
            raise SystemExit(f"two model variants with the same position and alleles: {v}, {key[k]}")
        key[k] = v
    logging.info(f"  Model variants: {len(set().union(*by_tissue.values())):,} in the 14 tissue models, "
                 f"{len(ids):,} with the S-MultiXcan covariance file.")
    return key, by_tissue

def write_staged(rows, dest, trait):
    """Writes the staged file and stops if two GWAS rows were matched to one model variant."""
    import pandas as pd
    df = pd.DataFrame(rows, columns=["SNP", "A1", "A2", "BETA", "SE", "P", "rsid"])
    for c in ("BETA", "SE", "P"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["BETA", "SE", "P"])
    if df["SNP"].duplicated().any():
        raise SystemExit(f"{trait}: {int(df['SNP'].duplicated().sum())} model variants matched by more than one row")
    df.to_csv(dest, sep="\t", index=False, compression="gzip")
    logging.info(f"  {trait}: {len(df):,} model variants staged.")

def stage_ad(key, dest):
    """AD: Bellenguez 2022 (GRCh38)."""
    import numpy as np
    import pandas as pd
    logging.info("  Staging AD sumstats from raw...")
    at_model = np.unique([int(c) * 10**9 + p for c, p, _, _ in key])
    cols = ["variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele",
            "beta", "standard_error", "p_value", "variant_alternate_id"]
    rows, n_ref, n_indel = [], 0, 0
    for ch in pd.read_csv(ROOT / "data" / "raw" / "bellenguez2022_AD.tsv.gz", sep="\t",
                          usecols=cols, dtype=str, chunksize=400_000):
        ch = ch.dropna(subset=["chromosome", "base_pair_location", "effect_allele", "other_allele"])
        code = (pd.to_numeric(ch["chromosome"], errors="coerce").fillna(0) * 10**9
                + pd.to_numeric(ch["base_pair_location"], errors="coerce").fillna(0)).astype("int64")
        for r in ch[np.isin(code, at_model)].itertuples():
            a1, a2 = r.effect_allele.upper(), r.other_allele.upper()
            var = key.get((r.chromosome.strip(), int(r.base_pair_location), *sorted((a1, a2))))
            if var is None:
                continue
            _, _, ref, alt = r.variant_alternate_id.upper().split(":")
            if len(ref) != len(alt) and var.split("_")[2:4] != [ref, alt]:
                n_indel += 1                       # insertion and deletion with the same two alleles
                continue
            n_ref += (a1 == ref)
            rows.append((var, a1, a2, r.beta, r.standard_error, r.p_value, r.variant_id))
    logging.info(f"  AD: effect allele = REF for {n_ref:,} of {len(rows):,} matched variants; "
                 f"{n_indel} indels with REF and ALT in the opposite order left out.")
    write_staged(rows, dest, "AD")

def stage_scz(key, dest):
    """SCZ: PGC3 EUR (GRCh37, positions lifted to GRCh38)."""
    logging.info("  Staging SCZ sumstats (hg19→hg38 liftover)...")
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
    at_model = {(c, p) for c, p, _, _ in key}
    rows, n, n_unmapped, n_other_chr, n_minus, n_alt = [], 0, 0, 0, 0, 0
    header = None
    # VCF-like format; skip ## comment lines
    with gzip.open(ROOT / "data" / "raw" / "pgc3_SCZ.tsv.gz", "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("##"):
                continue
            c = line.rstrip("\n").split("\t")
            if header is None:
                header = {name: i for i, name in enumerate(c)}
                continue
            n += 1
            chrom, pos = c[header["CHROM"]].strip(), int(c[header["POS"]])
            r = lo.convert_coordinate(f"chr{chrom}", pos - 1)
            if not r:
                n_unmapped += 1
                continue
            new_chrom, pos38, strand = r[0][0], r[0][1] + 1, r[0][2]
            if new_chrom != f"chr{chrom}":         # another chromosome or an alternate contig
                n_other_chr += 1
                continue
            if (chrom, pos38) not in at_model:
                continue
            a1, a2 = c[header["A1"]].upper(), c[header["A2"]].upper()
            if strand == "-":                      # segment inverted between the two builds
                a1, a2 = a1.translate(COMPLEMENT), a2.translate(COMPLEMENT)
            var = key.get((chrom, pos38, *sorted((a1, a2))))
            if var is None:
                continue
            n_minus += (strand == "-")
            n_alt += (var.split("_")[3] == a1)
            rows.append((var, a1, a2, c[header["BETA"]], c[header["SE"]], c[header["PVAL"]], c[header["ID"]]))
    # two GRCh37 positions that arrive at the same GRCh38 position cannot be told apart
    ids = [r[0] for r in rows]
    twice = {v for v, k in Counter(ids).items() if k > 1}
    rows = [r for r in rows if r[0] not in twice]
    logging.info(f"  Liftover: {n:,} SNPs, {n_unmapped:,} without a GRCh38 position, "
                 f"{n_other_chr:,} on another chromosome or contig; {len(twice)} model variant(s) reached "
                 f"from two GRCh37 positions left out.")
    logging.info(f"  SCZ: effect allele = REF for {len(ids) - n_alt:,} and ALT for {n_alt:,} of {len(ids):,} matched rows; "
                 f"{n_minus} of them on the opposite strand in GRCh38.")
    write_staged(rows, dest, "SCZ")

def prepare_sumstats():
    """
    Writes data/twas_input/{trait}_twas.tsv.gz with one row per model variant found in the GWAS.
    SNP is the varID of the model; A1 is the effect allele of the GWAS and BETA refers to A1.
    """
    import pandas as pd
    staging = ROOT / "data" / "twas_input"
    staging.mkdir(exist_ok=True)
    key, by_tissue = load_model_variants()
    for trait, stage in (("AD", stage_ad), ("SCZ", stage_scz)):
        dest = staging / f"{trait}_twas.tsv.gz"
        if dest.exists():
            logging.info(f"  {trait} sumstats already staged.")
        else:
            stage(key, dest)

    # number of model variants found in each GWAS
    rows = []
    groups = {**by_tissue, "13 brain tissues": set().union(*(by_tissue[t] for t in BRAIN_TISSUES)),
              "all 14 tissues": set().union(*by_tissue.values())}
    for trait in TRAITS:
        found = set(pd.read_csv(staging / f"{trait}_twas.tsv.gz", sep="\t", usecols=["SNP"])["SNP"])
        for name, ids in groups.items():
            rows.append(dict(trait=trait, tissue=name, n_model_variants=len(ids),
                             n_in_gwas=len(ids & found), fraction=round(len(ids & found) / len(ids), 4)))
        logging.info(f"  {trait}: {rows[-1]['n_in_gwas']:,} of {rows[-1]['n_model_variants']:,} model variants in the GWAS.")
    RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(RESULTS / "model_variant_coverage.tsv", sep="\t", index=False, lineterminator="\n")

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

    sm_cov = MODELS / SM_COV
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
