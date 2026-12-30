# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 02 (Genome-wide genetic correlation): Munges the comparator GWAS (MDD, PD, ASD) and computes their rg with AD (context for the AD-SCZ rg; inputs to GenomicSEM)
# Manuscript: Sec 2.9, 3.1; Table S4
# Run on: Local (Windows; Python)
# Main outputs: results/extended_rg/, data/external_munged/
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Step 13e: genetic correlation of AD with other disorders (LDSC)
Downloads the GWAS summary statistics of MDD (Wray et al. 2018) and Parkinson's disease (Nalls
et al. 2019), munges them for GenomicSEM (step 14), and runs bivariate LDSC with the AD GWAS of
Bellenguez et al. 2022 (constrained intercepts).

For ASD the table takes the value of an earlier LDSC run (rg=-0.0243, not significant; see
GWAS_CONFIGS), and for BPD and ADHD published values (Anttila et al. 2018). The genetic
correlations reported in the paper (Table S3) have free intercepts; they come from
14_multifactor_gsem.R and are saved by 14g_gsem_save_all_fits.R.
"""
import gzip
import logging
import os
import ssl
import subprocess
import sys
import urllib.request
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
)

# ── Paths ─────────────────────────────────────────────────────────────────────
ROOT        = Path("C:/AD_Schizo")
# LDSC_PY: path to python.exe of the ldsc_env conda environment. Set it as an environment variable
# (e.g. set LDSC_PY=C:\path\to\miniconda3\envs\ldsc_env\python.exe); if unset, the
# current session's python is used (this fails if that environment lacks the LDSC dependencies).
LDSC_PY     = os.environ.get("LDSC_PY", sys.executable)
LDSC_DIR    = ROOT / "tools" / "ldsc_py3"
LD_CHR      = ROOT / "reference" / "eur_w_ld_chr"
HM3_SNP     = ROOT / "reference" / "eur_w_ld_chr" / "w_hm3.snplist"
AD_MUNGED   = ROOT / "data" / "processed" / "AD_munged.sumstats.gz"

GWAS_DIR    = ROOT / "data" / "external_gwas"
MUNGE_DIR   = ROOT / "data" / "external_munged"
RESULTS_DIR = ROOT / "results" / "extended_rg"

for d in [GWAS_DIR, MUNGE_DIR, RESULTS_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# Downloads use the default SSL context, so server certificates are verified. If a download
# fails, for example behind a proxy, fetch the file by hand from the URL in GWAS_CONFIGS and save
# it as data/external_gwas/<trait>_raw.tsv.gz (MDD_raw.tsv.gz, Parkinson_raw.tsv.gz); the script
# then skips the download.
SSL_CTX = ssl.create_default_context()

HM3_CANDIDATES = [
    HM3_SNP,
    ROOT / "reference" / "w_hm3.snplist",
]

def find_hm3():
    for p in HM3_CANDIDATES:
        if p.exists():
            return p
    return None

# ── GWAS definitions ──────────────────────────────────────────────────────────
# col_map: {output_col: source_col}
# n_cas_col/n_con_col: per-SNP N columns (if available); else use n_cas/n_con
GWAS_CONFIGS = {
    # Wray 2018 MDD — GCST005839
    # Format: CHR SNP BP A1 A2 FRQ_A_* FRQ_U_* INFO OR SE P ... Nca Nco Neff
    "MDD": {
        "label":    "Major Depressive Disorder (Wray 2018)",
        "url":      ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
                     "GCST005001-GCST006000/GCST005839/MDD2018_ex23andMe.gz"),
        "col_map":  {"SNP": "SNP", "A1": "A1", "A2": "A2",
                     "OR": "OR", "SE": "SE", "P": "P"},
        "n_cas_col": "Nca",
        "n_con_col": "Nco",
        "n_cas":    59_851,   # fallback if per-SNP cols missing
        "n_con":    113_154,
        "stat":     "or",
    },
    # Nalls 2019 Parkinson — GCST009325 harmonised (hg38)
    # Format: chromosome base_pair_location effect_allele other_allele beta
    #         standard_error effect_allele_frequency p_value rsid N_cases N_controls ...
    "Parkinson": {
        "label":    "Parkinson's Disease (Nalls 2019)",
        "url":      ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
                     "GCST009001-GCST010000/GCST009325/harmonised/"
                     "GCST009325.h.tsv.gz"),
        "col_map":  {"SNP": "rsid", "A1": "effect_allele", "A2": "other_allele",
                     "BETA": "beta", "SE": "standard_error", "P": "p_value"},
        "n_cas_col": "N_cases",
        "n_con_col": "N_controls",
        "n_cas":    37_688,   # fallback
        "n_con":    981_372,
        "stat":     "beta",
    },
    # ASD — already computed in prior run; load cached result
    "ASD": {
        "label":    "Autism Spectrum Disorder (Grove 2019)",
        "cached_rg":  -0.0243,
        "cached_se":   0.0284,
        "cached_z":   -0.856,
        "cached_p":    0.3922,
    },
    # BPD — no genome-wide sumstats publicly available
    # Published rg with AD from Brainstorm Consortium (Anttila 2018, Lambert 2013 AD)
    "BPD": {
        "label":    "Bipolar Disorder (Anttila 2018; Lambert 2013 AD)",
        "published_rg":  0.00,
        "published_se":  0.03,
        "note":          "Published; Lambert 2013 AD GWAS (not Bellenguez 2022)",
    },
    # ADHD — no genome-wide sumstats publicly available
    # Published rg from Brainstorm Consortium (Anttila 2018, Lambert 2013 AD)
    "ADHD": {
        "label":    "ADHD (Anttila 2018; Lambert 2013 AD)",
        "published_rg": -0.03,
        "published_se":  0.03,
        "note":          "Published; Lambert 2013 AD GWAS (not Bellenguez 2022)",
    },
}

# ── Download ──────────────────────────────────────────────────────────────────
def download(trait: str, cfg: dict) -> Path | None:
    dest = GWAS_DIR / f"{trait}_raw.tsv.gz"
    if dest.exists() and dest.stat().st_size > 100_000:
        logging.info(f"[{trait}] Already downloaded: {dest}")
        return dest

    url = cfg["url"]
    logging.info(f"[{trait}] Downloading {url.split('/')[-1]} ...")
    tmp = dest.with_suffix(".tmp")
    try:
        req = urllib.request.Request(url)
        with urllib.request.urlopen(req, timeout=600, context=SSL_CTX) as resp:
            total = int(resp.headers.get("Content-Length", 0))
            downloaded = 0
            with open(tmp, "wb") as f:
                while True:
                    chunk = resp.read(1 << 20)  # 1 MB chunks
                    if not chunk:
                        break
                    f.write(chunk)
                    downloaded += len(chunk)
                    if total:
                        pct = downloaded / total * 100
                        print(f"\r  {pct:.1f}% ({downloaded/1e6:.0f}/{total/1e6:.0f} MB)",
                              end="", flush=True)
        print()
        tmp.rename(dest)
        logging.info(f"[{trait}] Downloaded: {dest.stat().st_size/1e6:.1f} MB")
        return dest
    except Exception as e:
        logging.error(f"[{trait}] Download failed: {e}")
        if tmp.exists():
            tmp.unlink()
        return None


# ── Preprocess → munge-ready TSV ─────────────────────────────────────────────
def preprocess(trait: str, cfg: dict, raw: Path) -> Path | None:
    import pandas as pd

    out = GWAS_DIR / f"{trait}_munge_input.tsv.gz"
    if out.exists() and out.stat().st_size > 10_000:
        logging.info(f"[{trait}] Preprocessed file exists: {out}")
        return out

    logging.info(f"[{trait}] Preprocessing {raw.name} ...")
    try:
        # Detect separator
        opener = gzip.open if str(raw).endswith((".gz", ".bgz")) else open
        with opener(raw, "rt", encoding="utf-8", errors="replace") as f:
            header_line = f.readline().strip()
        sep = "\t" if "\t" in header_line else " "
        all_cols = header_line.split(sep)

        col_map     = cfg["col_map"]   # {out_col: src_col}
        n_cas_col   = cfg.get("n_cas_col")
        n_con_col   = cfg.get("n_con_col")

        # Validate required source columns exist
        missing = [sc for sc in col_map.values() if sc not in all_cols]
        if missing:
            logging.error(f"[{trait}] Missing source columns: {missing}")
            logging.error(f"[{trait}] Available columns: {all_cols[:20]}")
            return None

        # Columns to read
        read_cols = list(col_map.values())
        if n_cas_col and n_cas_col in all_cols:
            read_cols.append(n_cas_col)
        else:
            n_cas_col = None
        if n_con_col and n_con_col in all_cols:
            read_cols.append(n_con_col)
        else:
            n_con_col = None

        stat_is_or = (cfg["stat"] == "or")
        stat_out   = "OR" if stat_is_or else "BETA"

        # Rename map: src → out
        rename = {v: k for k, v in col_map.items()}

        chunksize = 500_000
        parts = []

        for chunk in pd.read_csv(
            raw, sep=sep, compression="infer",
            usecols=lambda c: c in read_cols,
            dtype=str, chunksize=chunksize,
            encoding="utf-8", on_bad_lines="skip",
            low_memory=False,
        ):
            chunk = chunk.rename(columns=rename)

            # Drop rows without valid rsID
            chunk = chunk.dropna(subset=["SNP"])
            chunk = chunk[chunk["SNP"].str.startswith("rs", na=False)]

            # Compute per-SNP N
            if n_cas_col and n_con_col:
                chunk["N"] = (
                    pd.to_numeric(chunk[n_cas_col], errors="coerce").fillna(0)
                    + pd.to_numeric(chunk[n_con_col], errors="coerce").fillna(0)
                )
                chunk = chunk[chunk["N"] > 0]
            else:
                chunk["N"] = cfg["n_cas"] + cfg["n_con"]

            keep = ["SNP", "A1", "A2", stat_out, "SE", "P", "N"]
            chunk = chunk[[c for c in keep if c in chunk.columns]]
            parts.append(chunk)

        if not parts:
            logging.error(f"[{trait}] No valid rows after preprocessing")
            return None

        df = pd.concat(parts, ignore_index=True)
        # Drop rows with N=0 or NaN
        df = df[pd.to_numeric(df["N"], errors="coerce") > 0]
        df.to_csv(out, sep="\t", index=False, compression="gzip")
        logging.info(f"[{trait}] Preprocessed: {len(df):,} SNPs → {out.name}")
        return out

    except Exception as e:
        logging.error(f"[{trait}] Preprocessing failed: {e}")
        import traceback; traceback.print_exc()
        return None


# ── Munge ─────────────────────────────────────────────────────────────────────
def munge(trait: str, cfg: dict, prep: Path) -> Path | None:
    out_prefix = str(MUNGE_DIR / trait)
    out_file   = Path(out_prefix + ".sumstats.gz")

    if out_file.exists() and out_file.stat().st_size > 10_000:
        logging.info(f"[{trait}] Munged file exists: {out_file}")
        return out_file

    hm3 = find_hm3()
    if hm3 is None:
        logging.error(f"[{trait}] HM3 SNP list not found")
        return None

    stat_is_or = (cfg["stat"] == "or")
    signed_flag = "OR,1" if stat_is_or else "BETA,0"
    stat_col    = "OR"   if stat_is_or else "BETA"

    cmd = [
        LDSC_PY, str(LDSC_DIR / "munge_sumstats.py"),
        "--sumstats",        str(prep),
        "--out",             out_prefix,
        "--merge-alleles",   str(hm3),
        "--snp",             "SNP",
        "--a1",              "A1",
        "--a2",              "A2",
        "--signed-sumstats", signed_flag,
        "--p",               "P",
        "--N-col",           "N",
    ]

    logging.info(f"[{trait}] Munging ...")
    env = os.environ.copy()
    env["PYTHONIOENCODING"] = "utf-8"
    ret = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if ret.returncode != 0 or not out_file.exists():
        logging.error(f"[{trait}] Munge failed:\n{ret.stderr[-3000:]}")
        return None

    logging.info(f"[{trait}] Munged: {out_file}")
    return out_file


# ── LDSC rg ───────────────────────────────────────────────────────────────────
def run_rg(trait: str, munged: Path) -> dict | None:
    out_prefix = str(RESULTS_DIR / f"AD_{trait}_rg")
    out_log    = Path(out_prefix + ".log")

    if not out_log.exists():
        cmd = [
            LDSC_PY, str(LDSC_DIR / "ldsc.py"),
            "--rg",         f"{AD_MUNGED},{munged}",
            "--ref-ld-chr", str(LD_CHR) + "/",
            "--w-ld-chr",   str(LD_CHR) + "/",
            "--out",        out_prefix,
            "--no-intercept",
        ]
        logging.info(f"[{trait}] Running LDSC rg ...")
        env = os.environ.copy()
        env["PYTHONIOENCODING"] = "utf-8"
        ret = subprocess.run(cmd, capture_output=True, text=True, env=env)
        if ret.returncode != 0:
            logging.error(f"[{trait}] LDSC rg failed:\n{ret.stderr[-2000:]}")
            return None

    return parse_rg_log(trait, out_log)


def parse_rg_log(trait: str, log: Path) -> dict | None:
    try:
        content = log.read_text(encoding="utf-8", errors="replace")
        # Summary table: p1 p2 rg se z p h2_obs h2_obs_se h2_int h2_int_se ...
        for line in content.split("\n"):
            parts = line.split()
            if len(parts) >= 6 and ".sumstats" in (parts[0] if parts else ""):
                try:
                    return {"trait": trait,
                            "rg": float(parts[2]),
                            "se": float(parts[3]),
                            "z":  float(parts[4]),
                            "p":  float(parts[5])}
                except (ValueError, IndexError):
                    pass
        # Fallback: "Genetic Correlation:" block
        lines = content.split("\n")
        for i, line in enumerate(lines):
            if "Genetic Correlation:" in line:
                parts = line.split()
                idx = parts.index("Correlation:") + 1
                rg = float(parts[idx])
                se = float(parts[idx + 1].strip("()"))
                z  = float(lines[i + 1].split()[-1])
                p  = float(lines[i + 2].split()[-1])
                return {"trait": trait, "rg": rg, "se": se, "z": z, "p": p}
    except Exception as e:
        logging.error(f"[{trait}] Log parse error: {e}")
    return None


# ── Main ──────────────────────────────────────────────────────────────────────
def main():
    import pandas as pd

    results = []
    failed  = []

    for trait, cfg in GWAS_CONFIGS.items():
        logging.info(f"\n{'='*60}")
        logging.info(f"Processing: {trait} — {cfg['label']}")
        logging.info(f"{'='*60}")

        # ASD — use cached result from previous run
        if "cached_rg" in cfg:
            results.append({
                "trait":  trait,
                "label":  cfg["label"],
                "rg":     cfg["cached_rg"],
                "se":     cfg["cached_se"],
                "z":      cfg["cached_z"],
                "p":      cfg["cached_p"],
                "source": "computed_Bellenguez2022",
                "n_eff":  None,
            })
            logging.info(f"[{trait}] Using cached: rg={cfg['cached_rg']:.4f}")
            continue

        # BPD / ADHD — no sumstats available; use published rg
        if "published_rg" in cfg:
            results.append({
                "trait":  trait,
                "label":  cfg["label"],
                "rg":     cfg["published_rg"],
                "se":     cfg["published_se"],
                "z":      cfg["published_rg"] / cfg["published_se"],
                "p":      None,
                "source": "published_LambertAD",
                "n_eff":  None,
            })
            logging.info(f"[{trait}] Using published rg={cfg['published_rg']:.4f} ({cfg.get('note','')})")
            continue

        # 1. Download
        raw = download(trait, cfg)
        if raw is None:
            failed.append((trait, "download"))
            continue

        # 2. Preprocess
        prep = preprocess(trait, cfg, raw)
        if prep is None:
            failed.append((trait, "preprocess"))
            continue

        # 3. Munge
        munged = munge(trait, cfg, prep)
        if munged is None:
            failed.append((trait, "munge"))
            continue

        # 4. LDSC rg
        res = run_rg(trait, munged)
        if res is None:
            failed.append((trait, "rg"))
            continue

        res["label"]  = cfg["label"]
        res["source"] = "computed_Bellenguez2022"
        res["n_eff"]  = None
        results.append(res)
        logging.info(f"[{trait}] rg={res['rg']:.4f} (SE={res['se']:.4f}, "
                     f"z={res['z']:.2f}, p={res['p']:.3e})")

    # ── Summary ──────────────────────────────────────────────────────────────
    df = pd.DataFrame(results)
    order = ["MDD", "BPD", "ADHD", "Parkinson", "ASD"]
    df["_order"] = df["trait"].map({t: i for i, t in enumerate(order)})
    df = df.sort_values("_order").drop(columns="_order")

    print("\n" + "="*80)
    print("EXTENDED GENETIC CORRELATION — AD (Bellenguez 2022) vs other disorders")
    print("="*80)
    print(f"{'Trait':<12} {'rg':>7} {'SE':>7} {'z':>7} {'p':>12}  source  label")
    print("-"*80)
    for _, r in df.iterrows():
        p_str = f"{r['p']:.3e}" if pd.notna(r.get("p")) and r["p"] is not None else "  (published)"
        print(f"{r['trait']:<12} {r['rg']:>7.4f} {r['se']:>7.4f} "
              f"{r['z']:>7.3f} {p_str:>12}  {r['source']}  {r['label']}")
    print()
    print("Note: BPD/ADHD use published rg from Anttila 2018 (Lambert 2013 AD GWAS).")
    print("      MDD/Parkinson/ASD computed with Bellenguez 2022 AD sumstats.")

    df.to_csv(RESULTS_DIR / "extended_rg_computed.tsv", sep="\t", index=False)
    logging.info(f"\nSaved: results/extended_rg/extended_rg_computed.tsv")

    if failed:
        logging.warning(f"Failed: {failed}")

if __name__ == "__main__":
    main()
