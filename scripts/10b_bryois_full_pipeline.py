#!/usr/bin/env python3
# ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
# Stage 10 (Cell-type heritability): Bryois/Zeisel level-5 cell-type annotations, LD scores and S-LDSC (265 cell types)
# Manuscript: Sec 2.8, 3.9; Table S10; Figure 4
# Run on: Local (Windows; Python)
# Main outputs: reference/bryois_sc_ldsc/, results/sc_ldsc/bryois_lvl5_all.tsv
# Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
# ============================================================================
"""
Bryois sc-LDSC pipeline for AD-SCZ study.
Downloads Zeisel 2018 Lvl4/Lvl5 BED annotations from Bryois 2020 (jbryois/scRNA_disease),
builds LDSC annotations, computes LD scores, and runs partitioned heritability.

Usage:
    python scripts/10b_bryois_full_pipeline.py [options]

Options:
    --level 5          Annotation level: 5=265 types (default), 4=39 types
    --njobs 6          Parallel jobs (default: 6)
    --skip-download    Skip BED file download
    --skip-annot       Skip make_annot step
    --skip-ldscore     Skip ldsc --l2 step
    --skip-h2          Skip ldsc --h2 step
    --parse-only       Only rebuild results/sc_ldsc/bryois_lvl<level>_all.tsv from the
                       existing .results files (needs no reference data)

Time estimates (NJobs=6, Lvl5):
    Download:   < 5 min
    make_annot: ~ 2-3 hours
    ldsc --l2:  ~ 8-12 hours (overnight)
    ldsc --h2:  ~ 30-60 min
"""

import os
import sys
import gzip
import shutil
import argparse
import subprocess
import urllib.request
import urllib.error
import json
import logging
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

# ── Configuration ──────────────────────────────────────────────────────────────
PROJECT    = Path("C:/AD_Schizo")
REF        = PROJECT / "reference"
TOOLS      = PROJECT / "tools"
DATA       = PROJECT / "data" / "processed"
RESULTS    = PROJECT / "results" / "sc_ldsc"
LOGS       = PROJECT / "logs"

PY         = Path(os.environ["USERPROFILE"]) / "miniconda3" / "envs" / "ldsc_env" / "python.exe"
LDSC_PY    = TOOLS / "ldsc_py3" / "ldsc.py"
MAKE_ANNOT = PROJECT / "scripts" / "10b_bryois_make_annot.py"
PLINK_DIR  = REF / "1000G_EUR_Phase3_plink"
BASELINE   = str(REF / "baselineLD.")
WEIGHTS    = str(REF / "1000G_Phase3_weights_hm3_no_MHC" / "weights.hm3_noMHC.")
FRQ        = str(REF / "1000G_Phase3_frq" / "1000G.EUR.QC.")
AD_SS      = str(DATA / "AD_munged.sumstats.gz")
SCZ_SS     = str(DATA / "SCZ_munged.sumstats.gz")

GH_RAW = "https://raw.githubusercontent.com/jbryois/scRNA_disease/master/Code_Paper"
GH_API = "https://api.github.com/repos/jbryois/scRNA_disease/contents/Code_Paper"


def setup_logging(log_file: Path):
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s  %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(log_file, mode="a"),
        ],
    )


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--level",         type=int, default=5, choices=[4, 5])
    p.add_argument("--njobs",         type=int, default=6)
    p.add_argument("--skip-download", action="store_true")
    p.add_argument("--skip-annot",    action="store_true")
    p.add_argument("--skip-ldscore",  action="store_true")
    p.add_argument("--skip-h2",       action="store_true")
    p.add_argument("--parse-only",    action="store_true")
    return p.parse_args()


def level_dirs(level: int):
    bryois_dir  = REF / "bryois_sc_ldsc"
    bed_dir     = bryois_dir / f"beds_lvl{level}"
    annot_dir   = bryois_dir / f"annotations_lvl{level}"
    ldscore_dir = bryois_dir / f"ldscores_lvl{level}"
    res_dir     = RESULTS / f"bryois_lvl{level}"
    ct_list_f   = bryois_dir / f"cell_type_list_lvl{level}.txt"
    for d in [bed_dir, annot_dir, ldscore_dir, res_dir, LOGS]:
        d.mkdir(parents=True, exist_ok=True)
    return bed_dir, annot_dir, ldscore_dir, res_dir, ct_list_f


# ── Step 1: Discover and download BED files ────────────────────────────────────
def get_cell_types(level: int) -> list:
    subdir = f"Code_Zeisel_lvl{level}/LDSC/Bed" if level == 5 else "Code_Zeisel/LDSC/Bed"
    api_url = f"{GH_API}/{subdir}"
    req = urllib.request.Request(api_url, headers={"Accept": "application/vnd.github.v3+json"})
    with urllib.request.urlopen(req, timeout=30) as r:
        items = json.loads(r.read())
    return [i["name"].replace(".bed", "") for i in items if i["name"].endswith(".bed")]


def download_bed(args_tuple):
    ct, bed_dir, level = args_tuple
    out_f = bed_dir / f"{ct}.bed"
    if out_f.exists() and out_f.stat().st_size > 1000:
        return ct, True, "skip"
    subdir = f"Code_Zeisel_lvl{level}/LDSC/Bed" if level == 5 else "Code_Zeisel/LDSC/Bed"
    url = f"{GH_RAW}/{subdir}/{ct}.bed"
    try:
        urllib.request.urlretrieve(url, out_f)
        return ct, True, "ok"
    except Exception as e:
        return ct, False, str(e)


# ── Step 2: make_annot ────────────────────────────────────────────────────────
def run_make_annot(args_tuple):
    ct, bed_dir, annot_dir = args_tuple
    bed_f = bed_dir / f"{ct}.bed"
    ok_chr = []
    for chrom in range(1, 23):
        annot_f = annot_dir / f"{ct}.{chrom}.annot.gz"
        if annot_f.exists():
            ok_chr.append(chrom)
            continue
        bim_f = PLINK_DIR / f"1000G.EUR.QC.{chrom}.bim"
        if not bim_f.exists():
            continue
        r = subprocess.run(
            [str(PY), str(MAKE_ANNOT),
             "--bed-file", str(bed_f),
             "--bimfile",  str(bim_f),
             "--annot-file", str(annot_f)],
            capture_output=True, text=True
        )
        if r.returncode == 0:
            ok_chr.append(chrom)
    return ct, len(ok_chr)


# ── Step 3: ldsc --l2 ─────────────────────────────────────────────────────────
def run_ldscore(args_tuple):
    ct, annot_dir, ldscore_dir = args_tuple
    ok_chr = []
    try:
        for chrom in range(1, 23):
            ld_f = ldscore_dir / f"{ct}.{chrom}.l2.ldscore.gz"
            if ld_f.exists():
                ok_chr.append(chrom)
                continue
            annot_f = annot_dir / f"{ct}.{chrom}.annot.gz"
            bfile   = str(PLINK_DIR / f"1000G.EUR.QC.{chrom}")
            out_pfx = str(ldscore_dir / f"{ct}.{chrom}")
            if not annot_f.exists():
                continue
            r = subprocess.run(
                [str(PY), str(LDSC_PY),
                 "--l2",
                 "--bfile",     bfile,
                 "--annot",     str(annot_f),
                 "--ld-wind-cm", "1",
                 "--print-snps", str(REF / "w_hm3.snp_only.txt"),
                 "--out",       out_pfx],
                capture_output=True, text=True, timeout=600
            )
            if r.returncode == 0:
                ok_chr.append(chrom)
            else:
                logging.warning(f"  ldsc --l2 failed: {ct} chr{chrom}: {r.stderr[-200:]}")
    except Exception as e:
        logging.error(f"  run_ldscore EXCEPTION {ct}: {e}")
    return ct, len(ok_chr)


# ── Step 4: ldsc --h2 ────────────────────────────────────────────────────────
def run_h2(args_tuple):
    ct, ldscore_dir, res_dir, trait, ss_file = args_tuple
    out_pfx = str(res_dir / f"{trait}_{ct}")
    if Path(out_pfx + ".results").exists():
        return ct, trait, "skip"
    # Verify all 22 chr LD scores exist
    missing = [c for c in range(1, 23) if not (ldscore_dir / f"{ct}.{c}.l2.ldscore.gz").exists()]
    if missing:
        return ct, trait, f"missing_chr={missing[:3]}"
    ld_pfx = str(ldscore_dir / f"{ct}.")
    r = subprocess.run(
        [str(PY), str(LDSC_PY),
         "--h2",         ss_file,
         "--ref-ld-chr", f"{BASELINE},{ld_pfx}",
         "--w-ld-chr",   WEIGHTS,
         "--frqfile-chr", FRQ,
         "--overlap-annot",
         "--print-coefficients",
         "--out",        out_pfx],
        capture_output=True, text=True
    )
    status = "ok" if r.returncode == 0 else f"err:{r.stderr[-100:]}"
    return ct, trait, status


# ── Step 5: Parse results ──────────────────────────────────────────────────────
def parse_results(cell_types, res_dir, level):
    try:
        import pandas as pd
    except ImportError:
        logging.warning("pandas not available for parsing; install in ldsc_env")
        return

    rows = []
    for trait in ["AD", "SCZ"]:
        for ct in cell_types:
            rf = res_dir / f"{trait}_{ct}.results"
            if not rf.exists():
                continue
            df = pd.read_csv(rf, sep="\t")
            # The cell-type annotation is the last LD-score file given to --ref-ld-chr,
            # so it is always the last row (Category "L2_1").
            row = df.iloc[-1]
            assert str(row["Category"]) == "L2_1", f"{rf}: unexpected last row {row['Category']}"
            # Column names vary slightly between LDSC versions
            def col(names):
                for n in names:
                    if n in df.columns:
                        return row[n]
                return float("nan")
            rows.append({
                "trait":      trait,
                "cell_type":  ct,
                "prop_snps":  col(["Prop._SNPs",   "Prop_SNPs"]),
                "prop_h2":    col(["Prop._h2",     "Prop_h2"]),
                "enrichment": col(["Enrichment",   "Enrichment"]),
                "enrich_se":  col(["Enrichment_std_error"]),
                "enrich_p":   col(["Enrichment_p"]),
                "coeff":      col(["Coefficient"]),
                "coeff_se":   col(["Coefficient_std_error"]),
                "coeff_z":    col(["Coefficient_z-score", "Coefficient_z_score"]),
            })

    if not rows:
        logging.warning("No results parsed.")
        return

    out = pd.DataFrame(rows)
    n_ct = out[out["trait"] == "AD"].shape[0]
    bonf = 0.05 / max(1, n_ct)

    # Significance test for a cell type (R1 correction, 2026-12).
    # The test is the one-sided P value of the regression coefficient (tau > 0), i.e. the
    # contribution of the cell-type annotation to heritability conditional on the baseline-LD
    # annotations (Finucane et al. 2018; Bryois et al. 2020). The earlier version of this
    # step applied the Bonferroni and FDR corrections to Enrichment_p instead. Enrichment_p
    # tests Prop._h2 / Prop._SNPs > 1 without conditioning on the baseline model; because
    # every cell-type annotation is built from gene windows, almost all of them pass it
    # (AD 255/265, SCZ 224/265). Enrichment and its P value are kept for description only.
    from scipy.stats import norm
    from statsmodels.stats.multitest import multipletests
    out["coeff_p"] = norm.sf(out["coeff_z"].astype(float))
    out["coeff_bonf_sig"] = out["coeff_p"] < bonf
    for trait in ["AD", "SCZ"]:
        mask = out["trait"] == trait
        # Benjamini-Hochberg within each trait across all tested cell types
        out.loc[mask, "coeff_fdr"] = multipletests(out.loc[mask, "coeff_p"].values, method="fdr_bh")[1]
        out.loc[mask, "enrich_fdr"] = multipletests(out.loc[mask, "enrich_p"].values, method="fdr_bh")[1]
        out.loc[mask, "coeff_rank"] = out.loc[mask, "coeff_p"].rank(method="min").astype(int)
    out["coeff_rank"] = out["coeff_rank"].astype(int)
    out["coeff_fdr_sig"] = out["coeff_fdr"] < 0.05

    out = out[["trait", "cell_type", "prop_snps", "prop_h2", "enrichment", "enrich_se", "enrich_p",
               "enrich_fdr", "coeff", "coeff_se", "coeff_z", "coeff_p", "coeff_fdr", "coeff_rank",
               "coeff_bonf_sig", "coeff_fdr_sig"]]
    out_f = RESULTS / f"bryois_lvl{level}_all.tsv"
    out.to_csv(out_f, sep="\t", index=False)
    logging.info(f"Results saved: {out_f}")

    for trait in ["AD", "SCZ"]:
        sub = out[out["trait"] == trait]
        logging.info(f"{trait}: {int(sub['coeff_fdr_sig'].sum())}/{len(sub)} cell types at FDR<5% "
                     f"(coefficient test); {int(sub['coeff_bonf_sig'].sum())} at Bonferroni; "
                     f"{int((sub['coeff_p'] < 0.05).sum())} at nominal P<0.05 | "
                     f"enrichment test (descriptive): {int((sub['enrich_fdr'] < 0.05).sum())}/{len(sub)} at FDR<5%")
        top = sub.nsmallest(10, "coeff_p")
        logging.info(f"\n=== {trait} top 10 by coefficient P ===\n"
                     f"{top[['cell_type','enrichment','coeff_z','coeff_p','coeff_fdr']].to_string()}")


# ── Main ───────────────────────────────────────────────────────────────────────
def main():
    args = parse_args()
    if args.parse_only:
        LOGS.mkdir(parents=True, exist_ok=True)
        setup_logging(LOGS / f"10b_bryois_lvl{args.level}.log")
        res_dir = RESULTS / f"bryois_lvl{args.level}"
        cts = sorted(p.name[len("AD_"):-len(".results")] for p in res_dir.glob("AD_*.results"))
        logging.info(f"[parse-only] {len(cts)} cell types found in {res_dir}")
        parse_results(cts, res_dir, args.level)
        return
    bed_dir, annot_dir, ldscore_dir, res_dir, ct_list_f = level_dirs(args.level)

    log_f = LOGS / f"10b_bryois_lvl{args.level}.log"
    setup_logging(log_f)
    logging.info(f"=== Bryois sc-LDSC pipeline | Level={args.level} | NJobs={args.njobs} ===")

    # ── [1] Cell types
    if ct_list_f.exists():
        cell_types = ct_list_f.read_text().splitlines()
        logging.info(f"[1] Cell types from cache: {len(cell_types)}")
    else:
        logging.info("[1] Fetching cell-type list from GitHub...")
        cell_types = get_cell_types(args.level)
        ct_list_f.write_text("\n".join(cell_types))
        logging.info(f"  Found {len(cell_types)} cell types")

    # ── [2] Download BED files
    if not args.skip_download:
        logging.info(f"[2] Downloading {len(cell_types)} BED files...")
        dl_args = [(ct, bed_dir, args.level) for ct in cell_types]
        with ThreadPoolExecutor(max_workers=min(args.njobs, 20)) as ex:
            results = list(ex.map(download_bed, dl_args))
        n_ok   = sum(1 for _, ok, s in results if ok and s == "ok")
        n_skip = sum(1 for _, ok, s in results if s == "skip")
        n_fail = sum(1 for _, ok, _ in results if not ok)
        logging.info(f"  Downloaded: {n_ok} new, {n_skip} cached, {n_fail} failed")
        failed = [ct for ct, ok, _ in results if not ok]
        if failed:
            logging.warning(f"  Failed: {failed[:5]}")
    else:
        logging.info("[2] Skipping download")

    present = [ct for ct in cell_types if (bed_dir / f"{ct}.bed").exists()]
    logging.info(f"  BED files present: {len(present)}/{len(cell_types)}")

    # ── [3] make_annot
    if not args.skip_annot:
        need = [ct for ct in present if not (annot_dir / f"{ct}.22.annot.gz").exists()]
        logging.info(f"[3] make_annot: {len(need)} cell types to annotate...")
        if need:
            t0 = time.time()
            with ThreadPoolExecutor(max_workers=args.njobs) as ex:
                results = list(ex.map(run_make_annot, [(ct, bed_dir, annot_dir) for ct in need]))
            dt = time.time() - t0
            ok = sum(1 for _, n in results if n == 22)
            logging.info(f"  Complete (22 chr): {ok}/{len(need)} in {dt/60:.1f} min")
    else:
        logging.info("[3] Skipping make_annot")

    complete_annot = [ct for ct in present if (annot_dir / f"{ct}.22.annot.gz").exists()]
    logging.info(f"  Annotation complete: {len(complete_annot)}/{len(cell_types)}")

    # ── [4] ldsc --l2
    if not args.skip_ldscore:
        need_ld = [ct for ct in complete_annot if not (ldscore_dir / f"{ct}.22.l2.ldscore.gz").exists()]
        logging.info(f"[4] ldsc --l2: {len(need_ld)} cell types to process...")
        if need_ld:
            t0 = time.time()
            with ThreadPoolExecutor(max_workers=args.njobs) as ex:
                results = list(ex.map(run_ldscore, [(ct, annot_dir, ldscore_dir) for ct in need_ld]))
            dt = time.time() - t0
            ok = sum(1 for _, n in results if n == 22)
            logging.info(f"  Complete (22 chr): {ok}/{len(need_ld)} in {dt/60:.1f} min")
    else:
        logging.info("[4] Skipping LD score computation")

    complete_ld = [ct for ct in complete_annot if (ldscore_dir / f"{ct}.22.l2.ldscore.gz").exists()]
    logging.info(f"  LD scores complete: {len(complete_ld)}/{len(cell_types)}")

    # ── [5] ldsc --h2
    if not args.skip_h2:
        traits = [("AD", AD_SS), ("SCZ", SCZ_SS)]
        for trait, ss in traits:
            if not Path(ss).exists():
                logging.warning(f"  {trait} sumstats not found: {ss}")
                continue
            need_h2 = [(ct, ldscore_dir, res_dir, trait, ss) for ct in complete_ld
                       if not (res_dir / f"{trait}_{ct}.results").exists()]
            logging.info(f"[5] ldsc --h2 {trait}: {len(need_h2)} runs...")
            if need_h2:
                t0 = time.time()
                njobs_h2 = min(args.njobs, 4)
                with ThreadPoolExecutor(max_workers=njobs_h2) as ex:
                    futures = {ex.submit(run_h2, a): a[0] for a in need_h2}
                    n_done = 0
                    for fut in as_completed(futures):
                        ct, trait_r, status = fut.result()
                        n_done += 1
                        if status != "ok" and status != "skip":
                            logging.warning(f"  h2 {trait} {ct}: {status}")
                        if n_done % 20 == 0:
                            elapsed = time.time() - t0
                            logging.info(f"  {trait} progress: {n_done}/{len(need_h2)} in {elapsed/60:.1f} min")
                dt = time.time() - t0
                done = sum(1 for ct in complete_ld if (res_dir / f"{trait}_{ct}.results").exists())
                logging.info(f"  {trait} done: {done}/{len(complete_ld)} in {dt/60:.1f} min")
    else:
        logging.info("[5] Skipping ldsc --h2")

    # ── [6] Parse results
    logging.info("[6] Parsing results...")
    parse_results(complete_ld, res_dir, args.level)

    logging.info(f"=== Pipeline complete ===")
    logging.info(f"Results: {res_dir}")
    logging.info(f"Summary: {RESULTS / f'bryois_lvl{args.level}_all.tsv'}")


if __name__ == "__main__":
    # Windows multiprocessing guard (not needed for ThreadPool but kept for safety)
    main()
