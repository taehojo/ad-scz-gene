@echo off
REM ==== AD-SCZ shared genetic architecture -- analysis code (ADJ-D-26-02921, R1) ====
REM Stage 10 (Cell-type heritability): Windows launcher for the h2 step of 10b (after 10c)
REM Manuscript: -
REM Run on: Local (Windows; cmd)
REM Main outputs: results/sc_ldsc/bryois_lvl5/
REM Run order and inputs: see README.md and MANIFEST.tsv at the repository root.
REM ============================================================================
REM LDSC_PY: path to python.exe of the ldsc_env conda environment. Set it as an environment variable
REM (e.g. set LDSC_PY=C:\path\to\miniconda3\envs\ldsc_env\python.exe); if unset, the python on PATH is used.
if "%LDSC_PY%"=="" set LDSC_PY=python
cd /d C:\AD_Schizo
"%LDSC_PY%" scripts\10b_bryois_full_pipeline.py --level 5 --njobs 4 --skip-download --skip-annot --skip-ldscore > logs\10b_bryois_pipeline_stdout.txt 2>&1
echo Exit code: %ERRORLEVEL% >> logs\10b_bryois_pipeline_stdout.txt
