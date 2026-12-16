#!/usr/bin/env python3
"""Rewrite the hard-coded project root in every script and config file.

The analyses were run with the repository checked out at C:/AD_Schizo (Windows; Git Bash
sees it as /c/AD_Schizo and WSL2 as /mnt/c/AD_Schizo). This tool replaces those paths with
the location of your own checkout, so that config.R, config.sh and all scripts point to it.

Usage (run from the repository root):
    python tools/set_project_root.py --root /path/to/ad-scz-gene
    python tools/set_project_root.py --root D:/work/ad-scz --wsl-root /mnt/d/work/ad-scz
    python tools/set_project_root.py --root ... --dry-run      # list the changes only

--root      path used by R, Python and Git Bash scripts (forward slashes).
--wsl-root  path used by the WSL2/Linux-only scripts (MiXeR, SMR); defaults to --root.

From Git Bash, prefix the command with MSYS_NO_PATHCONV=1 so that a Linux-style
--wsl-root (/mnt/...) is not converted to a Windows path.

The AoU Workbench scripts (11b-11i, config_aou.*) use the Workbench paths
(/home/jupyter, $WORKSPACE_BUCKET) and are not affected.
"""
import argparse
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent.parent
TARGETS = ["config.R", "config.sh"] + sorted(
    str(p.relative_to(HERE)) for p in (HERE / "scripts").iterdir()
    if p.suffix in {".R", ".py", ".sh", ".bat", ".ps1"})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--wsl-root")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    root = a.root.rstrip("/\\").replace("\\", "/")
    wsl = (a.wsl_root or root).rstrip("/")
    m = re.match(r"^([A-Za-z]):/(.*)$", root)          # Windows drive path -> Git Bash form
    bash_root = f"/{m.group(1).lower()}/{m.group(2)}" if m else root
    rules = [
        ("/mnt/c/AD_Schizo", wsl),
        ("C:\\AD_Schizo", root.replace("/", "\\") if m else root),
        ("C:/AD_Schizo", root),
        ("/c/AD_Schizo", bash_root),
    ]
    total = 0
    for rel in TARGETS:
        p = HERE / rel
        s = p.read_text(encoding="utf-8")
        pat = re.compile("|".join(re.escape(o) for o, _ in rules))   # longest form first
        lut = dict(rules)
        new, n = pat.subn(lambda mm: lut[mm.group(0)], s)
        if n:
            total += n
            print(f"{rel}: {n} replacement(s)")
            if not a.dry_run:
                p.write_text(new, encoding="utf-8", newline="")
    print(f"{'Would replace' if a.dry_run else 'Replaced'} {total} path(s).")


if __name__ == "__main__":
    main()
