"""Copy only the publishable files into a clean folder for upload (GitHub website).

Kept: scripts (.py), README and docs (.md), data and results (.csv, .json), LS-DYNA
decks (.k), figures (.png), requirements.txt, LICENSE, .gitignore and the Abaqus
baseline input. Case folders and per-case figures are kept only for the cases the
README reports (component/results_final.csv, plus D02's alias 'baseline' and the
quasi-static runs). Left out: the virtual environment, all solver output, the
debugging runs, the HTML preview and anything else.

The website accepts at most 100 files per upload, so the script also writes a
plan that splits the release into upload batches by top-level folder.

Usage (repo root, venv active):
    python make_release.py                       # -> ..\\lsdyna-elastomer-calibration-release
    python make_release.py C:\\Temp\\release
"""
import csv
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
KEEP_EXT = {".py", ".md", ".csv", ".json", ".k", ".png", ".txt"}
KEEP_NAMES = {"LICENSE", ".gitignore", "requirements.txt"}
SKIP_DIRS = {".venv", "__pycache__", ".git"}
SKIP_FILES = {"README_preview.html", "gitignore.txt"}
WEB_FILE_LIMIT_MB = 25


def reported_cases():
    f = ROOT / "component" / "results_final.csv"
    if not f.exists():
        sys.exit("component\\results_final.csv not found: run python component\\make_final_results.py first")
    ids = {r["case_id"] for r in csv.DictReader(open(f, newline=""))}
    return ids | {"baseline", "qs", "qs120"}


def keep(path, cases):
    rel = path.relative_to(ROOT)
    parts = rel.parts
    if any(p in SKIP_DIRS for p in parts) or path.name in SKIP_FILES:
        return False
    if parts[:2] == ("component", "cases") and len(parts) > 2 and parts[2] not in cases:
        return False
    if parts[:2] == ("component", "figures") and path.name.startswith("case_") \
            and path.stem[len("case_"):] not in cases:
        return False
    if path.suffix == ".inp":
        return parts[0] == "abaqus" and path.name.startswith("abq_baseline")
    return path.name in KEEP_NAMES or path.suffix.lower() in KEEP_EXT


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / (ROOT.name + "-release")
    if out.exists():
        shutil.rmtree(out)
    cases = reported_cases()
    files = [p for p in ROOT.rglob("*") if p.is_file() and keep(p, cases)]
    big = [(p, p.stat().st_size / 1e6) for p in files if p.stat().st_size > WEB_FILE_LIMIT_MB * 1e6]
    for p in files:
        dst = out / p.relative_to(ROOT)
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, dst)

    total = sum(p.stat().st_size for p in files) / 1e6
    print(f"Copied {len(files)} files ({total:.1f} MB) to {out}")
    for missing in ("LICENSE", ".gitignore", "requirements.txt", "README.md"):
        if not (ROOT / missing).exists():
            print(f"  WARNING: {missing} not found in the repo root")
    if big:
        print(f"  WARNING: files over the website's {WEB_FILE_LIMIT_MB} MB limit:")
        for p, mb in big:
            print(f"    {p.relative_to(ROOT)}  {mb:.1f} MB")

    # upload batches of at most 100 files, grouped by top-level folder
    groups = {}
    for p in files:
        rel = p.relative_to(ROOT)
        top = rel.parts[0] if len(rel.parts) > 1 else "(root files)"
        groups.setdefault(top, []).append(rel)
    print("\nUpload batches (the website takes up to 100 files at a time):")
    for top, rels in sorted(groups.items()):
        n = len(rels)
        note = "" if n <= 100 else "  -> more than 100: upload its subfolders separately"
        print(f"  {top:<16} {n:4d} files{note}")
        if n > 100:
            sub = {}
            for r in rels:
                key = "/".join(r.parts[:2]) if len(r.parts) > 2 else top
                sub[key] = sub.get(key, 0) + 1
            for k, v in sorted(sub.items()):
                print(f"      {k:<28} {v:4d}")


if __name__ == "__main__":
    main()
