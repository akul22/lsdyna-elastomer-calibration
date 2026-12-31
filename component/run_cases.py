"""Part 2: run LS-DYNA on component cases, one at a time, each in its own folder.

The solver path comes from the LSDYNA_EXE environment variable if set,
otherwise the R16.1 Student default. Screen output goes to
cases/<case_id>/run.log; one status line is printed per case.

Usage (repo root, venv active):
    python component\\run_cases.py baseline fric06 fric10
    python component\\run_cases.py --all            # every case folder with a main.k
    python component\\run_cases.py --all --skip-done
"""
import argparse
import os
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = HERE / "cases"
DEFAULT_EXE = (r"C:\Program Files\LS-DYNA Suite R16.1 Student\lsdyna"
               r"\ls-dyna_smp_d_R16.1_180-gd50332dbe5_winx64_ifort190_sse2_studentversion.exe")


def finished(case_dir):
    m = case_dir / "messag"
    return m.exists() and "N o r m a l" in m.read_text(errors="ignore")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cases", nargs="*")
    ap.add_argument("--all", action="store_true", help="run every case folder that has a main.k")
    ap.add_argument("--skip-done", action="store_true", help="skip cases that already ended normally")
    ap.add_argument("--ncpu", default="-4", help="negative = consistent results")
    args = ap.parse_args()
    exe = os.environ.get("LSDYNA_EXE", DEFAULT_EXE)
    if not Path(exe).exists():
        raise SystemExit(f"LS-DYNA executable not found: {exe}\nSet LSDYNA_EXE to its path.")
    ids = sorted(d.name for d in CASES.iterdir() if (d / "main.k").exists()) if args.all else args.cases
    if not ids:
        raise SystemExit("No cases given. Name them, or use --all.")

    t_all = time.time()
    for i, cid in enumerate(ids, 1):
        d = CASES / cid
        if not (d / "main.k").exists():
            print(f"[{i}/{len(ids)}] {cid:<14} no main.k, skipped (build it with build_deck.py)")
            continue
        if args.skip_done and finished(d):
            print(f"[{i}/{len(ids)}] {cid:<14} already finished, skipped")
            continue
        for old in list(d.glob("binout*")) + list(d.glob("d3plot*")):  # stale results
            old.unlink()
        print(f"[{i}/{len(ids)}] {cid:<14} running ...", end="", flush=True)
        t0 = time.time()
        with open(d / "run.log", "w") as log:
            subprocess.run([exe, "i=main.k", f"ncpu={args.ncpu}", "memory=200m"],
                           cwd=d, stdout=log, stderr=subprocess.STDOUT)
        status = "normal termination" if finished(d) else "ERROR: see messag / run.log"
        print(f"\r[{i}/{len(ids)}] {cid:<14} {status:<28} {(time.time() - t0) / 60:5.1f} min")
    print(f"Total {(time.time() - t_all) / 60:.1f} min. Next: python component\\extract.py {' '.join(ids)}")


if __name__ == "__main__":
    main()
