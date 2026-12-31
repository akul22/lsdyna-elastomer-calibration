"""Run LS-DYNA on each single-element deck, one at a time, in its own folder.

The solver path comes from the LSDYNA_EXE environment variable if set,
otherwise the R16.1 Student default below. Each run's screen output goes to
<mode>/run.log; the script reports normal or error termination per mode.

Usage (repo root, venv active):
    python single_element\\run_single_element.py
    python single_element\\run_single_element.py --modes biaxial
"""
import argparse
import json
import os
import subprocess
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_EXE = (r"C:\Program Files\LS-DYNA Suite R16.1 Student\lsdyna"
               r"\ls-dyna_smp_d_R16.1_180-gd50332dbe5_winx64_ifort190_sse2_studentversion.exe")


def main():
    meta = json.loads((HERE / "single_element_meta.json").read_text())
    ap = argparse.ArgumentParser()
    ap.add_argument("--modes", default=",".join(meta["modes"]))
    ap.add_argument("--ncpu", default="-4", help="negative = consistent results")
    args = ap.parse_args()
    exe = os.environ.get("LSDYNA_EXE", DEFAULT_EXE)
    if not Path(exe).exists():
        raise SystemExit(f"LS-DYNA executable not found: {exe}\nSet LSDYNA_EXE to its path.")

    for mode in [m.strip() for m in args.modes.split(",")]:
        run_dir = HERE / mode
        t0 = time.time()
        with open(run_dir / "run.log", "w") as log:
            subprocess.run([exe, f"i={mode}.k", f"ncpu={args.ncpu}", "memory=200m"],
                           cwd=run_dir, stdout=log, stderr=subprocess.STDOUT)
        messag = run_dir / "messag"
        text = messag.read_text(errors="ignore") if messag.exists() else ""
        status = "normal termination" if "N o r m a l" in text else "ERROR: see messag / run.log"
        warnings = [ln.strip() for ln in text.splitlines() if "*** Warning" in ln]
        print(f"{mode:<10}{status:<32}{time.time() - t0:6.1f} s"
              + (f"   {len(warnings)} warning(s), first: {warnings[0]}" if warnings else ""))


if __name__ == "__main__":
    main()
