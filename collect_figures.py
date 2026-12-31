"""Copy the figures the README uses into figures/ at the repo root, with stable,
ordered names, so the README links never depend on case or run names.

Usage (repo root, venv active), after every analysis and figure script has run:
    python collect_figures.py
"""
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIGS = [
    ("01_fit_vs_data.png", "calibration/figures/fit_vs_data_uniaxial-shear.png"),
    ("02_bootstrap.png", "calibration/figures/bootstrap.png"),
    ("03_single_element_check.png", "single_element/figures/single_element_check_pr0499.png"),
    ("04_prony_comparison.png", "calibration/figures/prony_comparison.png"),
    ("05_relaxation_check.png", "single_element/figures/relaxation_check_br_fast_vflag0_pr0499.png"),
    ("06_baseline_impact.png", "component/figures/case_D02.png"),
    ("07_force_uncertainty_band.png", "component/figures/uq_band.png"),
    ("08_doe_summary.png", "component/figures/doe_summary.png"),
    ("09_uq_summary.png", "component/figures/uq_summary.png"),
    ("10_quasi_static_check.png", "component/figures/qs_check_qs120.png"),
    ("11_abaqus_vs_lsdyna.png", "abaqus/compare_abq_baseline_D02.png"),
]


def main():
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    missing = []
    for name, src in FIGS:
        s = ROOT / src
        if s.exists():
            shutil.copy2(s, out / name)
            print(f"  {name:<32} <- {src}")
        else:
            missing.append(src)
    if missing:
        print("\nMissing (run the script that makes each one, then rerun this):")
        for m in missing:
            print("  " + m)
    print(f"\n{len(FIGS) - len(missing)} of {len(FIGS)} figures in figures\\")


if __name__ == "__main__":
    main()
