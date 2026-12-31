"""Compare the LS-DYNA one-element uniaxial result with the Python Ogden curve.

Reads binout* in single_element/ (spcforc for the reaction force, nodout for
the top-face displacement), converts to stretch and nominal stress (1 mm^2
initial area), and compares with calibration/fit_hyperelastic.nominal_stress.

Usage (from the repo root, venv active, after the LS-DYNA run):
    python single_element\\compare_uniaxial.py
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lasso.dyna import Binout

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "calibration"))
from fit_hyperelastic import nominal_stress  # noqa: E402


def read(b, group, key):
    if key not in b.read(group):
        sys.exit(f"'{key}' not in binout group '{group}'. Available: {b.read(group)}")
    return np.asarray(b.read(group, key))


def main():
    meta = json.loads((HERE / "uniaxial_meta.json").read_text())
    files = sorted(HERE.glob("binout*"))
    if not files:
        sys.exit(f"No binout files in {HERE}. Run LS-DYNA on uniaxial.k there first.")
    b = Binout(str(HERE / "binout*"))
    for group in ("spcforc", "nodout"):
        if group not in b.read():
            sys.exit(f"binout has no '{group}' data. Groups found: {b.read()}")

    t_f = read(b, "spcforc", "time")
    fz = read(b, "spcforc", "z_force")
    fz = fz.sum(axis=1) if fz.ndim == 2 else fz
    t_u = read(b, "nodout", "time")
    uz = read(b, "nodout", "z_displacement")
    uz = uz.mean(axis=1) if uz.ndim == 2 else uz  # the four top nodes move together

    lam = 1.0 + np.interp(t_f, t_u, uz)  # 1 mm cube: stretch = 1 + displacement
    P_dyna = np.abs(fz) / 1.0            # 1 mm^2 initial area: nominal stress = force
    P_py = nominal_stress(meta["mu_abaqus"], meta["alpha"], lam, "uniaxial")

    mask = lam >= 1.1  # relative difference is meaningless at near-zero stress
    rel = 100 * (P_dyna[mask] / P_py[mask] - 1.0)
    print(f"{meta['model']}, PR = {meta['pr']}, stretch up to {lam.max():.3f}")
    print(f"LS-DYNA vs Python, stretch >= 1.1 ({mask.sum()} output points):")
    print(f"  mean difference {rel.mean():+.2f} %,  max |difference| {np.abs(rel).max():.2f} %")
    for target in (1.5, 2.0, 3.0, 4.0):
        if lam.max() >= target:
            i = np.argmin(np.abs(lam - target))
            print(f"  stretch {lam[i]:.3f}:  LS-DYNA {P_dyna[i]:.4f} MPa   Python {P_py[i]:.4f} MPa"
                  f"   ({100 * (P_dyna[i] / P_py[i] - 1):+.2f} %)")

    df = pd.read_csv(ROOT / "data" / "test_data.csv")
    df = df[(df["mode"] == "uniaxial") & (df["stretch"] <= lam.max() * 1.02)]
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.plot(df["stretch"], df["nominal_stress_MPa"], "ko", ms=4, label="Treloar (1944)")
    lam_c = np.linspace(1.0, lam.max(), 300)
    ax.plot(lam_c, nominal_stress(meta["mu_abaqus"], meta["alpha"], lam_c, "uniaxial"),
            "-", lw=2, label=f"Python {meta['model']}")
    ax.plot(lam, P_dyna, "--", lw=2, label="LS-DYNA, 1 element")
    ax.set_xlabel("stretch")
    ax.set_ylabel("nominal stress (MPa)")
    ax.set_title("Uniaxial tension: LS-DYNA vs fitted model")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    out = HERE / "figures" / "uniaxial_check.png"
    fig.savefig(out, dpi=150)
    print(f"\nWrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
