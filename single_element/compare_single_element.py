"""Compare the LS-DYNA one-element results with the Python Ogden curves in
uniaxial, equibiaxial and pure shear, and draw the combined figure.

For each mode, reads <mode>/binout* (spcforc for the reaction, nodout for the
loaded face's displacement), converts to stretch and nominal stress (1 mm cube,
1 mm^2 initial area), and compares with calibration/fit_hyperelastic.nominal_stress.

For the relaxation mode (built with --prony), the LS-DYNA stress history is
compared with the linear-viscoelastic prediction for the same ramp-and-hold:
    P(t) = P_E(t) + sum r_i * integral exp(-beta_i (t - s)) dP_E/ds ds
with P_E the Ogden nominal stress. Valid at small strain, where VFLAG 0 and 1 agree.

Usage (repo root, venv active, after run_single_element.py):
    python single_element\\compare_single_element.py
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

TITLES = {"uniaxial": "Uniaxial tension", "biaxial": "Equibiaxial tension", "shear": "Pure shear"}


def read(b, group, key, mode):
    if group not in b.read():
        sys.exit(f"{mode}: binout has no '{group}' data. Groups found: {b.read()}")
    if key not in b.read(group):
        sys.exit(f"{mode}: '{key}' not in binout group '{group}'. Available: {b.read(group)}")
    return np.asarray(b.read(group, key))


def load_mode(mode, spec):
    run_dir = HERE / mode
    if not list(run_dir.glob("binout*")):
        sys.exit(f"No binout in {run_dir}. Run run_single_element.py first.")
    b = Binout(str(run_dir / "binout*"))
    t_f = read(b, "spcforc", "time", mode)
    f = read(b, "spcforc", f"{spec['reaction']}_force", mode)
    f = f.sum(axis=1) if f.ndim == 2 else f
    t_u = read(b, "nodout", "time", mode)
    u = read(b, "nodout", f"{spec['disp']}_displacement", mode)
    u = u.mean(axis=1) if u.ndim == 2 else u
    lam = 1.0 + np.interp(t_f, t_u, u)
    return lam, np.abs(f)  # nominal stress = force / 1 mm^2


def expected_relaxation(meta, t_out):
    """Linear-viscoelastic nominal stress for the smoothstep ramp and hold."""
    mu, alpha = meta["mu_abaqus"], meta["alpha"]
    ramp, t_end = meta["ramp"], meta["hold"]
    lam_hold = meta["modes"]["relaxation"]["stretch"]
    tg = np.unique(np.concatenate([np.linspace(0.0, ramp, 4001),
                                   np.geomspace(ramp * 1.0001, t_end, 4000)]))
    s = np.clip(tg / ramp, 0.0, 1.0)
    PE = nominal_stress(mu, alpha, 1.0 + (lam_hold - 1.0) * (3 * s ** 2 - 2 * s ** 3), "uniaxial")
    P = PE.copy()
    dPE, dt = np.diff(PE), np.diff(tg)
    for ri, bi in zip(meta["prony"]["ratio"], meta["prony"]["beta"]):
        x = bi * dt
        e = np.exp(-x)
        fac = np.where(x > 1e-12, -np.expm1(-x) / np.maximum(x, 1e-300), 1.0)
        h = np.zeros_like(tg)
        for n in range(1, tg.size):  # exact recursion for piecewise-linear P_E
            h[n] = e[n - 1] * h[n - 1] + dPE[n - 1] * fac[n - 1]
        P += ri * h
    return np.interp(t_out, tg, P), float(nominal_stress(mu, alpha, [lam_hold], "uniaxial")[0])


def compare_relaxation(meta):
    spec = meta["modes"]["relaxation"]
    run_dir = HERE / "relaxation"
    if not list(run_dir.glob("binout*")):
        sys.exit(f"No binout in {run_dir}. Run run_single_element.py first.")
    b = Binout(str(run_dir / "binout*"))
    t = read(b, "spcforc", "time", "relaxation")
    f = read(b, "spcforc", "z_force", "relaxation")
    P_dyna = np.abs(f.sum(axis=1) if f.ndim == 2 else f)
    P_py, PE_hold = expected_relaxation(meta, t)
    pr = meta["prony"]
    after = t >= 3 * meta["ramp"]
    diff = 100 * (P_dyna - P_py) / PE_hold  # in % of the long-term (elastic) stress
    print(f"Relaxation check: {pr['variant']}, VFLAG = {pr['vflag']}, {meta['model']}, PR = {meta['pr']}, "
          f"stretch {spec['stretch']} in {meta['ramp'] * 1e6:.0f} us, held to {meta['hold'] * 1e3:g} ms")
    print(f"{'time':>10}{'LS-DYNA P/P_E':>16}{'Python P/P_E':>15}{'diff (% of P_E)':>17}")
    for target in (1e-4, 1e-3, 4e-3, 1e-2, 2e-2, meta["hold"]):
        i = np.argmin(np.abs(t - target))
        print(f"{t[i] * 1e3:>8.3f}ms{P_dyna[i] / PE_hold:>16.4f}{P_py[i] / PE_hold:>15.4f}{diff[i]:>+17.2f}")
    mx = float(np.max(np.abs(diff[after])))
    print(f"max |diff| after {3 * meta['ramp'] * 1e6:.0f} us: {mx:.2f} % of the long-term stress")

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    m = t > 0
    ax.semilogx(t[m], P_dyna[m] / PE_hold, "-", lw=2, label="LS-DYNA, 1 element")
    ax.semilogx(t[m], P_py[m] / PE_hold, "--", lw=2, label="Prony prediction (Python)")
    ax.axhline(1.0, color="grey", ls=":", lw=1, label="long-term (hyperelastic) stress")
    ax.axvline(meta["ramp"], color="grey", ls="--", lw=0.8)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("nominal stress / long-term stress")
    ax.set_title(f"Relaxation, {pr['variant']}, VFLAG = {pr['vflag']} (max |diff| {mx:.1f}%)", fontsize=10)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    tag = f"{pr['variant']}_vflag{pr['vflag']}_pr{str(meta['pr']).replace('.', '')}"
    out = HERE / "figures" / f"relaxation_check_{tag}.png"
    fig.savefig(out, dpi=150)
    (HERE / f"relaxation_check_{tag}.json").write_text(json.dumps(
        {"variant": pr["variant"], "vflag": pr["vflag"], "pr": meta["pr"],
         "max_abs_diff_pct_of_PE": mx}, indent=2))
    print(f"\nWrote {out.relative_to(ROOT)}")


def main():
    meta = json.loads((HERE / "single_element_meta.json").read_text())
    if "relaxation" in meta["modes"]:
        compare_relaxation(meta)
        meta["modes"] = {k: v for k, v in meta["modes"].items() if k != "relaxation"}
        if not meta["modes"]:
            return
    mu, alpha = meta["mu_abaqus"], meta["alpha"]
    test = pd.read_csv(ROOT / "data" / "test_data.csv")
    modes = list(meta["modes"])
    summary = {"model": meta["model"], "pr": meta["pr"], "modes": {}}

    print(f"{meta['model']}, PR = {meta['pr']}: LS-DYNA vs Python, % difference")
    print(f"{'mode':<10}{'1.5':>9}{'2.0':>9}{'3.0':>9}{'4.0':>9}"
          f"{'max|d| 1.1-2':>15}{'max|d| all':>13}")
    fig, axes = plt.subplots(1, len(modes), figsize=(4.8 * len(modes), 4.2), squeeze=False)
    for ax, mode in zip(axes[0], modes):
        lam, P_dyna = load_mode(mode, meta["modes"][mode])
        P_py = nominal_stress(mu, alpha, lam, mode)
        valid = lam >= 1.1  # relative difference is meaningless at near-zero stress
        rel = np.full_like(lam, np.nan)
        rel[valid] = 100 * (P_dyna[valid] / P_py[valid] - 1.0)
        at = {}
        for target in (1.5, 2.0, 3.0, 4.0):
            if lam.max() >= target - 0.01:  # the run ends a hair short of its target stretch
                at[str(target)] = float(rel[np.argmin(np.abs(lam - target))])
        in_range = valid & (lam <= 2.0)
        m12 = float(np.nanmax(np.abs(rel[in_range]))) if in_range.any() else float("nan")
        mall = float(np.nanmax(np.abs(rel[valid])))
        cells = "".join(f"{at[k]:>+9.2f}" if k in at else f"{'':>9}" for k in ("1.5", "2.0", "3.0", "4.0"))
        print(f"{mode:<10}{cells}{m12:>15.2f}{mall:>13.2f}")
        summary["modes"][mode] = {"diff_pct_at_stretch": at, "max_abs_diff_pct_1p1_to_2": m12,
                                  "max_abs_diff_pct_all": mall, "max_stretch": float(lam.max())}

        d = test[(test["mode"] == mode) & (test["stretch"] <= lam.max() * 1.02)]
        ax.plot(d["stretch"], d["nominal_stress_MPa"], "ko", ms=4, label="Treloar (1944)")
        lam_c = np.linspace(1.0, lam.max(), 300)
        ax.plot(lam_c, nominal_stress(mu, alpha, lam_c, mode), "-", lw=2, label=f"Python {meta['model']}")
        ax.plot(lam, P_dyna, "--", lw=2, label="LS-DYNA, 1 element")
        ax.set_title(f"{TITLES[mode]}  (max |diff| to stretch 2: {m12:.1f}%)", fontsize=10)
        ax.set_xlabel("stretch")
        ax.set_ylabel("nominal stress (MPa)")
        ax.grid(alpha=0.3)
    axes[0][0].legend()
    fig.suptitle(f"LS-DYNA single-element check, {meta['model']}, PR = {meta['pr']}", fontsize=11)
    fig.tight_layout()

    (HERE / "figures").mkdir(exist_ok=True)
    tag = f"pr{str(meta['pr']).replace('.', '')}"
    out_png = HERE / "figures" / f"single_element_check_{tag}.png"
    fig.savefig(out_png, dpi=150)
    out_json = HERE / f"single_element_check_{tag}.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nWrote {out_png.relative_to(ROOT)} and {out_json.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
