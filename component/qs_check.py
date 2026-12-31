"""Part 2, check 1: quasi-static compression of the bumper against hand estimates.

Reads the slow-compression case (built with build_deck.py --qs-strain), converts
the impactor travel to nominal strain and the contact force to the full bumper,
and compares with:
  lubricated bound  homogeneous uniaxial compression of the fitted Ogden model,
                    F = A * P_uniaxial(1 - strain); at small strain F = 3 mu0 A strain
  bonded estimate   Gent's shape-factor correction at small strain,
                    F = 3 mu0 (1 + 2 k S^2) A strain, k = 0.5 to 1, S = D / (4 H)
The plan's criterion: at small strain the LS-DYNA force lies between the bounds,
or within about 10-15 % of them. It also checks that the run really is quasi-
static (kinetic energy small against internal energy), and overlays the loading
branch of an impact case for comparison.

Usage (repo root, venv active, after the run):
    python component\\qs_check.py                 # case 'qs', impact case D02
    python component\\qs_check.py qs D02
"""
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, filtfilt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "calibration"))
from extract import FILTER_HZ, read_rbdout, read_rcforc, SYM  # noqa: E402
from fit_hyperelastic import nominal_stress  # noqa: E402


def read_matsum_part(path, mid=1):
    """(time, internal energy, kinetic energy) of one material from matsum."""
    t, ie, ke, cur = [], [], [], None
    for line in path.read_text(errors="ignore").replace("\r", "").split("\n"):
        s = line.split()
        if s[:2] == ["time", "="]:
            cur = float(s[2])
        elif len(s) > 5 and s[0] == "mat.#=" and int(s[1]) == mid and cur is not None:
            t.append(cur)
            ie.append(float(s[s.index("inten=") + 1]))
            ke.append(float(s[s.index("kinen=") + 1]))
    return np.array(t), np.array(ie), np.array(ke)


def curve(case):
    d = HERE / "cases" / case
    p = json.loads((d / "case.json").read_text())["params"]
    tf, fz = read_rcforc(d / "rcforc")
    tr, uz, vz = read_rbdout(d / "rbdout")
    strain = (np.interp(tf, tr, -uz) - p["gap_mm"]) / p["height_mm"]
    return p, tf, strain, SYM * np.abs(fz), d


def lowpass(t, x, hz=FILTER_HZ):
    ok = np.isfinite(x)
    b, a = butter(4, hz / (0.5 / np.median(np.diff(t[ok]))))
    y = np.full_like(x, np.nan)
    y[ok] = filtfilt(b, a, x[ok])
    return y


def main():
    qs_case = sys.argv[1] if len(sys.argv) > 1 else "qs"
    dyn_case = sys.argv[2] if len(sys.argv) > 2 else "D02"
    p, t, eps, F, d = curve(qs_case)
    D, H = p["diameter_mm"], p["height_mm"]
    A, S = math.pi * D ** 2 / 4, D / (4 * H)
    fit = json.loads((ROOT / "calibration" / "fit_hyperelastic_uniaxial-shear.json").read_text())
    q = fit["models"][p["model"]]["params"]
    n = sum(1 for k in q if k.startswith("mu"))
    mu = [q[f"mu{i}"] * p["stiffness_scale"] for i in range(1, n + 1)]
    al = [q[f"alpha{i}"] for i in range(1, n + 1)]
    mu0 = sum(mu)

    # quasi-static quality: the BUMPER's kinetic energy against its internal energy once
    # loaded (glstat's total kinetic energy would also count the prescribed motion of
    # the rigid plate, which does not load the bumper)
    # Judged from 2 % strain onward: the first touch of the plate sets off a brief
    # stress wave while the strain energy is still tiny, which inflates the ratio
    # without affecting the force (doubling the ramp time left the stiffness unchanged).
    # The worst ratio and the strain where it occurs are reported over the whole load.
    tm, ie_b, ke_b = read_matsum_part(d / "matsum", 1)
    eps_m = np.interp(tm, t, eps)
    ratio = np.where(ie_b > 0, ke_b / np.maximum(ie_b, 1e-30), np.nan)
    any_load = eps_m >= 0.01
    i_w = int(np.nanargmax(np.where(any_load, ratio, -1))) if any_load.any() else 0
    worst, worst_eps = float(ratio[i_w]), float(eps_m[i_w])
    judged = eps_m >= 0.02
    ke_ratio = float(np.nanmax(ratio[judged])) if judged.any() else math.nan

    # small-strain stiffness: least-squares slope of F against strain for 1-5 % strain
    m = (eps > 0.01) & (eps < 0.05)
    K_fe = float(np.sum(F[m] * eps[m]) / np.sum(eps[m] ** 2)) if m.sum() > 5 else math.nan
    K_lub = 3 * mu0 * A
    K_b05, K_b1 = 3 * mu0 * (1 + S ** 2) * A, 3 * mu0 * (1 + 2 * S ** 2) * A
    print(f"Quasi-static check, case {qs_case}: D {D:g} mm, H {H:g} mm, shape factor S = {S:.2f}, "
          f"mu0 = {mu0:.4f} MPa, friction {p['friction']:g}")
    print(f"  bumper kinetic / internal energy: max {100 * worst:.2f} % at {100 * worst_eps:.1f} % strain; "
          f"max from 2 % strain on {100 * ke_ratio:.2f} %  "
          f"({'quasi-static' if ke_ratio < 0.05 else 'NOT quasi-static: lengthen --qs-ramp-ms'})")
    print(f"  small-strain stiffness (1-5 % strain), N per unit strain, full bumper:")
    print(f"    LS-DYNA            {K_fe:8.0f}")
    print(f"    lubricated bound   {K_lub:8.0f}   (LS-DYNA {100 * (K_fe / K_lub - 1):+.1f} %)")
    print(f"    bonded, k = 0.5    {K_b05:8.0f}   (LS-DYNA {100 * (K_fe / K_b05 - 1):+.1f} %)")
    print(f"    bonded, k = 1      {K_b1:8.0f}   (LS-DYNA {100 * (K_fe / K_b1 - 1):+.1f} %)")
    inside = K_lub <= K_fe <= K_b1
    near = min(abs(K_fe / K_lub - 1), abs(K_fe / K_b1 - 1)) <= 0.15
    print(f"  verdict: {'between the bounds' if inside else ('within 15 % of a bound' if near else 'OUTSIDE the bounds by more than 15 %')}")
    for e in (0.05, 0.10, 0.20, 0.30):
        if eps.max() >= e:
            i = np.argmin(np.abs(eps - e))
            f_lub = A * float(nominal_stress(mu, al, [1 - e], "uniaxial")[0]) * -1
            r_ke = float(np.interp(t[i], tm, ke_b) / max(np.interp(t[i], tm, ie_b), 1e-12))
            print(f"    at {100 * e:4.0f} % strain: LS-DYNA {F[i]:7.0f} N, homogeneous (lubricated) Ogden {f_lub:7.0f} N, "
                  f"ratio {F[i] / f_lub:.2f}, bumper KE/IE {100 * r_ke:.2f} %")

    e_c = np.linspace(0, max(eps.max(), 0.01), 200)
    lub = -A * nominal_stress(mu, al, 1 - e_c, "uniaxial")
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
    Ff = lowpass(t, F)
    keep = t <= 0.97 * t[-1]  # drop the last 3 % of the ramp, where the prescribed motion stops
    for a, lim in ((ax[0], 0.06), (ax[1], None)):
        a.plot(eps[keep] * 100, Ff[keep], "-", lw=2, label=f"LS-DYNA quasi-static ({qs_case}, filtered)")
        a.plot(e_c * 100, lub, "--", label="lubricated: homogeneous Ogden")
        a.plot(e_c * 100, K_b05 * e_c, ":", label="bonded, k = 0.5 (small strain)")
        a.plot(e_c * 100, K_b1 * e_c, ":", label="bonded, k = 1 (small strain)")
        if (HERE / "cases" / dyn_case / "rcforc").exists():
            _, td, epsd, Fd, _ = curve(dyn_case)
            Fdf = lowpass(td, Fd)
            k = int(np.nanargmax(Fdf))
            a.plot(epsd[:k] * 100, Fdf[:k], "-", alpha=0.7, label=f"impact loading branch ({dyn_case}, filtered)")
        a.set_xlabel("nominal compressive strain (%)")
        a.set_ylabel("force, full bumper (N)")
        a.grid(alpha=0.3)
        if lim:
            a.set_xlim(0, 100 * lim)
            a.set_ylim(0, K_b1 * lim * 1.3)
            a.set_title("Small strain: hand-estimate bounds", fontsize=10)
        else:
            a.set_title("Full range", fontsize=10)
    ax[0].legend(fontsize=8)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / f"qs_check_{qs_case}.png", dpi=150)
    (HERE / f"qs_check_{qs_case}.json").write_text(json.dumps(
        {"K_fe": K_fe, "K_lubricated": K_lub, "K_bonded_k05": K_b05, "K_bonded_k1": K_b1,
         "ke_over_ie_max": ke_ratio, "between_bounds": bool(inside)}, indent=2))
    print(f"\nWrote component\\figures\\qs_check_{qs_case}.png and component\\qs_check_{qs_case}.json")


if __name__ == "__main__":
    main()
