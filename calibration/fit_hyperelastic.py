"""Part 1: fit incompressible hyperelastic models to multi-mode test data.

Fits Mooney-Rivlin and Ogden (N = 2, 3) to the calibration modes (default:
uniaxial + pure shear), predicts the held-out mode (default: equibiaxial),
checks Drucker stability along all six homogeneous modes, and writes a JSON
summary and a fit-vs-data figure.

Conventions (Abaqus form, stresses in MPa):
    W_Ogden = sum 2*mu_i/alpha_i^2 * (l1^a_i + l2^a_i + l3^a_i - 3)
    small-strain shear modulus mu0 = sum mu_i
    Mooney-Rivlin W = C10 (I1 - 3) + C01 (I2 - 3) is the Ogden form with
    (mu, alpha) = (2 C10, 2) and (2 C01, -2), so mu0 = 2 (C10 + C01).
Error measure: relative stress error (1 - P_model / P_test), as Abaqus uses.

Usage (repo root, venv active):
    python calibration\\fit_hyperelastic.py                  # uniaxial + shear, biaxial held out
    python calibration\\fit_hyperelastic.py --calib all      # all three modes (for comparison with Abaqus)
    python calibration\\fit_hyperelastic.py --weighting point
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "test_data.csv"
MODES = ("uniaxial", "biaxial", "shear")

# Principal stretches (l1, l2, l3) for each incompressible homogeneous mode
PRINCIPAL = {
    "uniaxial": lambda l: (l, l ** -0.5, l ** -0.5),
    "biaxial": lambda l: (l, l, l ** -2.0),
    "shear": lambda l: (l, 1.0, 1.0 / l),
}
L3_EXPONENT = {"uniaxial": -0.5, "biaxial": -2.0, "shear": -1.0}  # l3 = l ** k


# ---------------------------------------------------------------- model
def nominal_stress(mu, alpha, lam, mode):
    """Nominal (engineering) stress in the loading direction, lateral stress = 0."""
    lam = np.asarray(lam, dtype=float)
    k = L3_EXPONENT[mode]
    P = np.zeros_like(lam)
    for m, a in zip(mu, alpha):
        P += (2.0 * m / a) * (lam ** (a - 1.0) - lam ** (k * a - 1.0))
    return P


def unpack_mr(p):
    return [2.0 * p[0], 2.0 * p[1]], [2.0, -2.0]


def unpack_ogden(p):
    n = len(p) // 2
    return list(p[:n]), list(p[n:])


# ---------------------------------------------------------------- fitting
def residuals(p, unpack, data, modes, weighting):
    mu, alpha = unpack(p)
    res = []
    for mode in modes:
        lam, P = data[mode]
        r = 1.0 - nominal_stress(mu, alpha, lam, mode) / P
        if weighting == "mode":  # each mode counts equally, whatever its point count
            r = r / np.sqrt(len(P))
        res.append(r)
    return np.concatenate(res)


def fit_mr(data, modes, weighting):
    r = least_squares(residuals, x0=[0.15, 0.01], args=(unpack_mr, data, modes, weighting))
    return r.x


def fit_ogden(n, data, modes, weighting, n_starts, seed=0):
    """Multi-start nonlinear least squares; Ogden fits have many local minima."""
    rng = np.random.default_rng(seed)
    lb = [-50.0] * n + [-20.0] * n
    ub = [50.0] * n + [20.0] * n
    best = None
    for _ in range(n_starts):
        alpha0 = rng.uniform(-6.0, 8.0, n)
        alpha0[np.abs(alpha0) < 0.5] = 0.5  # keep away from the alpha = 0 singularity
        mu0 = rng.uniform(0.01, 0.5, n) * np.sign(alpha0)  # start with mu_i * alpha_i > 0
        try:
            r = least_squares(residuals, np.concatenate([mu0, alpha0]),
                              args=(unpack_ogden, data, modes, weighting),
                              bounds=(lb, ub), max_nfev=5000)
        except (ValueError, FloatingPointError):
            continue
        if np.isfinite(r.cost) and (best is None or r.cost < best.cost):
            best = r
    if best is None:
        raise RuntimeError(f"Ogden N={n}: no start converged")
    return best.x


# ---------------------------------------------------------------- checks
def mode_errors(mu, alpha, data, lam_cap, lam_small=1.1):
    """Several error measures, because relative error is dominated by the tiny
    stresses at the first few points:
      rms_pct          relative RMS over all points (what the fit minimizes)
      rms_pct_ge_1p1   relative RMS for stretch >= 1.1 (drops the near-zero points)
      nrmse_pct        absolute RMS error / max test stress in that mode
      rms_pct_capped   relative RMS for 1.1 <= stretch <= lam_cap (the range Part 2 uses)
      nrmse_pct_capped absolute RMS / max test stress, stretch <= lam_cap
    """
    rms = lambda r: float(100 * np.sqrt(np.mean(r ** 2))) if r.size else None
    out = {}
    for mode in MODES:
        lam, P = data[mode]
        Pm = nominal_stress(mu, alpha, lam, mode)
        rel = Pm / P - 1.0
        out[mode] = {"rms_pct": rms(rel),
                     "max_abs_pct": float(100 * np.max(np.abs(rel))),
                     "rms_pct_ge_1p1": rms(rel[lam >= lam_small]),
                     "nrmse_pct": float(100 * np.sqrt(np.mean((Pm - P) ** 2)) / P.max()),
                     "rms_pct_capped": rms(rel[(lam >= lam_small) & (lam <= lam_cap)]),
                     "nrmse_pct_capped": float(100 * np.sqrt(np.mean((Pm - P)[lam <= lam_cap] ** 2))
                                               / P[lam <= lam_cap].max())}
    return out


def drucker_ok(mu, alpha, stretches):
    """Drucker: d(sigma):d(eps) > 0 for all isochoric log-strain increments.
    For a separable (Ogden-type) W the tangent is diagonal, h_i = sum 2 mu_k l_i^a_k;
    project it onto the plane d(eps_1) + d(eps_2) + d(eps_3) = 0."""
    h = np.array([sum(2.0 * m * l ** a for m, a in zip(mu, alpha)) for l in stretches])
    B = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]])
    B = B / np.linalg.norm(B, axis=1, keepdims=True)
    return np.linalg.eigvalsh(B @ np.diag(h) @ B.T).min() > 0.0


def stability(mu, alpha, lam_min=0.1, lam_max=10.0, n=2000):
    lams = np.geomspace(lam_min, lam_max, n)
    out = {}
    for mode in MODES:
        ok = np.array([drucker_ok(mu, alpha, PRINCIPAL[mode](l)) for l in lams])
        ten, com = lams[(lams > 1) & ~ok], lams[(lams < 1) & ~ok]
        out[mode] = {"unstable_in_tension_above": float(ten.min()) if ten.size else None,
                     "unstable_in_compression_below": float(com.max()) if com.size else None}
    return out


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--calib", default="uniaxial,shear",
                    help="comma-separated calibration modes, or 'all'")
    ap.add_argument("--weighting", choices=["mode", "point"], default="mode")
    ap.add_argument("--starts", type=int, default=60, help="Ogden multi-start count")
    ap.add_argument("--lam-cap", type=float, default=2.0,
                    help="upper stretch for the 'capped' error; biaxial stretch 2.0 equals "
                         "uniaxial compression to stretch 0.25")
    ap.add_argument("--fit-max-stretch", type=float, default=None,
                    help="fit only on points up to this stretch (errors are still reported "
                         "on all data); default: fit on everything")
    args = ap.parse_args()

    calib = MODES if args.calib == "all" else tuple(m.strip() for m in args.calib.split(","))
    held_out = [m for m in MODES if m not in calib]
    tag = "all" if args.calib == "all" else "-".join(calib)
    if args.fit_max_stretch:
        tag += f"_fitmax{args.fit_max_stretch:g}"

    df = pd.read_csv(DATA)
    df = df[df["nominal_stress_MPa"] > 0]  # zero point has no relative error
    data = {m: (df.loc[df["mode"] == m, "stretch"].to_numpy(),
                df.loc[df["mode"] == m, "nominal_stress_MPa"].to_numpy()) for m in MODES}
    if args.fit_max_stretch:
        fit_data = {m: (lam[lam <= args.fit_max_stretch], P[lam <= args.fit_max_stretch])
                    for m, (lam, P) in data.items()}
        short = [m for m in calib if fit_data[m][0].size < 4]
        if short:
            raise SystemExit(f"Fewer than 4 points at stretch <= {args.fit_max_stretch} in: {short}")
    else:
        fit_data = data

    fits = {}
    p = fit_mr(fit_data, calib, args.weighting)
    fits["Mooney-Rivlin"] = (unpack_mr(p), {"C10": p[0], "C01": p[1]})
    for n in (2, 3):
        p = fit_ogden(n, fit_data, calib, args.weighting, args.starts)
        mu, alpha = unpack_ogden(p)
        params = {f"mu{i+1}": mu[i] for i in range(n)} | {f"alpha{i+1}": alpha[i] for i in range(n)}
        fits[f"Ogden N={n}"] = ((mu, alpha), params)

    # ---- report
    print(f"Calibration modes: {', '.join(calib)}   held out: {', '.join(held_out) or 'none'}"
          f"   weighting: {args.weighting}"
          f"   fit on stretch <= {args.fit_max_stretch if args.fit_max_stretch else 'all'}\n")
    summary = {"calibration_modes": list(calib), "held_out": held_out,
               "weighting": args.weighting, "error_measure": "relative nominal stress",
               "units": "MPa", "lam_cap": args.lam_cap,
               "fit_max_stretch": args.fit_max_stretch, "models": {}}
    for name, ((mu, alpha), params) in fits.items():
        summary["models"][name] = {"params": {k: float(v) for k, v in params.items()},
                                   "mu0_MPa": float(sum(mu)),
                                   "errors": mode_errors(mu, alpha, data, args.lam_cap),
                                   "drucker_stability": stability(mu, alpha)}

    metrics = [("rms_pct", "relative RMS %, all points"),
               ("rms_pct_ge_1p1", "relative RMS %, stretch >= 1.1"),
               ("nrmse_pct", "absolute RMS / max stress %, all points"),
               ("rms_pct_capped", f"relative RMS %, stretch 1.1 to {args.lam_cap:g} (Part 2 range)"),
               ("nrmse_pct_capped", f"absolute RMS / max stress %, stretch <= {args.lam_cap:g} (Part 2 range)")]
    fmt = lambda v: f"{v:>13.1f}" if v is not None else f"{'n/a':>13}"
    for key, label in metrics:
        print(label)
        print(f"  {'model':<15}{'mu0 MPa':>9}" + "".join(f"{m:>14}" for m in MODES))
        for name, s in summary["models"].items():
            e = s["errors"]
            print(f"  {name:<15}{s['mu0_MPa']:>9.4f}"
                  + "".join(fmt(e[m][key]) + ("*" if m in held_out else " ") for m in MODES))
        print()
    print("  (* = held-out mode, i.e. a prediction)\n")

    print("Drucker stability, checked for stretch 0.1 to 10 in all six modes:")
    for name, s in summary["models"].items():
        bad = [f"{m} tension above {v['unstable_in_tension_above']:.2f}"
               for m, v in s["drucker_stability"].items() if v["unstable_in_tension_above"]]
        bad += [f"{m} compression below {v['unstable_in_compression_below']:.2f}"
                for m, v in s["drucker_stability"].items() if v["unstable_in_compression_below"]]
        print(f"  {name:<15}" + ("stable everywhere checked" if not bad else "UNSTABLE: " + "; ".join(bad)))

    out_json = HERE / f"fit_hyperelastic_{tag}.json"
    out_json.write_text(json.dumps(summary, indent=2))

    # ---- figure
    fig_dir = HERE / "figures"
    fig_dir.mkdir(exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    styles = {"Mooney-Rivlin": "--", "Ogden N=2": "-.", "Ogden N=3": "-"}
    for ax, mode in zip(axes, MODES):
        lam, P = data[mode]
        ax.plot(lam, P, "ko", ms=4, label="Treloar (1944)")
        if args.fit_max_stretch:
            ax.axvline(args.fit_max_stretch, color="grey", ls=":", lw=1, label="fit range limit")
        lam_c = np.linspace(1.0, lam.max() * 1.05, 300)
        for name, ((mu, alpha), _) in fits.items():
            ax.plot(lam_c, nominal_stress(mu, alpha, lam_c, mode), styles[name], label=name)
        ax.set_title(f"{mode}" + ("  (held out: prediction)" if mode in held_out else "  (calibration)"))
        ax.set_xlabel("stretch")
        ax.set_ylabel("nominal stress (MPa)")
        ax.grid(alpha=0.3)
    axes[0].legend()
    fig.tight_layout()
    out_png = fig_dir / f"fit_vs_data_{tag}.png"
    fig.savefig(out_png, dpi=150)

    print(f"\nWrote {out_json.relative_to(HERE.parent)} and {out_png.relative_to(HERE.parent)}")


if __name__ == "__main__":
    main()
