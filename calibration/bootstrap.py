"""Part 1: bootstrap the Ogden fits to get the spread on the constants and on
the predictions, and compare Ogden N = 2 with N = 3.

Each replicate resamples the points of each calibration mode with replacement
(same count per mode), refits from the main fit's constants plus a few jittered
starts, and evaluates every error on the ORIGINAL data, so the held-out mode
stays a prediction. Ogden terms can swap order between fits, so per-term
statistics sort the terms by alpha. The quantities that matter for Part 2 are
mu0 and the predicted stresses, which do not depend on term order.

Outputs, in calibration/:
    bootstrap_replicates.csv   one row per replicate and model (Part 2 samples these)
    bootstrap_summary.json     spreads, prediction bands, paired comparison
    figures/bootstrap.png      biaxial prediction bands and the paired difference

Usage (repo root, venv active):
    python calibration\\bootstrap.py              # 300 replicates
    python calibration\\bootstrap.py --n 50       # quick trial
"""
import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fit_hyperelastic import (DATA, MODES, mode_errors, nominal_stress,  # noqa: E402
                              residuals, stability, unpack_ogden)

MODELS = ("Ogden N=2", "Ogden N=3")
PRED_STRETCH = {"uniaxial": (1.5, 2.0), "biaxial": (1.25, 1.5, 2.0), "shear": (1.5, 2.0)}


def load_data():
    df = pd.read_csv(DATA)
    df = df[df["nominal_stress_MPa"] > 0]
    return {m: (df.loc[df["mode"] == m, "stretch"].to_numpy(),
                df.loc[df["mode"] == m, "nominal_stress_MPa"].to_numpy()) for m in MODES}


def resample(data, modes, rng):
    out = dict(data)
    for m in modes:
        lam, P = data[m]
        idx = rng.integers(0, len(P), len(P))
        out[m] = (lam[idx], P[idx])
    return out


def refit(x_base, data, modes, weighting, rng, n_jitter):
    n = len(x_base) // 2
    lb = np.array([-50.0] * n + [-20.0] * n)
    ub = np.array([50.0] * n + [20.0] * n)
    starts = [x_base] + [x_base * rng.normal(1.0, 0.2, x_base.size) for _ in range(n_jitter)]
    best = None
    for x0 in starts:
        x0 = np.clip(x0, lb + 1e-9, ub - 1e-9)
        try:
            r = least_squares(residuals, x0, args=(unpack_ogden, data, modes, weighting),
                              bounds=(lb, ub), max_nfev=3000)
        except (ValueError, FloatingPointError):
            continue
        if np.isfinite(r.cost) and (best is None or r.cost < best.cost):
            best = r
    return None if best is None else best.x


def stats(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    mean = float(x.mean())
    return {"mean": mean, "std": float(x.std(ddof=1)),
            "cv_pct": float(100 * x.std(ddof=1) / abs(mean)) if mean else None,
            "p2_5": float(np.percentile(x, 2.5)), "median": float(np.median(x)),
            "p97_5": float(np.percentile(x, 97.5))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=str(HERE / "fit_hyperelastic_uniaxial-shear.json"))
    ap.add_argument("--n", type=int, default=300, help="number of bootstrap replicates")
    ap.add_argument("--jitter", type=int, default=2, help="extra jittered starts per refit")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    fit = json.loads(Path(args.json).read_text())
    calib, weighting = tuple(fit["calibration_modes"]), fit["weighting"]
    lam_cap = fit.get("lam_cap", 2.0)
    data = load_data()
    rng = np.random.default_rng(args.seed)
    base = {}
    for name in MODELS:
        p = fit["models"][name]["params"]
        n = sum(1 for k in p if k.startswith("mu"))
        base[name] = np.array([p[f"mu{i}"] for i in range(1, n + 1)]
                              + [p[f"alpha{i}"] for i in range(1, n + 1)])

    print(f"Bootstrap: {args.n} replicates, calibration modes {', '.join(calib)}, "
          f"weighting {weighting}, errors on original data, Part 2 range stretch <= {lam_cap:g}")
    rows, curves = [], {name: [] for name in MODELS}
    lam_grid = np.linspace(1.0, data["biaxial"][0].max(), 200)
    t0 = time.time()
    for rep in range(args.n):
        data_b = resample(data, calib, rng)
        for name in MODELS:
            x = refit(base[name], data_b, calib, weighting, rng, args.jitter)
            if x is None:
                rows.append({"rep": rep, "model": name, "converged": False})
                continue
            mu, alpha = unpack_ogden(x)
            order = np.argsort(alpha)
            err = mode_errors(mu, alpha, data, lam_cap)
            stab = stability(mu, alpha, n=300)
            row = {"rep": rep, "model": name, "converged": True, "mu0_MPa": float(sum(mu)),
                   "stable": all(v is None for d in stab.values() for v in d.values()),
                   "biaxial_nrmse_capped_pct": err["biaxial"]["nrmse_pct_capped"],
                   "biaxial_rms_capped_pct": err["biaxial"]["rms_pct_capped"]}
            row |= {f"mu{i + 1}": mu[i] for i in range(len(mu))}
            row |= {f"alpha{i + 1}": alpha[i] for i in range(len(alpha))}
            row |= {f"mu_sorted{k + 1}": mu[i] for k, i in enumerate(order)}
            row |= {f"alpha_sorted{k + 1}": alpha[i] for k, i in enumerate(order)}
            for mode, lams in PRED_STRETCH.items():
                for l in lams:
                    row[f"P_{mode}_{l:g}"] = float(nominal_stress(mu, alpha, [l], mode)[0])
            rows.append(row)
            curves[name].append(nominal_stress(mu, alpha, lam_grid, "biaxial"))
        if (rep + 1) % 25 == 0 or rep + 1 == args.n:
            done = rep + 1
            eta = (time.time() - t0) / done * (args.n - done)
            print(f"  {done:>4}/{args.n} replicates   elapsed {time.time() - t0:6.0f} s   "
                  f"remaining ~{eta:5.0f} s", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(HERE / "bootstrap_replicates.csv", index=False)

    # ---- summary
    summary = {"n_replicates": args.n, "calibration_modes": list(calib), "weighting": weighting,
               "lam_cap": lam_cap, "seed": args.seed, "models": {}}
    print(f"\n{'':<12}{'converged':>10}{'stable':>8}{'mu0 MPa (95% CI)':>26}{'mu0 CV':>8}")
    for name in MODELS:
        d = df[(df["model"] == name) & df["converged"]]
        n_terms = int(name.split("=")[1])
        s = {"converged": int(len(d)), "stable_fraction": float(d["stable"].mean()),
             "mu0_MPa": stats(d["mu0_MPa"]),
             "biaxial_nrmse_capped_pct": stats(d["biaxial_nrmse_capped_pct"]),
             "terms_sorted_by_alpha": {f"term{k}": {"mu": stats(d[f"mu_sorted{k}"]),
                                                    "alpha": stats(d[f"alpha_sorted{k}"])}
                                       for k in range(1, n_terms + 1)},
             "predictions_MPa": {c: stats(d[c]) for c in d.columns if c.startswith("P_")}}
        summary["models"][name] = s
        m = s["mu0_MPa"]
        print(f"{name:<12}{len(d):>10}{100 * s['stable_fraction']:>7.0f}%"
              f"{m['mean']:>10.4f} ({m['p2_5']:.4f}-{m['p97_5']:.4f}){m['cv_pct']:>7.1f}%")

    print("\nPredicted nominal stress, 95% band as +/- % of the median:")
    print(f"{'':<12}" + "".join(f"{k[2:]:>16}" for k in summary["models"][MODELS[0]]["predictions_MPa"]))
    for name in MODELS:
        preds = summary["models"][name]["predictions_MPa"]
        cells = "".join(f"{50 * (v['p97_5'] - v['p2_5']) / v['median']:>15.1f}%" for v in preds.values())
        print(f"{name:<12}{cells}")

    print("\nTerms sorted by alpha (median, 95% CI):")
    for name in MODELS:
        for term, v in summary["models"][name]["terms_sorted_by_alpha"].items():
            a, mu = v["alpha"], v["mu"]
            print(f"  {name:<11} {term}: alpha {a['median']:>8.3f} ({a['p2_5']:.3f} to {a['p97_5']:.3f})"
                  f"   mu {mu['median']:>11.4e} ({mu['p2_5']:.3e} to {mu['p97_5']:.3e}) MPa")

    paired = df[df["converged"]].pivot(index="rep", columns="model", values="biaxial_nrmse_capped_pct").dropna()
    diff = paired[MODELS[1]] - paired[MODELS[0]]
    summary["paired_N3_minus_N2_biaxial_nrmse_capped_pct"] = stats(diff) | {
        "fraction_N3_better": float((diff < 0).mean()), "n_pairs": int(len(diff))}
    print(f"\nHeld-out biaxial error, stretch <= {lam_cap:g} (absolute RMS / max stress %), median (95% CI):")
    for name in MODELS:
        e = summary["models"][name]["biaxial_nrmse_capped_pct"]
        print(f"  {name:<11} {e['median']:.1f} ({e['p2_5']:.1f} to {e['p97_5']:.1f})")
    p = summary["paired_N3_minus_N2_biaxial_nrmse_capped_pct"]
    print(f"  N=3 minus N=2, same resample: median {p['median']:+.1f} points "
          f"(95% CI {p['p2_5']:+.1f} to {p['p97_5']:+.1f}); N=3 better in {100 * p['fraction_N3_better']:.0f}% of replicates")

    (HERE / "bootstrap_summary.json").write_text(json.dumps(summary, indent=2))

    # ---- figure
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    lam_b, P_b = data["biaxial"]
    for name, color in zip(MODELS, ("tab:orange", "tab:green")):
        c = np.array(curves[name])
        ax1.fill_between(lam_grid, np.percentile(c, 2.5, axis=0), np.percentile(c, 97.5, axis=0),
                         color=color, alpha=0.25, label=f"{name}, 95% band")
        ax1.plot(lam_grid, np.median(c, axis=0), color=color, lw=1.5)
    ax1.plot(lam_b, P_b, "ko", ms=4, label="Treloar (1944), held out")
    ax1.axvline(lam_cap, color="grey", ls=":", lw=1, label=f"Part 2 range limit ({lam_cap:g})")
    ax1.set_xlabel("stretch")
    ax1.set_ylabel("nominal stress (MPa)")
    ax1.set_title("Equibiaxial prediction from uniaxial + shear fits")
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=8)
    ax2.hist(diff, bins=30, color="grey", edgecolor="white")
    ax2.axvline(0, color="k", lw=1)
    ax2.set_xlabel(f"N=3 minus N=2 held-out biaxial error, stretch <= {lam_cap:g} (% points)")
    ax2.set_ylabel("replicates")
    ax2.set_title("Paired comparison (negative = N=3 better)")
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "bootstrap.png", dpi=150)
    print("\nWrote calibration\\bootstrap_replicates.csv, calibration\\bootstrap_summary.json "
          "and calibration\\figures\\bootstrap.png")


if __name__ == "__main__":
    main()
