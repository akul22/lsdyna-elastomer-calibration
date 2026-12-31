"""Part 2: uncertainty propagation from the material bootstrap.

Reads the uncertainty cases (U01, U02, ...) from component/results.csv, each run
with the Ogden constants of one bootstrap replicate, and reports for peak force,
maximum compression, COR and contact time:
    mean, standard deviation, coefficient of variation
    95 % band as mean +/- 1.96 sd (the headline; with ~20 samples the empirical
    2.5/97.5 percentiles are rough and shown only alongside, as min and max)
    the reference value from the main fit (D02 / baseline) for comparison
Each case counts for every quantity that is still valid in it: peak force and
compression when its run failed after the peak (peak_valid), COR and contact time
only when the impactor separated before any NaN. Dropping failed cases outright
would remove the softest replicates and bias the band.
It also fits how peak force scales with the replicate's small-strain modulus mu0,
which shows what drives the spread. Writes component/uq_summary.json and
component/figures/uq_summary.png.

Usage (repo root, venv active, after extract.py):
    python component\\uq_summary.py
"""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REF = "D02"
QOIS = [("peak_force_filt_N", "peak force (N)"), ("max_compression_mm", "max compression (mm)"),
        ("COR", "COR"), ("contact_ms", "contact time (ms)")]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return math.nan


def main():
    rows = {r["case_id"]: r for r in csv.DictReader(open(HERE / "results.csv", newline=""))}
    ucases = sorted(c for c in rows if c.startswith("U") and c[1:].isdigit())
    if not ucases:
        raise SystemExit("No U cases in results.csv. Build with build_deck.py --uq N, run, then extract.")
    clean = lambda c: rows[c].get("separated") == "True" and rows[c].get("nan_before_separation") != "True"
    peak_ok = lambda c: clean(c) or rows[c].get("peak_valid") == "True"
    valid = {"peak_force_filt_N": [c for c in ucases if peak_ok(c)],
             "max_compression_mm": [c for c in ucases if peak_ok(c)],
             "COR": [c for c in ucases if clean(c)], "contact_ms": [c for c in ucases if clean(c)]}
    good = valid["peak_force_filt_N"]
    unused = [c for c in ucases if not peak_ok(c)]
    failed_late = [c for c in ucases if peak_ok(c) and not clean(c)]
    mu0 = {c: json.loads((HERE / "cases" / c / "case.json").read_text())["hand_estimates"]["mu0_MPa"] for c in ucases}
    ref = rows.get(REF)

    print(f"Uncertainty propagation over {len(ucases)} bootstrap cases")
    if failed_late:
        print(f"  failed after the peak (peak force and compression used, rebound not): {', '.join(failed_late)}")
        print(f"    their mu0: {', '.join(f'{mu0[c]:.3f}' for c in failed_late)} MPa; "
              f"all cases: {min(mu0.values()):.3f} to {max(mu0.values()):.3f} MPa")
    if unused:
        print(f"  failed before the peak (not used): {', '.join(unused)}")
    print(f"{'quantity':<22}{'n':>4}{'mean':>9}{'sd':>8}{'CV':>7}{'95% band (mean +/- 1.96 sd)':>32}{'min':>9}{'max':>9}"
          f"{'main fit':>10}")
    out = {"n_cases": len(ucases), "failed_after_peak": failed_late, "unused": unused,
           "reference_case": REF, "quantities": {}}
    for key, label in QOIS:
        cs = valid[key]
        v = np.array([num(rows[c][key]) for c in cs])
        v = v[~np.isnan(v)]
        if v.size < 3:
            print(f"{label:<22}{v.size:>4}  too few valid cases")
            continue
        m, sd = float(v.mean()), float(v.std(ddof=1))
        lo, hi = m - 1.96 * sd, m + 1.96 * sd
        r0 = num(ref[key]) if ref else math.nan
        out["quantities"][key] = {"n": int(v.size), "mean": m, "sd": sd, "cv_pct": 100 * sd / m, "band95": [lo, hi],
                                  "band95_pct": 100 * 1.96 * sd / m, "min": float(v.min()),
                                  "max": float(v.max()), "main_fit": r0}
        print(f"{label:<22}{v.size:>4}{m:>9.3f}{sd:>8.3f}{100 * sd / m:>6.1f}%{lo:>14.3f} to {hi:<9.3f}(+/-{100 * 1.96 * sd / m:4.1f}%)"
              f"{v.min():>9.3f}{v.max():>9.3f}{r0:>10.3f}")
    if failed_late:
        print("  Note: COR and contact time come only from cases that separated cleanly, which excludes the softest "
              "replicates; treat their bands as lower bounds on the spread.")

    F = np.array([num(rows[c]["peak_force_filt_N"]) for c in good])
    G = np.array([mu0[c] for c in good])
    b, a = np.polyfit(np.log(G), np.log(F), 1)
    out["peak_force_vs_mu0_exponent"] = float(b)
    print(f"\nPeak force scales as mu0^{b:.2f} across the replicates (a linear spring of fixed energy "
          f"would give 0.5): the modulus spread drives the force spread.")
    (HERE / "uq_summary.json").write_text(json.dumps(out, indent=2))

    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    ax[0].hist(F, bins=8, color="tab:blue", alpha=0.7)
    q = out["quantities"]["peak_force_filt_N"]
    for x in q["band95"]:
        ax[0].axvline(x, color="k", ls="--", lw=1)
    if ref:
        ax[0].axvline(num(ref["peak_force_filt_N"]), color="tab:red", lw=2, label=f"main fit ({REF})")
        ax[0].legend(fontsize=8)
    ax[0].set(xlabel="peak force (N)", ylabel="cases", title="Peak force, 95 % band dashed")
    g = np.linspace(G.min(), G.max(), 50)
    ax[1].plot(G, F, "o")
    ax[1].plot(g, np.exp(a) * g ** b, "-", label=f"F ~ mu0^{b:.2f}")
    ax[1].set(xlabel="replicate mu0 (MPa)", ylabel="peak force (N)", title="What drives the spread")
    ax[1].legend(fontsize=8)
    cc = valid["COR"]
    ax[2].plot([mu0[c] for c in cc], [num(rows[c]["COR"]) for c in cc], "o")
    ax[2].set(xlabel="replicate mu0 (MPa)", ylabel="COR", title="Rebound")
    for a_ in ax:
        a_.grid(alpha=0.3)
    fig.suptitle(f"Material-data uncertainty, 2 m/s, 15 mm bumper ({len(good)} bootstrap constant sets)", fontsize=11)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "uq_summary.png", dpi=150)
    print("Wrote component\\uq_summary.json and component\\figures\\uq_summary.png")


if __name__ == "__main__":
    main()
