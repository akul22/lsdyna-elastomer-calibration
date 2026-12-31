"""Part 2, cross-solver check: compare the Abaqus/Explicit baseline with LS-DYNA D02.

Reads abaqus/<job>_history.csv (from extract_abq_odb.py) and abaqus/<job>.json,
derives the full-bumper contact force as 4 m dV3/dt of the impactor (the only
load on it is contact) with the base reaction as a check, filters both at
FILTER_HZ like component/extract.py, and compares peak force, its time,
maximum compression, contact duration and COR with the LS-DYNA case.
Plan criterion: peak force and rebound within about 5 %.

Usage (repo root, venv active):
    python abaqus\\compare_abq.py
    python abaqus\\compare_abq.py abq_baseline D02
"""
import csv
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
sys.path.insert(0, str(ROOT / "component"))
from extract import FILTER_HZ, SYM, read_rbdout, read_rcforc  # noqa: E402


def lowpass(t, x):
    fs = 1.0 / np.median(np.diff(t))
    b, a = butter(4, FILTER_HZ / (fs / 2))
    return filtfilt(b, a, x)


def summarize(t, F, u_down, v_up, gap, v_in):
    """Peak, compression, separation and COR from force (N), downward travel (mm), upward velocity (m/s)."""
    Ff = lowpass(t, F)
    i = int(np.argmax(Ff))
    after = np.where((np.arange(Ff.size) > i) & (Ff < 0.01 * Ff[i]))[0]
    t_sep = t[after[0]] if after.size else math.nan
    on = np.where(Ff > 0.01 * Ff[i])[0]
    v_sep = float(np.interp(t_sep + 2e-4, t, v_up)) if after.size else math.nan
    return {"peak_N": float(Ff[i]), "t_peak_ms": 1e3 * t[i], "compression_mm": float(u_down.max() - gap),
            "contact_ms": 1e3 * (t[on[-1]] - t[on[0]]) if on.size else math.nan,
            "t_sep_ms": 1e3 * t_sep, "COR": v_sep / v_in}, Ff


def main():
    job = sys.argv[1] if len(sys.argv) > 1 else "abq_baseline"
    dyna = sys.argv[2] if len(sys.argv) > 2 else "D02"
    meta = json.loads((HERE / f"{job}.json").read_text())
    rows = list(csv.DictReader(open(HERE / f"{job}_history.csv", newline="")))
    col = lambda k: np.array([float(r[k]) for r in rows])
    t, u3, v3 = col("time"), col("U3"), col("V3")
    m, gap, v_in = meta["mass_quarter_tonne"], meta["gap_mm"], meta["speed_m_s"]
    F_abq = SYM * m * np.gradient(v3, t)          # N, full bumper (upward deceleration of the plate)
    F_base = SYM * col("RF3_base")                # base reaction: the base pushes up (+z) on a compressed bumper
    A, Fa = summarize(t, F_abq, -u3, v3 / 1000.0, gap, v_in)

    ie, ke0 = col("ALLIE"), col("ALLKE")[0]
    ae = col("ALLAE") if "ALLAE" in rows[0] else np.zeros_like(ie)
    et = col("ETOTAL") if "ETOTAL" in rows[0] else np.full_like(ie, np.nan)
    upto = t <= (A["t_sep_ms"] * 1e-3 if not math.isnan(A["t_sep_ms"]) else t[-1])
    allae_pct = 100 * np.nanmax(ae[upto]) / np.nanmax(ie[upto])
    drift_pct = 100 * np.nanmax(np.abs(et[upto] - et[0])) / ke0

    d = ROOT / "component" / "cases" / dyna
    p = json.loads((d / "case.json").read_text())["params"]
    tf, fz = read_rcforc(d / "rcforc")
    tr, uz, vz = read_rbdout(d / "rbdout")
    F_dyna = SYM * np.abs(fz)
    ok_d = np.isfinite(F_dyna)
    tf, F_dyna = tf[ok_d], F_dyna[ok_d]
    L, Fl = summarize(tf, F_dyna, np.interp(tf, tr, -uz), np.interp(tf, tr, vz) / 1000.0, p["gap_mm"], v_in)

    print(f"Cross-solver check: Abaqus/Explicit {job} ({meta['element']}) vs LS-DYNA {dyna}, "
          f"{meta['model']}, {v_in:g} m/s, friction {meta['friction']:g}")
    print(f"{'quantity':<22}{'LS-DYNA':>10}{'Abaqus':>10}{'difference':>12}")
    for k, lab, fmt in (("peak_N", "peak force (N)", "{:10.0f}"), ("t_peak_ms", "time of peak (ms)", "{:10.2f}"),
                        ("compression_mm", "max compression (mm)", "{:10.2f}"), ("contact_ms", "contact time (ms)", "{:10.2f}"),
                        ("COR", "COR", "{:10.3f}")):
        diff = 100 * (A[k] / L[k] - 1)
        print(f"{lab:<22}{fmt.format(L[k])}{fmt.format(A[k])}{diff:>+11.1f}%")
    Fbf = lowpass(t, F_base)
    print(f"  Abaqus base-reaction peak {np.max(Fbf):.0f} N (impactor-force peak {A['peak_N']:.0f} N; "
          f"a small gap is the bumper's own inertia)")
    print(f"  Abaqus artificial strain energy ALLAE {allae_pct:.2f} % of ALLIE (limit 5 %), "
          f"energy drift {drift_pct:.2f} % of initial KE, up to separation")
    ok = abs(A["peak_N"] / L["peak_N"] - 1) <= 0.05 and abs(A["COR"] / L["COR"] - 1) <= 0.05
    print(f"  verdict: {'peak force and rebound within 5 %' if ok else 'outside 5 %: explain the gap'}")

    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    ax[0].plot(1e3 * tf, Fl, lw=2, label=f"LS-DYNA {dyna}")
    ax[0].plot(1e3 * t, Fa, "--", lw=2, label=f"Abaqus {meta['element']}")
    ax[0].set(xlabel="time (ms)", ylabel="contact force, full bumper (N)", title="Contact force (filtered)")
    ax[1].plot(1e3 * tr, -uz - p["gap_mm"], lw=2, label=f"LS-DYNA {dyna}")
    ax[1].plot(1e3 * t, -u3 - gap, "--", lw=2, label="Abaqus")
    ax[1].set(xlabel="time (ms)", ylabel="impactor travel minus gap (mm)", title="Compression")
    ax[2].plot(1e3 * t, SYM * ie, label="ALLIE")
    ax[2].plot(1e3 * t, SYM * col("ALLKE"), label="ALLKE")
    ax[2].plot(1e3 * t, SYM * ae, label="ALLAE")
    ax[2].plot(1e3 * t, SYM * et, label="ETOTAL")
    ax[2].set(xlabel="time (ms)", ylabel="energy, full bumper (mJ)", title="Abaqus energy balance")
    for a_ in ax:
        a_.grid(alpha=0.3)
        a_.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / f"compare_{job}_{dyna}.png", dpi=150)
    (HERE / f"compare_{job}_{dyna}.json").write_text(json.dumps(
        {"lsdyna": L, "abaqus": A, "allae_pct": allae_pct, "energy_drift_pct": drift_pct, "within_5pct": ok},
        indent=2, default=float))
    print(f"\nWrote abaqus\\compare_{job}_{dyna}.png and .json")


if __name__ == "__main__":
    main()
