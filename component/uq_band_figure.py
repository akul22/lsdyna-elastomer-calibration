"""Plan figure: contact force over time with the 95 % material-uncertainty band.

Reads the filtered full-bumper contact force of every uncertainty case (U01-U20)
from its rcforc, puts them on one time grid, and plots the band mean +/- 1.96 sd
(and the min-max envelope) with the reference case D02 and, if present, the
Abaqus/Explicit cross-check. Runs that failed late contribute up to their first
NaN only. Also plots compression over time the same way.

Usage (repo root, venv active):
    python component\\uq_band_figure.py
"""
import csv
import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter, filtfilt

from extract import FILTER_HZ, SYM, read_rbdout, read_rcforc

warnings.filterwarnings("ignore", category=RuntimeWarning)  # all-NaN tails of runs that ended early
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
T = np.arange(0.0, 12e-3, 2e-5)  # common time grid, s


def case_curves(cid):
    d = HERE / "cases" / cid
    gap = json.loads((d / "case.json").read_text())["params"]["gap_mm"]
    tf, fz = read_rcforc(d / "rcforc")
    tr, uz, _ = read_rbdout(d / "rbdout")
    ok = np.isfinite(fz)
    if ok.all():
        n_ok = len(fz)
    else:
        n_ok = int(np.argmax(~ok))
    tf, F = tf[:n_ok], SYM * np.abs(fz[:n_ok])
    b, a = butter(4, FILTER_HZ / (0.5 / np.median(np.diff(tf))))
    Ff = filtfilt(b, a, F)
    okr = np.isfinite(uz)
    comp = -uz[okr] - gap
    t_end = min(tf[-1], tr[okr][-1])
    Fg = np.where(T <= t_end, np.interp(T, tf, Ff), np.nan)
    Cg = np.where(T <= t_end, np.interp(T, tr[okr], comp), np.nan)
    return Fg, Cg


def main():
    ucases = sorted(p.name for p in (HERE / "cases").iterdir() if p.name[0] == "U" and p.name[1:].isdigit()
                    and (p / "rcforc").exists())
    Fs, Cs = zip(*(case_curves(c) for c in ucases))
    Fs, Cs = np.array(Fs), np.array(Cs)
    F_ref, C_ref = case_curves("D02")

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
    for a, Y, ref, lab in ((ax[0], Fs, F_ref, "contact force, full bumper (N)"),
                           (ax[1], Cs, C_ref, "compression (mm)")):
        m, sd = np.nanmean(Y, axis=0), np.nanstd(Y, axis=0, ddof=1)
        a.fill_between(1e3 * T, np.nanmin(Y, axis=0), np.nanmax(Y, axis=0), color="tab:blue", alpha=0.12,
                       label=f"min-max of {len(ucases)} bootstrap cases")
        a.fill_between(1e3 * T, m - 1.96 * sd, m + 1.96 * sd, color="tab:blue", alpha=0.3,
                       label="95 % band (mean +/- 1.96 sd)")
        a.plot(1e3 * T, ref, "k-", lw=2, label="main fit (D02)")
        a.set(xlabel="time (ms)", ylabel=lab)
        a.grid(alpha=0.3)

    abq = ROOT / "abaqus" / "abq_baseline_history.csv"
    if abq.exists():
        meta = json.loads((ROOT / "abaqus" / "abq_baseline.json").read_text())
        rows = list(csv.DictReader(open(abq, newline="")))
        t = np.array([float(r["time"]) for r in rows])
        v = np.array([float(r["V3"]) for r in rows])
        u = np.array([float(r["U3"]) for r in rows])
        F = SYM * meta["mass_quarter_tonne"] * np.gradient(v, t)
        b, a_ = butter(4, FILTER_HZ / (0.5 / np.median(np.diff(t))))
        ax[0].plot(1e3 * t, filtfilt(b, a_, F), "--", color="tab:red", lw=1.5, label="Abaqus/Explicit (main fit)")
        ax[1].plot(1e3 * t, -u - meta["gap_mm"], "--", color="tab:red", lw=1.5, label="Abaqus/Explicit (main fit)")
    ax[0].set_ylim(bottom=0)
    ax[1].set_ylim(bottom=0)
    ax[1].set_xlim(0, 12)
    ax[0].set_xlim(0, 12)
    ax[0].legend(fontsize=8)
    fig.suptitle("1 kg impactor at 2 m/s on a 30 x 15 mm bumper: material-data uncertainty and cross-solver check",
                 fontsize=10)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "uq_band.png", dpi=150)
    print("Wrote component\\figures\\uq_band.png")


if __name__ == "__main__":
    main()
