"""Part 2: extract results from bumper-impact cases.

Reads the ASCII output that every case writes (glstat, rcforc, rbdout) in
component/cases/<case_id>/ and reports, for the FULL bumper (quarter-model
forces and energies x 4):
    peak contact force (raw, and low-pass filtered at FILTER_HZ with a zero-phase
    4th-order Butterworth, which removes contact chatter but not the ~10 ms pulse)
    and its time, contact duration
    maximum bumper compression (impactor travel minus the initial gap) and strain
    impactor rebound velocity and coefficient of restitution (COR)
    separation time (force back below 1 % of peak); rebound and energy checks are
    taken at separation, so a NaN later in the run does not spoil them
    energy checks: total-energy drift, peak hourglass and sliding (contact)
    energy as % of peak internal energy, NaN check
Writes one row per case to component/results.csv (rows are replaced, not
duplicated, when a case is re-extracted) and a figure per case.

Usage (repo root, venv active):
    python component\\extract.py                 # every case that has a glstat
    python component\\extract.py baseline mesh075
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
CASES = HERE / "cases"
SYM = 4.0  # quarter model
FILTER_HZ = 1000.0  # low-pass cutoff for the contact force


def read_glstat(path):
    text = path.read_text(errors="ignore").replace("\r", "")
    keys = {"time.": "t", "kinetic energy": "ke", "internal energy": "ie",
            "hourglass energy": "hg", "sliding interface energy": "si", "total energy.": "te"}
    rows = []
    for block in text.split("dt of cycle")[1:]:
        row = {}
        for line in block.split("\n"):
            s = line.strip()
            for k, name in keys.items():
                if s.startswith(k):
                    try:
                        row[name] = float(s.split()[-1])
                    except ValueError:
                        row[name] = math.nan
        if "t" in row:
            rows.append(row)
    return {k: np.array([r.get(k, math.nan) for r in rows]) for k in keys.values()}


def read_rcforc(path, cid=1):
    t, fz = [], []
    for line in path.read_text(errors="ignore").replace("\r", "").split("\n"):
        p = line.split()
        if len(p) > 9 and p[0] == "SURFA" and p[1] == str(cid):
            t.append(float(p[3]))
            try:
                fz.append(float(p[p.index("z") + 1]))
            except ValueError:
                fz.append(math.nan)
    return np.array(t), np.array(fz)


def read_rbdout(path):
    t, uz, vz = [], [], []
    lines = path.read_text(errors="ignore").replace("\r", "").split("\n")
    i = 0
    while i < len(lines):
        if "r i g i d   b o d y   m o t i o n" in lines[i]:
            t.append(float(lines[i].split("time=")[1].split()[0]))
            got_u = got_v = False
            for j in range(i + 1, min(i + 12, len(lines))):  # first (global) block
                s = lines[j].strip()
                if s.startswith("displacements:") and not got_u:
                    uz.append(float(s.split()[3])); got_u = True
                elif s.startswith("velocities:") and not got_v:
                    vz.append(float(s.split()[3])); got_v = True
                if got_u and got_v:
                    break
        i += 1
    n = min(len(t), len(uz), len(vz))
    return np.array(t[:n]), np.array(uz[:n]), np.array(vz[:n])


def extract(case_dir):
    meta = json.loads((case_dir / "case.json").read_text())
    p = meta["params"]
    g = read_glstat(case_dir / "glstat")
    tf, fz = read_rcforc(case_dir / "rcforc")
    tr, uz, vz = read_rbdout(case_dir / "rbdout")
    F = SYM * np.abs(fz)  # full-bumper contact force, N
    F_filt = np.full_like(F, np.nan)
    good = ~np.isnan(F)
    if good.sum() > 20:
        fs = 1.0 / np.median(np.diff(tf[good]))
        b, a = butter(4, FILTER_HZ / (fs / 2))
        F_filt[good] = filtfilt(b, a, F[good])

    nan = bool(np.isnan(g["te"]).any() or np.isnan(F).any())
    ok = ~np.isnan(F)
    i_pk = int(np.nanargmax(F))
    i_pkf = int(np.nanargmax(F_filt)) if good.sum() > 20 else i_pk
    pk = F_filt[i_pkf] if good.sum() > 20 else F[i_pk]
    in_contact = tf[ok][F[ok] > 0.01 * F[i_pk]]
    v_in = p["speed_m_s"]

    # separation: first time after the peak that the filtered force falls below 1 % of peak.
    # Rebound is read there, so a failure later in the run (free vibration after the
    # plate has left) does not spoil it.
    after = np.where((np.arange(F_filt.size) > i_pkf) & (F_filt < 0.01 * pk))[0]
    t_sep = float(tf[after[0]]) if after.size else math.nan
    good_r = ~np.isnan(vz)
    v_sep = float(np.interp(t_sep + 2e-4, tr[good_r], vz[good_r]) / 1000.0) if after.size else math.nan
    nan_t = [t for t, x in zip(g["t"], g["te"]) if np.isnan(x)]
    t_nan = float(nan_t[0]) if nan_t else math.nan
    separated = bool(after.size) and v_sep > 0
    nan_before_sep = nan and (not separated or (not math.isnan(t_nan) and t_nan < t_sep + 2e-4))
    pre = g["t"] <= (t_sep if separated else g["t"][-1])
    comp = -np.nanmin(uz) - p["gap_mm"]
    ie_pk = np.nanmax(g["ie"])
    v_end = v_sep
    r = {  # case_id is the folder name, so a renamed case keeps its own label
        "case_id": case_dir.name, "speed_m_s": v_in, "height_mm": p["height_mm"],
        "diameter_mm": p["diameter_mm"], "mesh_mm": p["mesh_mm"], "stiffness_scale": p["stiffness_scale"],
        "prony": p["prony"], "pr": p["pr"], "friction": p["friction"],
        "vdc": p.get("vdc", ""), "soft": p.get("soft", ""), "elements": meta["solids"],
        "peak_force_filt_N": float(pk),
        "t_peak_ms": float(1e3 * tf[i_pkf]),
        "peak_force_raw_N": float(F[i_pk]),
        "contact_ms": float(1e3 * (in_contact[-1] - in_contact[0])) if in_contact.size else math.nan,
        "max_compression_mm": float(comp), "max_strain_pct": float(100 * comp / p["height_mm"]),
        "rebound_m_s": float(v_end), "COR": float(v_end / v_in), "separated": bool(separated),
        "t_separation_ms": float(1e3 * t_sep), "t_first_nan_ms": float(1e3 * t_nan),
        "nan_before_separation": bool(nan_before_sep),
        # peak force and compression stand if the first NaN came well after the peak
        "peak_valid": bool(math.isnan(t_nan) or t_nan > tf[i_pkf] + 5e-4),
        "energy_drift_pct": float(100 * np.nanmax(np.abs(g["te"][pre] / g["te"][0] - 1))),
        "hourglass_pct_of_IE": float(100 * np.nanmax(g["hg"]) / ie_pk),
        "sliding_pct_of_IE": float(100 * np.nanmax(np.abs(g["si"])) / ie_pk),
        "peak_IE_mJ_full": float(SYM * ie_pk),
        "impact_KE_lost_pct": float(100 * (1 - (v_end / v_in) ** 2)),
        "contact_energy_end_pct_of_KE0": float(100 * np.interp(t_sep, g["t"][~np.isnan(g["si"])],
                                                               g["si"][~np.isnan(g["si"])]) / g["ke"][0])
        if separated else math.nan,
        "nan_found": nan,
    }

    fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
    ax[0].plot(1e3 * tf, F, lw=0.8, color="lightsteelblue", label="raw")
    ax[0].plot(1e3 * tf, F_filt, lw=2, color="tab:blue", label=f"filtered {FILTER_HZ:g} Hz")
    ax[0].legend(fontsize=8)
    ax[0].set(xlabel="time (ms)", ylabel="contact force, full bumper (N)", title="Contact force")
    ax[1].plot(1e3 * tr, -uz - p["gap_mm"], lw=1.5, label="compression (mm)")
    ax[1].plot(1e3 * tr, vz / 1000.0, lw=1.5, label="impactor velocity (m/s)")
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set(xlabel="time (ms)", title="Impactor")
    ax[1].legend(fontsize=8)
    for key, lab in (("ke", "kinetic"), ("ie", "internal"), ("hg", "hourglass"), ("si", "contact"), ("te", "total")):
        ax[2].plot(1e3 * g["t"], SYM * g[key], lw=1.5, label=lab)
    ax[2].set(xlabel="time (ms)", ylabel="energy, full bumper (mJ)", title="Energy balance")
    ax[2].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3)
    fig.suptitle(f"Case {p['case_id']}: {v_in:g} m/s, H {p['height_mm']:g} mm, mesh {p['mesh_mm']:g} mm, "
                 f"stiffness x{p['stiffness_scale']:g}, Prony {p['prony']}", fontsize=10)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / f"case_{p['case_id']}.png", dpi=130)
    plt.close(fig)
    return r


def main():
    ids = sys.argv[1:] or sorted(d.name for d in CASES.iterdir() if (d / "glstat").exists())
    results = []
    for cid in ids:
        d = CASES / cid
        if not (d / "glstat").exists():
            print(f"{cid}: no glstat, skipped")
            continue
        r = extract(d)
        results.append(r)
        flags = []
        if r["nan_before_separation"]:
            flags.append(f"NaN BEFORE SEPARATION at {r['t_first_nan_ms']:.1f} ms: rebound not valid; peak force "
                         + ("and compression valid (NaN came after the peak)" if r["peak_valid"] else "NOT valid"))
        elif r["nan_found"]:
            flags.append(f"NaN after separation (at {r['t_first_nan_ms']:.1f} ms), results up to "
                         f"{r['t_separation_ms']:.1f} ms valid")
        if not r["separated"]:
            flags.append("impactor did not separate")
        if r["energy_drift_pct"] > 2:
            flags.append("energy drift > 2%")
        if r["hourglass_pct_of_IE"] > 5:
            flags.append("hourglass > 5% of IE")
        print(f"{cid}: peak force {r['peak_force_filt_N']:.0f} N filtered ({r['peak_force_raw_N']:.0f} N raw) "
              f"at {r['t_peak_ms']:.2f} ms, "
              f"contact {r['contact_ms']:.1f} ms, compression {r['max_compression_mm']:.2f} mm "
              f"({r['max_strain_pct']:.0f}%), rebound {r['rebound_m_s']:.3f} m/s at separation "
              f"({r['t_separation_ms']:.1f} ms), COR {r['COR']:.3f}")
        print(f"    energy drift to separation {r['energy_drift_pct']:.2f}%, hourglass {r['hourglass_pct_of_IE']:.2f}% of IE, "
              f"contact energy {r['sliding_pct_of_IE']:.2f}% of IE; impactor lost {r['impact_KE_lost_pct']:.1f}% "
              f"of its KE, contact energy at end {r['contact_energy_end_pct_of_KE0']:.1f}% of initial KE"
              + (f"   CHECK: {'; '.join(flags)}" if flags else ""))

    out = HERE / "results.csv"
    old = list(csv.DictReader(open(out, newline=""))) if out.exists() else []
    done = {r["case_id"] for r in results}
    rows = [o for o in old if o["case_id"] not in done] + results
    if rows:
        fields = list(results[0].keys()) if results else list(rows[0].keys())
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote component\\results.csv ({len(rows)} cases) and component\\figures\\case_<id>.png")


if __name__ == "__main__":
    main()
