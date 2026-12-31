"""Part 2: summarize the DOE in component/results.csv.

Prints the speed x height grid (peak force, compression, COR), and the effect of
each factor relative to the reference case D02 (2 m/s, 15 mm, elastic card,
friction 0.6): bumper height, compound stiffness, rate dependence (fast Prony
spectrum), and, if those cases exist, friction and mesh. Writes
component/doe_summary.json and component/figures/doe_summary.png.

Values from runs that failed after the peak keep their peak force and compression
(marked *); their rebound is left out.

Usage (repo root, venv active, after extract.py):
    python component\\doe_summary.py
"""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
REF = "D02"
EFFECTS = [  # (label, case_id) compared with REF
    ("height 15 -> 20 mm", "D05"),
    ("stiffness x0.7", "D07"),
    ("stiffness x1.4", "D08"),
    ("fast Prony spectrum", "V02"),
    ("friction 0.6 -> 0.3", "fric03_v2s2"),
    ("friction 0.6 -> 1.0", "fric10_v2s2"),
    ("mesh 1 -> 0.75 mm", "mesh075"),
]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return math.nan


def truthy(x):
    return str(x).strip().lower() == "true"


def load():
    rows = {r["case_id"]: r for r in csv.DictReader(open(HERE / "results.csv", newline=""))}
    out = {}
    for cid, r in rows.items():
        pv = truthy(r.get("peak_valid", "True")) or not truthy(r.get("nan_found", "False"))
        rebound_ok = truthy(r.get("separated")) and not truthy(r.get("nan_before_separation"))
        out[cid] = {"speed": num(r["speed_m_s"]), "H": num(r["height_mm"]),
                    "scale": num(r["stiffness_scale"]), "prony": r["prony"],
                    "F": num(r["peak_force_filt_N"]) if pv else math.nan,
                    "strain": num(r["max_strain_pct"]) if pv else math.nan,
                    "comp": num(r["max_compression_mm"]) if pv else math.nan,
                    "COR": num(r["COR"]) if rebound_ok else math.nan,
                    "contact": num(r["contact_ms"]) if rebound_ok else math.nan,
                    "partial": truthy(r.get("nan_found")) and pv and not rebound_ok}
    return out


def pct(a, b):
    return 100 * (a / b - 1) if not (math.isnan(a) or math.isnan(b)) else math.nan


def fmt(v, spec, star=False):
    return "    n/a" if math.isnan(v) else (format(v, spec) + ("*" if star else " "))


def main():
    R = load()
    grid = [(s, h, "none") for h in (15, 20) for s in (1, 2, 3)] + [(s, 15, "br_fast") for s in (1, 2, 3)]
    find = lambda s, h, pr: next((c for c, r in R.items() if r["speed"] == s and r["H"] == h
                                  and r["prony"] == pr and r["scale"] == 1 and c[0] in "DV"), None)

    print("Speed x height grid (full bumper; * = run failed after the peak, peak values kept)")
    print(f"{'case':<6}{'card':<9}{'H mm':>5}{'v m/s':>7}{'peak N':>9}{'strain %':>10}{'COR':>8}{'contact ms':>12}")
    for s, h, pr in grid:
        c = find(s, h, pr)
        if not c:
            continue
        r = R[c]
        print(f"{c:<6}{'elastic' if pr == 'none' else 'fast VE':<9}{h:>5g}{s:>7g}{fmt(r['F'], '8.0f', r['partial'])}"
              f"{fmt(r['strain'], '9.1f', r['partial'])}{fmt(r['COR'], '7.3f')}{fmt(r['contact'], '11.1f')}")

    ref = R[REF]
    print(f"\nEffects relative to {REF} (2 m/s, 15 mm, elastic, friction 0.6): "
          f"peak {ref['F']:.0f} N, strain {ref['strain']:.1f} %, COR {ref['COR']:.3f}")
    print(f"{'change':<24}{'case':<14}{'peak force':>11}{'compression':>13}{'COR (abs)':>11}")
    effects = {}
    for label, c in EFFECTS:
        if c not in R:
            continue
        r = R[c]
        e = {"case": c, "peak_force_pct": pct(r["F"], ref["F"]), "compression_pct": pct(r["comp"], ref["comp"]),
             "COR_change": r["COR"] - ref["COR"] if not math.isnan(r["COR"]) else math.nan}
        effects[label] = e
        print(f"{label:<24}{c:<14}{e['peak_force_pct']:>+10.1f}%{e['compression_pct']:>+12.1f}%{e['COR_change']:>+11.3f}")

    rate = {}
    for s in (1, 2, 3):
        d, v = find(s, 15, "none"), find(s, 15, "br_fast")
        if d and v:
            rate[s] = {"peak_force_pct": pct(R[v]["F"], R[d]["F"]), "compression_pct": pct(R[v]["comp"], R[d]["comp"]),
                       "COR_elastic": R[d]["COR"], "COR_fast": R[v]["COR"]}
    if rate:
        print("\nRate bracket (fast spectrum vs elastic card, 15 mm):")
        for s, e in rate.items():
            print(f"  {s:g} m/s: peak {e['peak_force_pct']:+.1f} %, compression {e['compression_pct']:+.1f} %, "
                  f"COR {fmt(e['COR_elastic'], '.3f').strip()} -> {fmt(e['COR_fast'], '.3f').strip()}")

    (HERE / "doe_summary.json").write_text(json.dumps({"reference": REF, "effects": effects, "rate_bracket": rate,
                                                       "cases": R}, indent=2, default=str))

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    series = [("elastic, H 15 mm", 15, "none", "tab:blue"), ("elastic, H 20 mm", 20, "none", "tab:orange"),
              ("fast VE, H 15 mm", 15, "br_fast", "tab:green")]
    for label, h, pr, col in series:
        pts = [(s, R[c]) for s in (1, 2, 3) if (c := find(s, h, pr))]
        for a, key, ylab in ((ax[0, 0], "F", "peak force, full bumper (N)"),
                             (ax[0, 1], "strain", "max compression (% of height)"),
                             (ax[1, 0], "COR", "coefficient of restitution")):
            xs = [s for s, r in pts if not math.isnan(r[key])]
            ys = [r[key] for s, r in pts if not math.isnan(r[key])]
            a.plot(xs, ys, "o-", color=col, label=label)
            for s, r in pts:
                if r["partial"] and key != "COR" and not math.isnan(r[key]):
                    a.plot(s, r[key], "o", mfc="white", mec=col, ms=10)
            a.set_xlabel("impact speed (m/s)")
            a.set_ylabel(ylab)
            a.grid(alpha=0.3)
    ax[0, 0].legend(fontsize=8)
    ax[0, 1].set_title("open markers: run failed after the peak", fontsize=8)
    labels = [k for k in effects]
    vals = [effects[k]["peak_force_pct"] for k in labels]
    ax[1, 1].barh(labels, vals, color=["tab:green" if v >= 0 else "tab:red" for v in vals])
    ax[1, 1].axvline(0, color="k", lw=0.8)
    ax[1, 1].set_xlabel(f"change in peak force vs {REF} (%)")
    ax[1, 1].grid(alpha=0.3, axis="x")
    fig.suptitle("Elastomer bumper impact DOE (1 kg rigid impactor, 30 mm bumper)", fontsize=11)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "doe_summary.png", dpi=150)
    print("\nWrote component\\doe_summary.json and component\\figures\\doe_summary.png")


if __name__ == "__main__":
    main()
