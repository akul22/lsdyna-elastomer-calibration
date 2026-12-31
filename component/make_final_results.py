"""Write component/results_final.csv: only the cases the README reports, grouped
and described, taken from component/results.csv (which is left untouched and
keeps every run, including the debugging history).

A case is listed for re-extraction if it is missing from results.csv or was
extracted before the current extract.py (no 'peak_valid' value).

Usage (repo root, venv active):
    python component\\make_final_results.py
"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

CASES = [  # (group, case_id, description)
    *[("doe", f"D0{i}", d) for i, d in enumerate([
        "1 m/s, H 15 mm, elastic", "2 m/s, H 15 mm, elastic (reference)", "3 m/s, H 15 mm, elastic",
        "1 m/s, H 20 mm, elastic", "2 m/s, H 20 mm, elastic", "3 m/s, H 20 mm, elastic",
        "2 m/s, H 15 mm, stiffness x0.7", "2 m/s, H 15 mm, stiffness x1.4"], 1)],
    *[("rate", f"V0{i}", f"{i} m/s, H 15 mm, fast Prony spectrum") for i in (1, 2, 3)],
    ("sensitivity", "fric03_v2s2", "reference with friction 0.3"),
    ("sensitivity", "fric10_v2s2", "reference with friction 1.0"),
    ("sensitivity", "pr0495", "reference with Poisson's ratio 0.495"),
    ("mesh", "mesh075", "reference with 0.75 mm mesh"),
    ("mesh", "mesh05", "reference with 0.5 mm mesh"),
    *[("uq", f"U{i:02d}", "reference with bootstrap constants") for i in range(1, 21)],
]
KEEP = ["peak_force_filt_N", "peak_force_raw_N", "t_peak_ms", "contact_ms", "max_compression_mm",
        "max_strain_pct", "rebound_m_s", "COR", "separated", "nan_found", "nan_before_separation",
        "peak_valid", "t_separation_ms", "t_first_nan_ms", "energy_drift_pct", "hourglass_pct_of_IE",
        "sliding_pct_of_IE", "speed_m_s", "height_mm", "stiffness_scale", "prony", "friction", "pr",
        "mesh_mm", "elements"]


def main():
    rows = {r["case_id"]: r for r in csv.DictReader(open(HERE / "results.csv", newline=""))}
    missing = [c for _, c, _ in CASES if c not in rows]
    stale = [c for _, c, _ in CASES if c in rows and rows[c].get("peak_valid", "") == ""]
    if missing or stale:
        todo = missing + stale
        print("These cases need (re-)extracting with the current extract.py first:")
        print("    python component\\extract.py " + " ".join(todo))
        sys.exit(1)
    out = HERE / "results_final.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["group", "case_id", "description"] + KEEP)
        for g, c, d in CASES:
            w.writerow([g, c, d] + [rows[c].get(k, "") for k in KEEP])
    print(f"Wrote {out.relative_to(HERE.parent)}: {len(CASES)} cases "
          f"({', '.join(f'{g} {sum(1 for x in CASES if x[0] == g)}' for g in dict.fromkeys(x[0] for x in CASES))}). "
          f"results.csv is unchanged.")


if __name__ == "__main__":
    main()
