"""Extract Treloar's (1944) test data from the Abaqus benchmark input file
rubberfit_ogden_n3.inp and write data/test_data.csv.

Abaqus test data lines are: nominal stress (kgf/cm^2), nominal strain [, ...].
Output columns: mode, stretch, nominal_stress_MPa, plus the raw values for traceability.

Usage (from the repo root, venv active):
    python data\\make_test_data.py C:\\Temp\\treloar\\rubberfit_ogden_n3.inp
"""
import csv
import sys
from pathlib import Path

KGF_CM2_TO_MPA = 0.0980665  # exact: 1 kgf = 9.80665 N, 1 cm^2 = 100 mm^2

BLOCKS = {
    "*UNIAXIAL TEST DATA": "uniaxial",
    "*BIAXIAL TEST DATA": "biaxial",
    "*PLANAR TEST DATA": "shear",  # planar tension = pure shear
}
# Maximum nominal strains stated in the Abaqus benchmark documentation
EXPECTED_MAX_STRAIN = {"uniaxial": 6.64, "biaxial": 3.45, "shear": 4.06}


def parse(inp_path):
    rows, mode = [], None
    for raw in Path(inp_path).read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("**"):  # blank line or comment
            continue
        if line.startswith("*"):  # any keyword line ends the current block
            key = " ".join(line.split(",")[0].upper().split())
            mode = BLOCKS.get(key)
            continue
        if mode:
            fields = line.replace(",", " ").split()
            stress_kgf, strain = float(fields[0]), float(fields[1])
            rows.append({
                "mode": mode,
                "stretch": 1.0 + strain,
                "nominal_stress_MPa": stress_kgf * KGF_CM2_TO_MPA,
                "nominal_strain": strain,
                "nominal_stress_kgf_cm2": stress_kgf,
            })
    return rows


def main():
    inp = sys.argv[1] if len(sys.argv) > 1 else r"C:\Temp\treloar\rubberfit_ogden_n3.inp"
    out = Path(__file__).resolve().parent / "test_data.csv"

    rows = parse(inp)
    if not rows:
        sys.exit(f"No test data found in {inp}. Check the keyword names in the file.")

    with open(out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} points to {out}\n")
    print(f"{'mode':<10}{'points':>8}{'max strain':>12}{'expected':>10}{'max stress MPa':>16}")
    for mode, expected in EXPECTED_MAX_STRAIN.items():
        pts = [r for r in rows if r["mode"] == mode]
        if not pts:
            print(f"{mode:<10}  MISSING: no block found for this mode")
            continue
        max_strain = max(r["nominal_strain"] for r in pts)
        max_stress = max(r["nominal_stress_MPa"] for r in pts)
        flag = "" if abs(max_strain - expected) < 0.05 else "  <-- check"
        print(f"{mode:<10}{len(pts):>8}{max_strain:>12.2f}{expected:>10.2f}{max_stress:>16.3f}{flag}")


if __name__ == "__main__":
    main()
