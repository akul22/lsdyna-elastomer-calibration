"""Part 2, cross-solver check: write the Abaqus/Explicit input for the baseline
bumper impact (D02: 2 m/s, D 30 x H 15 mm, friction 0.6, elastic Ogden N = 2).

The geometry comes from the same mesh function as the LS-DYNA deck
(component/build_deck.bumper_mesh), so both solvers see the same nodes and
elements. Differences from the LS-DYNA model are deliberate and listed here:
  material  *HYPERELASTIC, OGDEN, N=2 takes the fitted mu_i, alpha_i directly
            (Abaqus convention, no conversion), D1 = 2 / K0 with K0 from PR
  elements  C3D8R with enhanced hourglass control (default), or C3D8 with --c3d8
  impactor  R3D4 rigid elements (no thickness offset) on a reference point
            carrying a quarter of the mass; z motion only
  contact   general contact, penalty friction
  force     the impactor force is m * acceleration of the reference point (the
            only load on it is contact), with the base reaction as a check

Units: mm, tonne, s, N, MPa, mJ. Quarter model: forces x 4 for the full bumper.

Usage (repo root, venv active):
    python abaqus\\build_inp.py
    python abaqus\\build_inp.py --c3d8 --job abq_baseline_c3d8
Then, in abaqus\\ (plain Command Prompt):
    abaqus job=abq_baseline cpus=4 mp_mode=threads double=both interactive
"""
import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "component"))
from build_deck import bumper_mesh, plate_mesh, PLATE_ID0  # noqa: E402

RP = 999999
RHO = 1.1e-9


def chunks(ids, n=16):
    return [", ".join(str(i) for i in ids[k:k + n]) for k in range(0, len(ids), n)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--job", default="abq_baseline")
    ap.add_argument("--model", default="Ogden N=2")
    ap.add_argument("--speed", type=float, default=2.0, help="m/s")
    ap.add_argument("--diameter", type=float, default=30.0)
    ap.add_argument("--height", type=float, default=15.0)
    ap.add_argument("--mesh", type=float, default=1.0)
    ap.add_argument("--friction", type=float, default=0.6)
    ap.add_argument("--pr", type=float, default=0.499)
    ap.add_argument("--mass", type=float, default=1.0, help="kg, full impactor")
    ap.add_argument("--gap", type=float, default=0.1, help="mm")
    ap.add_argument("--t-end", type=float, default=25.0, help="ms")
    ap.add_argument("--c3d8", action="store_true", help="fully integrated C3D8 instead of C3D8R")
    a = ap.parse_args()

    fit = json.loads((ROOT / "calibration" / "fit_hyperelastic_uniaxial-shear.json").read_text())
    q = fit["models"][a.model]["params"]
    n = sum(1 for k in q if k.startswith("mu"))
    mu = [q[f"mu{i}"] for i in range(1, n + 1)]
    al = [q[f"alpha{i}"] for i in range(1, n + 1)]
    mu0 = sum(mu)
    K0 = 2 * mu0 * (1 + a.pr) / (3 * (1 - 2 * a.pr))
    D1 = 2.0 / K0

    D, H = a.diameter, a.height
    nodes, elems = bumper_mesh(D, H, a.mesh, "v2")
    L = 0.75 * D
    pnodes, shells = plate_mesh(L, H + a.gap, 1.0)  # rigid R3D4: no thickness offset
    tol = 1e-6
    base = [nid for nid, x, y, z in nodes if abs(z) < tol]
    x0 = [nid for nid, x, y, z in nodes if abs(x) < tol]
    y0 = [nid for nid, x, y, z in nodes if abs(y) < tol]
    m_q = a.mass / 4 * 1e-3  # tonne
    etype = "C3D8" if a.c3d8 else "C3D8R"

    L_ = ["*Heading",
          f"Elastomer bumper impact, Abaqus/Explicit cross-check of LS-DYNA D02 ({a.model}, {etype}, quarter model)",
          "*Preprint, echo=NO, model=NO, history=NO, contact=NO",
          "*Node"]
    L_ += [f"{nid}, {x:.6f}, {y:.6f}, {z:.6f}" for nid, x, y, z in nodes + pnodes]
    L_ += [f"{RP}, 0.0, 0.0, {H + a.gap:.6f}"]
    L_ += [f"*Element, type={etype}, elset=BUMPER"]
    L_ += [f"{i + 1}, " + ", ".join(str(v) for v in e) for i, e in enumerate(elems)]
    # plate node order reversed so the R3D4 normal points down (-z), towards the bumper
    L_ += ["*Element, type=R3D4, elset=PLATE"]
    L_ += [f"{PLATE_ID0 + i + 1}, {s[0]}, {s[3]}, {s[2]}, {s[1]}" for i, s in enumerate(shells)]
    L_ += ["*Element, type=MASS, elset=RPMASS", f"{RP}, {RP}"]
    for name, ids in (("BASE", base), ("XSYM", x0), ("YSYM", y0), ("RP", [RP])):
        L_ += [f"*Nset, nset={name}"] + chunks(ids)
    L_ += ["*Section Controls, name=EC-1, hourglass=ENHANCED",
           "*Solid Section, elset=BUMPER, material=RUBBER" + ("" if a.c3d8 else ", controls=EC-1"),
           "*Mass, elset=RPMASS", f"{m_q:.6e}",
           f"*Rigid Body, ref node={RP}, elset=PLATE",
           "*Material, name=RUBBER",
           "*Density", f"{RHO:.4e}",
           f"*Hyperelastic, Ogden, N={n}"]
    vals = []
    for m_, a_ in zip(mu, al):
        vals += [m_, a_]
    vals += [D1] + [0.0] * (n - 1)
    L_ += [", ".join(f"{v:.8e}" for v in vals[k:k + 8]) for k in range(0, len(vals), 8)]
    L_ += ["*Surface, type=ELEMENT, name=PLATE_SURF", "PLATE, SPOS",
           "*Surface, type=ELEMENT, name=BUMPER_SURF", "BUMPER,",
           "*Surface Interaction, name=FRIC", "*Friction", f"{a.friction:g}",
           "*Boundary", "BASE, ENCASTRE", "XSYM, 1", "YSYM, 2",
           f"{RP}, 1, 2", f"{RP}, 4, 6",
           "*Initial Conditions, type=VELOCITY", f"{RP}, 3, {-a.speed * 1000.0:.1f}",
           "*Step, nlgeom=YES, name=IMPACT",
           "*Dynamic, Explicit", f", {a.t_end * 1e-3:.6e}",
           "*Contact",
           "*Contact Inclusions", "PLATE_SURF, BUMPER_SURF",
           "*Contact Property Assignment", ", , FRIC",
           "*Output, field, number interval=100",
           "*Node Output", "U, V",
           "*Element Output, elset=BUMPER", "S, LE",
           "*Output, history, time interval=1e-05",
           "*Node Output, nset=RP", "U3, V3, A3",
           "*Node Output, nset=BASE", "RF3",
           "*Energy Output", "ALLIE, ALLKE, ALLAE, ALLFD, ALLVD, ALLSE, ETOTAL",
           "*End Step"]
    out = HERE / f"{a.job}.inp"
    out.write_text("\n".join(L_) + "\n")
    meta = {"job": a.job, "model": a.model, "element": etype, "mu": mu, "alpha": al, "D1": D1, "K0": K0,
            "pr": a.pr, "speed_m_s": a.speed, "height_mm": H, "diameter_mm": D, "gap_mm": a.gap,
            "mass_quarter_tonne": m_q, "friction": a.friction, "solids": len(elems)}
    (HERE / f"{a.job}.json").write_text(json.dumps(meta, indent=2))
    print(f"Wrote abaqus\\{a.job}.inp: {len(elems)} {etype}, {len(shells)} R3D4, {len(nodes) + len(pnodes) + 1} nodes")
    print(f"  {a.model}: mu = {', '.join(f'{m:.5g}' for m in mu)} MPa, alpha = {', '.join(f'{x:.4g}' for x in al)}; "
          f"PR {a.pr} -> K0 = {K0:.1f} MPa, D1 = {D1:.5f} 1/MPa")
    print(f"  impactor {a.mass:g} kg (quarter {m_q * 1e3:g} kg) at {a.speed:g} m/s, friction {a.friction:g}, "
          f"end {a.t_end:g} ms")
    print(f"\nRun it from the abaqus folder in a plain Command Prompt:\n"
          f"    cd abaqus\n    abaqus job={a.job} cpus=4 mp_mode=threads double=both interactive")


if __name__ == "__main__":
    main()
