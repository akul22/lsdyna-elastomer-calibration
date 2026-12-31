"""Part 2: build the LS-DYNA deck for a rigid flat impactor dropped onto a
cylindrical elastomer bumper bonded to a rigid base (quarter-symmetry model).

Model
    bumper   : cylinder D x H, solid elements (ELFORM 2 by default), butterfly
               (O-grid) mesh with a rounded core, so there are no degenerate
               elements on the axis and no slivers along the 45 degree diagonal
    base     : bottom nodes fixed in x, y, z (bonded to a rigid base)
    symmetry : nodes on x = 0 fixed in x, nodes on y = 0 fixed in y
    impactor : rigid square shell plate (*MAT_RIGID), a quarter of the mass,
               moves in z only, given an initial velocity with
               *INITIAL_VELOCITY_RIGID_BODY
    contact  : *CONTACT_AUTOMATIC_SURFACE_TO_SURFACE_ID, bumper (slave) /
               impactor (master), friction FS = FD = friction, viscous contact
               damping VDC (% of critical, default 10) and segment-based contact
               SOFT = 2 (default), which stopped the penalty chattering and the
               NaN failures between the nearly incompressible rubber and the
               rigid plate (SOFT = 1 failed at friction >= 0.6)
Units: mm, tonne, s, N, MPa, mJ. Forces and energies in the output are for the
QUARTER model: multiply by 4 for the full bumper.

Parameters come from the command line, or from one row of component/doe_cases.csv
with --case <case_id> (empty cells keep the defaults below).

Usage (repo root, venv active):
    python component\\build_deck.py                       # baseline, 2 m/s
    python component\\build_deck.py --speed 3 --mesh 0.75
    python component\\build_deck.py --case D03            # one row from doe_cases.csv
    python component\\build_deck.py --case all            # every row in doe_cases.csv
    python component\\build_deck.py --uq 20               # uncertainty cases U01-U20 from the bootstrap
    python component\\build_deck.py --case-id qs --qs-strain 0.3   # slow compression to 30 % strain
Output: component/cases/<case_id>/main.k, mat_elastomer.k and case.json
"""
import argparse
import csv
import json
import math
import random
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "single_element"))
from build_single_element import card, mat_card  # noqa: E402

DEFAULTS = {"case_id": "baseline", "speed_m_s": 2.0, "diameter_mm": 30.0, "height_mm": 15.0,
            "mass_kg": 1.0, "mesh_mm": 1.0, "friction": 0.6, "pr": 0.499,
            "stiffness_scale": 1.0, "prony": "none", "elform": 2, "t_end_ms": 25.0,
            "gap_mm": 0.1, "model": "Ogden N=2", "vdc": 10.0, "soft": 2, "plate_mesh_mm": 1.0,
            "mesh_style": "v2", "bootstrap_rep": -1, "qs_strain": 0.0, "qs_ramp_ms": 60.0}
PLATE_T = 1.0         # impactor shell thickness, mm
PLATE_ID0 = 900000    # node and element IDs of the impactor start above this
RHO_RUBBER = 1.1e-9   # tonne/mm^3


# ---------------------------------------------------------------- mesh
def quarter_disk(R, h, style="v1"):
    """v1: square core (core 0.5, elements along the arc set by the core size).
    v2 (default): rounded core (core 0.55, bulge 0.5), elements along the arc set by
    its length; worst aspect ratio 1.64 instead of 2.68. With SOFT = 2 contact, v2 is
    the only combination that ran friction 0.6 cleanly (no NaN, 0.26 % energy drift)."""
    if style == "v1":
        return _quarter_disk(R, h, core=0.5, bulge=0.0, arc_n=False)
    return _quarter_disk(R, h, core=0.55, bulge=0.5, arc_n=True)


def _quarter_disk(R, h, core=0.55, bulge=0.5, arc_n=True):
    """Butterfly mesh of the quarter disk x, y >= 0, r <= R. Returns (xy, quads).

    The core block's edges are bowed outward (bulge = 0: square core; 1: strongly
    rounded) so the outer patches are not pinched along the 45 degree diagonal, and
    the number of elements along each arc segment follows from its length, so edge
    elements stay close to h wide. At h = 1 mm on a 15 mm radius this gives a worst
    aspect ratio of 1.64 (2.68 with the earlier square core).
    """
    a = core * R
    n = max(2, math.ceil((R * math.pi / 4 if arc_n else a) / h))  # elements along each 45 degree arc
    m = max(2, math.ceil((R - a) / h))           # elements across the outer ring
    ids = {}

    def nid(x, y):
        key = (round(x, 6), round(y, 6))
        if key not in ids:
            ids[key] = len(ids)
        return ids[key]

    def inner(s, t):  # unit square (s, t) -> bowed core block
        rho = max(s, t)
        if rho == 0:
            return 0.0, 0.0
        th = math.atan2(t, s)
        r_square = rho * a / max(abs(math.cos(th)), abs(math.sin(th)))
        r_round = rho * a * (1 + math.sqrt(2)) / 2
        w = bulge * rho
        r = (1 - w) * r_square + w * r_round
        return r * math.cos(th), r * math.sin(th)

    quads = []
    A = [[nid(*inner(i / n, j / n)) for j in range(n + 1)] for i in range(n + 1)]
    quads += [(A[i][j], A[i + 1][j], A[i + 1][j + 1], A[i][j + 1]) for i in range(n) for j in range(n)]

    def ring(p_in, theta):  # nodes from a core-boundary point out to the arc
        x0, y0 = p_in
        x1, y1 = R * math.cos(theta), R * math.sin(theta)
        return [nid(x0 + (x1 - x0) * k / m, y0 + (y1 - y0) * k / m) for k in range(m + 1)]

    B = [ring(inner(1.0, j / n), (math.pi / 4) * j / n) for j in range(n + 1)]                 # 0 to 45 deg
    C = [ring(inner(i / n, 1.0), math.pi / 2 - (math.pi / 4) * i / n) for i in range(n + 1)]  # 90 to 45 deg
    for P in (B, C):
        quads += [(P[j][k], P[j][k + 1], P[j + 1][k + 1], P[j + 1][k]) for j in range(n) for k in range(m)]

    xy = np.zeros((len(ids), 2))
    for (x, y), i in ids.items():
        xy[i] = (x, y)
    fixed = []
    for q in quads:  # orient every quad counter-clockwise seen from +z
        p = xy[list(q)]
        area = 0.5 * sum(p[i, 0] * p[(i + 1) % 4, 1] - p[(i + 1) % 4, 0] * p[i, 1] for i in range(4))
        fixed.append(q if area > 0 else q[::-1])
    return xy, fixed


def bumper_mesh(D, H, h, style="v1"):
    xy, quads = quarter_disk(D / 2, h, style)
    nz = max(2, math.ceil(H / h))
    zs = np.linspace(0.0, H, nz + 1)
    n2 = len(xy)
    nodes = [(l * n2 + i + 1, x, y, z) for l, z in enumerate(zs) for i, (x, y) in enumerate(xy)]
    elems = []
    for l in range(nz):
        for q in quads:
            bot = [l * n2 + i + 1 for i in q]
            top = [(l + 1) * n2 + i + 1 for i in q]
            elems.append(bot + top)
    return nodes, elems


def plate_mesh(L, z, h=2.0):
    k = max(2, math.ceil(L / h))
    g = np.linspace(0.0, L, k + 1)
    nid = lambda i, j: PLATE_ID0 + i * (k + 1) + j + 1
    nodes = [(nid(i, j), g[i], g[j], z) for i in range(k + 1) for j in range(k + 1)]
    shells = [(nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)) for i in range(k) for j in range(k)]
    return nodes, shells


# ---------------------------------------------------------------- material
def material(p):
    if p["bootstrap_rep"] >= 0:  # constants from one bootstrap replicate (uncertainty runs)
        rows = csv.DictReader(open(ROOT / "calibration" / "bootstrap_replicates.csv", newline=""))
        row = next((r for r in rows if r["model"] == p["model"] and int(r["rep"]) == p["bootstrap_rep"]), None)
        if row is None:
            sys.exit(f"bootstrap replicate {p['bootstrap_rep']} for {p['model']} not found")
        q = {k: float(v) for k, v in row.items() if re.fullmatch(r"(mu|alpha)\d+", k) and v not in ("", None)}
    else:
        fit = json.loads((ROOT / "calibration" / "fit_hyperelastic_uniaxial-shear.json").read_text())
        q = fit["models"][p["model"]]["params"]
    n = sum(1 for k in q if k.startswith("mu"))
    mu_abq = [q[f"mu{i}"] * p["stiffness_scale"] for i in range(1, n + 1)]
    alpha = [q[f"alpha{i}"] for i in range(1, n + 1)]
    mu_dyna = [2 * m / a for m, a in zip(mu_abq, alpha)]
    prony = None
    if p["prony"] != "none":  # VFLAG = 0 (verified); GI in MPa scaled to this card's mu0
        v = json.loads((ROOT / "calibration" / "prony_cards.json").read_text())["variants"][p["prony"]]
        prony = [(r * sum(mu_abq), b) for r, b in zip(v["ratio_G_over_Ginf"], v["beta_per_s"])]
    return mat_card(mu_dyna, alpha, RHO_RUBBER, p["pr"], prony=prony, vflag=0), sum(mu_abq)


# ---------------------------------------------------------------- deck
def deck(p):
    D, H, h = p["diameter_mm"], p["height_mm"], p["mesh_mm"]
    nodes, elems = bumper_mesh(D, H, h, p["mesh_style"])
    L = 0.75 * D  # plate half-width: covers the bulging bumper
    z_plate = H + p["gap_mm"] + PLATE_T / 2  # automatic contact offsets shells by t/2
    pnodes, shells = plate_mesh(L, z_plate, p["plate_mesh_mm"])
    m_quarter = p["mass_kg"] / 4 * 1e-3  # tonne
    rho_plate = m_quarter / (L * L * PLATE_T)
    t_end = p["t_end_ms"] * 1e-3
    qs = p["qs_strain"] > 0  # quasi-static compression instead of an impact
    if qs:
        t_end = p["qs_ramp_ms"] * 1e-3
    tol = 1e-6
    base = [n for n, x, y, z in nodes if abs(z) < tol]
    x0 = [n for n, x, y, z in nodes if abs(x) < tol]
    y0 = [n for n, x, y, z in nodes if abs(y) < tol]

    def node_set(sid, title, ids):
        out = ["*SET_NODE_LIST_TITLE", title, card(sid)]
        out += [card(*ids[i:i + 8]) for i in range(0, len(ids), 8)]
        return out

    dt_hist = 1e-5
    L_ = ["*KEYWORD", "*TITLE",
          f"Elastomer bumper impact, case {p['case_id']} (quarter model)",
          "*INCLUDE", "mat_elastomer.k",
          "*CONTROL_TERMINATION", card(t_end),
          "*CONTROL_ENERGY", "$     HGEN      RWEN    SLNTEN     RYLEN", card(2, 2, 2, 2)]
    for kw in ("GLSTAT", "MATSUM", "RCFORC", "RBDOUT", "SPCFORC", "SLEOUT"):
        L_ += [f"*DATABASE_{kw}", card(dt_hist, 3)]
    L_ += ["*DATABASE_BINARY_D3PLOT", card(t_end / 40 if qs else 2.5e-4),
           "*MAT_RIGID",
           "$      MID        RO         E        PR",
           card(2, rho_plate, 210000.0, 0.3),
           "$      CMO      CON1      CON2",
           card(1.0, 4.0, 7.0),  # z translation only
           "",
           "*SECTION_SOLID", "$    SECID    ELFORM", card(1, p["elform"]),
           "*SECTION_SHELL", "$    SECID    ELFORM", card(2, 2),
           card(PLATE_T, PLATE_T, PLATE_T, PLATE_T),
           "*PART", "bumper", "$      PID     SECID       MID     EOSID      HGID",
           card(1, 1, 1, 0, 1 if p["elform"] == 1 else 0),
           "*PART", "impactor", card(2, 2, 2)]
    if p["elform"] == 1:  # reduced integration needs hourglass control in rubber
        L_ += ["*HOURGLASS", "$     HGID       IHQ        QM", card(1, 6, 1.0)]
    L_ += ["*NODE"]
    L_ += [f"{n:>8d}{x:>16.6f}{y:>16.6f}{z:>16.6f}" for n, x, y, z in nodes + pnodes]
    L_ += ["*ELEMENT_SOLID"]
    L_ += ["".join(f"{v:>8d}" for v in (i + 1, 1, *e)) for i, e in enumerate(elems)]
    L_ += ["*ELEMENT_SHELL"]
    L_ += ["".join(f"{v:>8d}" for v in (PLATE_ID0 + i + 1, 2, *s)) for i, s in enumerate(shells)]
    L_ += node_set(1, "bumper_base", base) + node_set(2, "sym_x0", x0) + node_set(3, "sym_y0", y0)
    L_ += ["*BOUNDARY_SPC_SET", "$     NSID       CID      DOFX      DOFY      DOFZ",
           card(1, 0, 1, 1, 1), card(2, 0, 1, 0, 0), card(3, 0, 0, 1, 0),
           "*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE_ID",
           f"{1:>10d}impactor_bumper",
           "$     SSID      MSID     SSTYP     MSTYP",
           card(1, 2, 3, 3),
           "$       FS        FD        DC        VC       VDC",
           card(p["friction"], p["friction"], 0.0, 0.0, p["vdc"]),
           "",
           "$     SOFT",  # optional card A
           card(p["soft"]),
           ]
    if qs:  # drive the plate down slowly: gap + strain * H over the ramp, smoothstep in time
        d_max = p["gap_mm"] + p["qs_strain"] * H
        tt = np.linspace(0.0, t_end, 41)
        ss = tt / t_end
        dd = -d_max * (3 * ss ** 2 - 2 * ss ** 3)
        L_ += ["*BOUNDARY_PRESCRIBED_MOTION_RIGID",
               "$      PID       DOF       VAD      LCID",
               card(2, 3, 2, 2),  # z displacement of the impactor from curve 2
               "*DEFINE_CURVE_TITLE", "impactor_displacement_quasi_static", card(2)]
        L_ += [f"{ti:>20.8e}{di:>20.8e}" for ti, di in zip(tt, dd)]
    else:
        L_ += ["*INITIAL_VELOCITY_RIGID_BODY",
               "$      PID        VX        VY        VZ",
               card(2, 0.0, 0.0, -p["speed_m_s"] * 1000.0)]
    L_ += ["*END"]
    return "\n".join(L_) + "\n", len(nodes) + len(pnodes), len(elems), len(shells)


def hand_estimates(p, mu0):
    """Small-strain bounds for a lubricated (lower) and bonded (upper, k = 0.5 to 1) cylinder."""
    D, H = p["diameter_mm"], p["height_mm"]
    A, S = math.pi * D ** 2 / 4, D / (4 * H)
    m = p["mass_kg"] * 1e-3
    v = p["speed_m_s"] * 1000.0
    out = {"shape_factor": S, "mu0_MPa": mu0}
    for name, K in (("lubricated", 3 * mu0 * A), ("bonded_k0.5", 3 * mu0 * (1 + S ** 2) * A),
                    ("bonded_k1", 3 * mu0 * (1 + 2 * S ** 2) * A)):
        out[name] = {"F_per_unit_strain_N": K,
                     "linear_max_compression_mm": math.sqrt(m * v ** 2 * H / K),
                     "linear_contact_time_ms": 1e3 * math.pi * math.sqrt(m * H / K)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", help="case_id row to read from component/doe_cases.csv")
    ap.add_argument("--case-id", dest="case_id", default=None,
                    help="name for a case built from command-line options (folder under cases/)")
    for key, val in DEFAULTS.items():
        if key != "case_id":
            flag = "--" + {"speed_m_s": "speed", "mesh_mm": "mesh", "t_end_ms": "t-end"}.get(key, key.replace("_", "-"))
            ap.add_argument(flag, dest=key, type=type(val), default=None)
    ap.add_argument("--uq", type=int, default=0,
                    help="build this many uncertainty cases U01, U02, ... from randomly chosen stable "
                         "bootstrap replicates, otherwise at the baseline (or command-line) settings")
    ap.add_argument("--uq-seed", type=int, default=7)
    args = ap.parse_args()

    p = dict(DEFAULTS)
    if args.case and args.case != "all":
        rows = list(csv.DictReader(open(HERE / "doe_cases.csv", newline="")))
        row = next((r for r in rows if r["case_id"] == args.case), None)
        if row is None:
            sys.exit(f"case '{args.case}' not in doe_cases.csv")
        for k, v in row.items():
            if k in p and v not in ("", None):
                p[k] = type(DEFAULTS[k])(v) if k != "case_id" else v
    for k in DEFAULTS:
        if getattr(args, k, None) is not None:  # command line overrides the CSV row
            p[k] = getattr(args, k)

    if args.uq:
        rows = [r for r in csv.DictReader(open(ROOT / "calibration" / "bootstrap_replicates.csv", newline=""))
                if r["model"] == p["model"] and r["converged"] == "True" and r["stable"] == "True"]
        picks = random.Random(args.uq_seed).sample(rows, args.uq)
        for i, r in enumerate(picks, 1):
            q = dict(p, case_id=f"U{i:02d}", bootstrap_rep=int(r["rep"]))
            build(q, brief=True)
        ids = " ".join(f"U{i:02d}" for i in range(1, args.uq + 1))
        print(f"\nBuilt {args.uq} uncertainty cases from stable {p['model']} bootstrap replicates "
              f"(seed {args.uq_seed}). Run them with:\n    python component\\run_cases.py {ids}")
        return
    if args.case == "all":
        rows = list(csv.DictReader(open(HERE / "doe_cases.csv", newline="")))
        for row in rows:
            q = dict(DEFAULTS)
            for k, v in row.items():
                if k in q and v not in ("", None):
                    q[k] = type(DEFAULTS[k])(v) if k != "case_id" else v
            build(q, brief=True)
        ids = " ".join(r["case_id"] for r in rows)
        print(f"\nBuilt {len(rows)} cases from doe_cases.csv. Run them with:\n"
              f"    python component\\run_cases.py {ids}")
        return
    build(p)


def build(p, brief=False):
    mat_text, mu0 = material(p)
    text, n_nodes, n_solids, n_shells = deck(p)
    if n_nodes + n_solids + n_shells > 128000:
        print("WARNING: model exceeds the LS-DYNA Student limit of 128K nodes/elements")
    case_dir = HERE / "cases" / p["case_id"]
    case_dir.mkdir(parents=True, exist_ok=True)
    for old in case_dir.glob("binout*"):
        old.unlink()
    (case_dir / "main.k").write_text(text)
    (case_dir / "mat_elastomer.k").write_text(mat_text)
    est = hand_estimates(p, mu0)
    (case_dir / "case.json").write_text(json.dumps({"params": p, "nodes": n_nodes, "solids": n_solids,
                                                     "shells": n_shells, "hand_estimates": est}, indent=2))

    if brief:
        print(f"{p['case_id']:<12} {p['speed_m_s']:g} m/s, H {p['height_mm']:g} mm, stiffness x{p['stiffness_scale']:g}, "
              f"Prony {p['prony']}, friction {p['friction']:g}: {n_solids} solids"
              + (f", bootstrap rep {p['bootstrap_rep']}, mu0 {mu0:.4f} MPa" if p["bootstrap_rep"] >= 0 else ""))
        return
    print(f"Case {p['case_id']}: {p['model']} x {p['stiffness_scale']:g}, PR {p['pr']}, Prony {p['prony']}, "
          f"ELFORM {p['elform']}")
    print(f"  bumper D {p['diameter_mm']:g} x H {p['height_mm']:g} mm, mesh {p['mesh_mm']:g} mm: "
          f"{n_solids} solids, {n_shells} shells, {n_nodes} nodes (quarter model)")
    if p["qs_strain"] > 0:
        print(f"  quasi-static: impactor driven to {100 * p['qs_strain']:g} % strain over {p['qs_ramp_ms']:g} ms "
              f"(smoothstep), friction {p['friction']:g}")
    else:
        print(f"  impactor {p['mass_kg']:g} kg (quarter {p['mass_kg'] / 4:g} kg) at {p['speed_m_s']:g} m/s, "
              f"friction {p['friction']:g}, end time {p['t_end_ms']:g} ms")
    print(f"  contact: VDC {p['vdc']:g} % critical, SOFT {p['soft']}, impactor mesh {p['plate_mesh_mm']:g} mm, "
          f"bumper mesh style {p['mesh_style']}")
    print(f"  hand estimates (full bumper, small strain, linear spring; shape factor S = {est['shape_factor']:.2f}):")
    for name in ("lubricated", "bonded_k0.5", "bonded_k1"):
        e = est[name]
        print(f"    {name:<12} {e['F_per_unit_strain_N']:>7.0f} N per unit strain, max compression "
              f"{e['linear_max_compression_mm']:.1f} mm, contact time {e['linear_contact_time_ms']:.1f} ms")
    print(f"\nWrote {case_dir.relative_to(ROOT)}\\main.k, mat_elastomer.k and case.json")


if __name__ == "__main__":
    main()
