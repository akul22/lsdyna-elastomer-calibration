"""Part 2 check: do the stretches inside the bumper stay where the card was validated?

For every solid element and every d3plot state, computes the deformation gradient
at the element centre (8-node hex, from the initial and current node positions),
its principal stretches l1 >= l2 >= l3 and volume ratio J, and reports the extremes
with where and when they occur.

Validated range of the Ogden N = 2 card (Part 1):
  tension     : l1 <= 2.0   (held-out equibiaxial data, error stated for stretch <= 2;
                             uniaxial and shear data reach 7.6 and 5.1)
  compression : l3 >= 0.25  (uniaxial compression to l3 is equivalent to equibiaxial
                             tension at l3^-1/2, so l3 = 0.25 matches biaxial stretch 2)
The compression bound is exact for uniaxial-compression states and approximate for
others. The tension bound matters most for biaxial-like states: where l1 > 2, the
script also reports the deformation mode, beta = ln(l2) / ln(l1)
(-0.5 uniaxial tension, 0 pure shear, +1 equibiaxial). Uniaxial and shear states
are covered by Treloar's data up to stretch 7.6 and 5.1, so only beta > 0.5
(biaxial-like) is a real extrapolation. It also reports where |J - 1| peaks: rubber
at PR 0.499 should change volume by about 1-2 %, so larger values mark distorted
elements. Only the impact is checked: states up to separation of the impactor
(from component/results.csv), or up to 0.5 ms before the first NaN for runs that
failed earlier. After separation the undamped elastic bumper rings freely and its
elements degrade, which says nothing about the impact results. Use --all-states
to include them.

Usage (repo root, venv active):
    python component\\check_stretch.py D02 D03 V03
    python component\\check_stretch.py            # every case folder with a d3plot
"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from lasso.dyna import ArrayType as A
from lasso.dyna import D3plot

HERE = Path(__file__).resolve().parent
CASES = HERE / "cases"
L1_MAX, L3_MIN = 2.0, 0.25
SIGNS = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
                  [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], dtype=float) / 8.0  # dN/dxi at centre


def stretches(X0, X):
    """Principal stretches (ne, 3), descending, and J (ne,) at hex centres."""
    J0 = np.einsum("eai,aj->eij", X0, SIGNS)
    Jt = np.einsum("eai,aj->eij", X, SIGNS)
    F = Jt @ np.linalg.inv(J0)
    lam = np.sqrt(np.clip(np.linalg.eigvalsh(np.transpose(F, (0, 2, 1)) @ F), 0, None))[:, ::-1]
    return lam, np.linalg.det(F)


def impact_window(cid):
    """End of the impact in s: separation, or 0.5 ms before the first NaN."""
    f = HERE / "results.csv"
    if not f.exists():
        return math.inf
    row = next((r for r in csv.DictReader(open(f, newline="")) if r["case_id"] == cid), None)
    if row is None:
        return math.inf
    num = lambda x: float(x) if x not in ("", None) else math.nan
    t_sep, t_nan = num(row.get("t_separation_ms")), num(row.get("t_first_nan_ms"))
    if not math.isnan(t_sep) and (math.isnan(t_nan) or t_nan > t_sep):
        return t_sep * 1e-3
    if not math.isnan(t_nan):
        return (t_nan - 0.5) * 1e-3
    return math.inf


def check(case_dir, t_max=math.inf):
    d = D3plot(str(case_dir / "d3plot"))
    X0n = d.arrays[A.node_coordinates]
    U = d.arrays[A.node_displacement]
    t = d.arrays[A.global_timesteps]
    conn = d.arrays[A.element_solid_node_indexes][:, :8]
    # d3plot stores current coordinates; if the array holds displacements instead, add them
    cur = U if np.allclose(U[0], X0n, atol=1e-6) else X0n[None] + U
    X0 = X0n[conn]
    cent = X0.mean(axis=1)
    r_c, z_c = np.hypot(cent[:, 0], cent[:, 1]), cent[:, 2]

    res = {"l1_max": -np.inf, "l3_min": np.inf, "J_max_dev": 0.0, "beta_max_over2": -np.inf,
           "frac_biaxial_over2": 0.0, "frac_J_over5pct": 0.0}
    n_used = 0
    for k in range(len(t)):
        Xk = cur[k][conn]
        if t[k] > t_max or np.isnan(Xk).any():
            continue
        n_used += 1
        lam, J = stretches(X0, Xk)
        i1, i3 = int(np.argmax(lam[:, 0])), int(np.argmin(lam[:, 2]))
        if lam[i1, 0] > res["l1_max"]:
            res.update(l1_max=float(lam[i1, 0]), l1_t_ms=float(1e3 * t[k]), l1_r=float(r_c[i1]), l1_z=float(z_c[i1]))
        if lam[i3, 2] < res["l3_min"]:
            res.update(l3_min=float(lam[i3, 2]), l3_t_ms=float(1e3 * t[k]), l3_r=float(r_c[i3]), l3_z=float(z_c[i3]))
        dJ = np.abs(J - 1)
        iJ = int(np.argmax(dJ))
        if dJ[iJ] > res["J_max_dev"]:
            res.update(J_max_dev=float(dJ[iJ]), J_t_ms=float(1e3 * t[k]), J_r=float(r_c[iJ]), J_z=float(z_c[iJ]))
        res["frac_J_over5pct"] = max(res["frac_J_over5pct"], float(np.mean(dJ > 0.05)))
        over = lam[:, 0] > L1_MAX
        if over.any():
            beta = np.log(lam[over, 1]) / np.log(lam[over, 0])
            res["beta_max_over2"] = max(res["beta_max_over2"], float(beta.max()))
            res["frac_biaxial_over2"] = max(res["frac_biaxial_over2"], float(np.mean(over & (
                np.log(np.clip(lam[:, 1], 1e-9, None)) / np.log(np.clip(lam[:, 0], 1 + 1e-9, None)) > 0.5))))
        if k == 0 or lam[i1, 0] >= res["l1_max"]:
            res["beta_at_l1_max"] = float(np.log(lam[i1, 1]) / np.log(lam[i1, 0])) if lam[i1, 0] > 1 else 0.0
        res.setdefault("frac_out", 0.0)
        res["frac_out"] = max(res["frac_out"], float(np.mean((lam[:, 0] > L1_MAX) | (lam[:, 2] < L3_MIN))))
    res["states_used"], res["states_total"] = n_used, len(t)
    res["within_range"] = bool(res["l1_max"] <= L1_MAX and res["l3_min"] >= L3_MIN)
    res["within_range_by_mode"] = bool(res["l3_min"] >= L3_MIN and res["frac_biaxial_over2"] == 0.0)
    return res


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    all_states = "--all-states" in sys.argv
    ids = args or sorted(p.name for p in CASES.iterdir() if (p / "d3plot").exists())
    print(f"Validated range: l1 <= {L1_MAX}, l3 >= {L3_MIN}   (r, z = element centre in the undeformed "
          f"bumper, mm; base at z = 0)")
    print(f"{'case':<13}{'max l1':>8}{'at r, z':>13}{'t ms':>7}{'min l3':>9}{'at r, z':>13}{'t ms':>7}"
          f"{'max |J-1|':>11}{'elems out':>11}  verdict")
    out = {}
    for cid in ids:
        if not (CASES / cid / "d3plot").exists():
            print(f"{cid:<13} no d3plot, skipped")
            continue
        t_max = math.inf if all_states else impact_window(cid)
        r = check(CASES / cid, t_max)
        r["t_window_ms"] = None if math.isinf(t_max) else 1e3 * t_max
        out[cid] = r
        verdict = "within range" if r["within_range"] else "OUTSIDE validated range"
        print(f"{cid:<13}{r['l1_max']:>8.3f}{r['l1_r']:>7.1f},{r['l1_z']:>5.1f}{r['l1_t_ms']:>7.2f}"
              f"{r['l3_min']:>9.3f}{r['l3_r']:>7.1f},{r['l3_z']:>5.1f}{r['l3_t_ms']:>7.2f}"
              f"{r['J_max_dev']:>11.4f}{100 * r['frac_out']:>10.2f}%  {verdict}"
              + (f"  (states to {r['t_window_ms']:.1f} ms)" if r["t_window_ms"] else "  (all states)"))
        if r["l1_max"] > L1_MAX:
            print(f"{'':<13}where l1 > {L1_MAX}: mode beta {r['beta_at_l1_max']:+.2f} at the max, up to "
                  f"{r['beta_max_over2']:+.2f}; biaxial-like (beta > 0.5) share {100 * r['frac_biaxial_over2']:.2f}%"
                  f" -> {'covered by uniaxial/shear data' if r['frac_biaxial_over2'] == 0 else 'biaxial extrapolation'}")
        print(f"{'':<13}max |J-1| {r['J_max_dev']:.3f} at r {r['J_r']:.1f}, z {r['J_z']:.1f} mm, {r['J_t_ms']:.2f} ms; "
              f"elements with |J-1| > 5 %: up to {100 * r['frac_J_over5pct']:.2f}%")
    (HERE / "stretch_check.json").write_text(json.dumps(out, indent=2))
    print("\nWrote component\\stretch_check.json. 'elems out' = largest share of elements outside "
          "the range at any one time.")


if __name__ == "__main__":
    main()
