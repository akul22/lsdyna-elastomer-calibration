"""Part 1: build the two viscoelastic (Prony) variants of the elastomer card.

Treloar (1944) has no rate data, so the rate dependence is borrowed from two
literature sources and used as a bracket:

  nr_slow  "Impact Attenuation Performance of a Lightweight, Ventilated Two-Zone Natural
           Rubber Hip Protector", Polymers 18 (2026) 2967, Table 4, solid natural rubber
           (inner zone). Stress relaxation at 50 % strain, five-term Prony series
           with dimensionless g_i and times tau_i. Term 1 (tau = 5.09e-32 s) is
           dropped: the authors call it a numerical artifact. Assumed form:
           g_i = G_i / G0 (fraction of the instantaneous modulus).
  br_fast  Mase & Kersten, Engineering of Sport 5 (2004) vol. 2 pp. 238-244,
           Table 2, polybutadiene golf-ball core. TTS master curve to ~1e-8 s,
           LS-DYNA form: G_i (MPa) in excess of the hyperelastic response,
           decay constants beta_i (1/s). Long-term shear modulus of the
           neo-Hookean core: G_inf = 2A = 20 MPa.

Both are reduced to ratios r_i = G_i / G_inf and times tau_i, then scaled to the
Treloar card, whose quasi-static constants are taken as the long-term response:
    G_i (LS-DYNA, MPa) = r_i * mu0,   beta_i = 1 / tau_i

Outputs, in calibration/:
    prony_cards.json             LS-DYNA G_i and beta_i for each variant
    figures/prony_comparison.png relaxation function and loss factor of both

Usage (repo root, venv active):
    python calibration\\prony_cards.py
    python calibration\\prony_cards.py --model "Ogden N=2"
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent

SOURCES = {
    "nr_slow": {
        "label": "Natural rubber, slow (Polymers 2026)",
        "citation": "Impact Attenuation Performance of a Lightweight, Ventilated Two-Zone Natural Rubber "
                    "Hip Protector, Polymers 18 (2026) 2967, Table 4, inner zone (solid NR)",
        "form": "g_over_G0",
        "terms": [(0.163271, 6.55441), (0.040915, 53.2681),
                  (0.035205, 365.592), (0.065955, 3332.58)],  # (g_i, tau_i s); artifact term dropped
    },
    "br_fast": {
        "label": "Polybutadiene, fast (Mase & Kersten 2004)",
        "citation": "Mase & Kersten, Engineering of Sport 5 (2004) vol. 2, Table 2, Pinnacle Gold core",
        "form": "G_excess_MPa",
        "G_inf_MPa": 20.0,  # 2 * A, neo-Hookean, A = 10 MPa
        "terms": [(3.075, 1 / 70), (2.834, 1 / 250),
                  (11.56, 1 / 8130), (20.56, 1 / 324470)],  # (G_i MPa, tau_i = 1/beta_i s)
    },
}


def ratios(src):
    """Return (r_i, tau_i) with r_i = G_i / G_inf."""
    if src["form"] == "g_over_G0":
        g = np.array([t[0] for t in src["terms"]])
        return g / (1.0 - g.sum()), np.array([t[1] for t in src["terms"]])
    G = np.array([t[0] for t in src["terms"]])
    return G / src["G_inf_MPa"], np.array([t[1] for t in src["terms"]])


def relax(r, tau, t):
    """G(t) / G_inf."""
    return 1.0 + sum(ri * np.exp(-t / ti) for ri, ti in zip(r, tau))


def loss_factor(r, tau, f):
    w = 2 * np.pi * f
    Gp = 1.0 + sum(ri * (w * ti) ** 2 / (1 + (w * ti) ** 2) for ri, ti in zip(r, tau))
    Gpp = sum(ri * (w * ti) / (1 + (w * ti) ** 2) for ri, ti in zip(r, tau))
    return Gpp / Gp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=str(HERE / "fit_hyperelastic_uniaxial-shear.json"))
    ap.add_argument("--model", default="Ogden N=2")
    args = ap.parse_args()
    mu0 = json.loads(Path(args.json).read_text())["models"][args.model]["mu0_MPa"]
    print(f"Scaling to {args.model}, mu0 = {mu0:.4f} MPa (taken as the long-term modulus)\n")

    out = {"model": args.model, "mu0_MPa": mu0, "variants": {}}
    for key, src in SOURCES.items():
        r, tau = ratios(src)
        G_dyna = r * mu0
        out["variants"][key] = {
            "label": src["label"], "citation": src["citation"],
            "ratio_G_over_Ginf": r.tolist(), "tau_s": tau.tolist(),
            "G_lsdyna_MPa": G_dyna.tolist(), "beta_per_s": (1 / tau).tolist(),
            "instantaneous_over_longterm": float(1 + r.sum()),
            "G_over_Ginf_at": {f"{t * 1e3:g} ms": float(relax(r, tau, t)) for t in (1e-4, 1e-3, 1e-2)},
            "loss_factor_at": {f"{f:g} Hz": float(loss_factor(r, tau, f)) for f in (10, 100, 1000)},
        }
        v = out["variants"][key]
        print(f"{key}: {src['label']}")
        print(f"  {'term':>4}{'G_i/G_inf':>11}{'tau (s)':>12}{'G_i LS-DYNA (MPa)':>19}{'beta (1/s)':>13}")
        for i, (ri, ti, gi) in enumerate(zip(r, tau, G_dyna), 1):
            print(f"  {i:>4}{ri:>11.4f}{ti:>12.3e}{gi:>19.4e}{1 / ti:>13.4e}")
        print(f"  instantaneous / long-term modulus: {v['instantaneous_over_longterm']:.3f}")
        print("  G(t)/G_inf at " + ", ".join(f"{k}: {x:.3f}" for k, x in v["G_over_Ginf_at"].items()))
        print("  loss factor at " + ", ".join(f"{k}: {x:.4f}" for k, x in v["loss_factor_at"].items()) + "\n")

    (HERE / "prony_cards.json").write_text(json.dumps(out, indent=2))

    t = np.logspace(-7, 4, 400)
    f = np.logspace(-1, 5, 400)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for key, src in SOURCES.items():
        r, tau = ratios(src)
        ax1.semilogx(t, relax(r, tau, t), lw=2, label=src["label"])
        ax2.loglog(f, np.maximum(loss_factor(r, tau, f), 1e-6), lw=2, label=src["label"])
    ax1.axvspan(1e-3, 2e-2, color="grey", alpha=0.15, label="impact window (~1-20 ms)")
    ax1.set_xlabel("time (s)")
    ax1.set_ylabel("G(t) / G_inf")
    ax1.set_title("Normalized relaxation function")
    ax2.axvspan(50, 1000, color="grey", alpha=0.15, label="impact frequencies (~50-1000 Hz)")
    ax2.set_xlabel("frequency (Hz)")
    ax2.set_ylabel("loss factor tan(delta)")
    ax2.set_title("Loss factor implied by each Prony series")
    for ax in (ax1, ax2):
        ax.grid(alpha=0.3, which="both")
        ax.legend(fontsize=8)
    fig.tight_layout()
    (HERE / "figures").mkdir(exist_ok=True)
    fig.savefig(HERE / "figures" / "prony_comparison.png", dpi=150)
    print("Wrote calibration\\prony_cards.json and calibration\\figures\\prony_comparison.png")


if __name__ == "__main__":
    main()
