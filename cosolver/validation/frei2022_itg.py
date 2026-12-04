"""ITG growth rates with the collision operators, after Frei, Hoffmann & Ricci (2022).

Recomputes Figs 8 (gyrokinetic operators) and 9 (drift-kinetic operators) of
J. Plasma Phys. 88, 905880304: growth rate of the local ITG mode against
k_perp for the pitch-angle (Lorentz), Dougherty, Sugama and Coulomb operators
(plus the improved Sugama one, which is not in the published figures),
slab (R_B = 0) and toroidal (R_B = 0.1), nu = 0.01, 0.1, 1, with eta = 3,
k_par = 0.1, T_i = T_e, adiabatic electrons and (P, J) = (18, 6).

Only ion-ion collisions enter, so this tests the like-species matrices. The
gyrokinetic matrices act on the non-adiabatic moments. The drift-kinetic ones
(k_perp = 0 matrices) act on the gyrocentre moments, as in the paper: applied
to the non-adiabatic moments they give growth rates up to 0.016 lower for
k_perp > 1.

The published curves are in data/frei2022_figs8_9.json, read from the raster
images of the paper: for each curve the band covered by the stroke of the
published line (about 3 pixels, 0.001 to 0.002 in gamma). The script prints,
for every panel and operator, how many of the k_perp points computed here fall
in that band widened by one pixel and the largest distance to it; the figure
shows the bands as shaded regions under the new curves.

Usage (from the repository root):
    python -m cosolver.validation.frei2022_itg [--plot itg.png]
"""
import argparse
import json
import os
import sys

import numpy as np

from cosolver import dougherty, itg
from cosolver.landau import LandauPair
from cosolver.lorentz import LorentzPair
from cosolver.species import Species
from cosolver.sugama import ImprovedSugamaPair, SugamaPair

PMAX, JMAX = 18, 6
ETA, KPAR = 3.0, 0.1
NU = (0.01, 0.1, 1.0)
RB = (0.0, 0.1)
KPERP = np.linspace(0.05, 1.5, 30)
LABELS = {"LR": "pitch-angle", "DG": "Dougherty", "SG": "Sugama", "IS": "improved Sugama",
          "LD": "Coulomb"}
COLORS = {"LR": "tab:green", "DG": "m", "SG": "tab:purple", "IS": "tab:orange", "LD": "tab:blue"}
ION = Species("ions", 1.0, 1.0, 1.0)
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "frei2022_figs8_9.json")


def panel_key(kind, rb, nu):
    return f"{kind}_RB{rb:.1f}_nu{nu:g}"


def published():
    """Bands of the published lines: panels[key][curve] = (k, lo, hi), and the pixel sizes."""
    with open(DATA) as f:
        data = json.load(f)
    panels = {key: {name: tuple(np.array(curve[c], dtype=float) for c in ("k", "lo", "hi"))
                    for name, curve in curves.items()} for key, curves in data["panels"].items()}
    return panels, data["meta"]["pixel"]


def distance_to_band(band, k, gamma):
    """Distance in gamma from the points (k, gamma) to the published band; nan where the
    band is not known (line hidden, outside the axes) or gamma <= 0 (the paper clips at 0)."""
    kb, lo, hi = band
    lo, hi = np.interp(k, kb, lo), np.interp(k, kb, hi)  # nan next to a hidden column
    out = np.maximum(np.maximum(lo - gamma, gamma - hi), 0.0)
    out[(gamma <= 0) | (k < kb[0]) | (k > kb[-1])] = np.nan
    return out


def agreement(results, free):
    """Print the comparison with the published bands; returns the largest distance of the
    matrix-based operators (Sugama, Coulomb, pitch-angle)."""
    panels, pixel = published()
    worst = 0.0
    print("\nComparison with the published lines: points within the stroke (+- 1 pixel) / points "
          "compared, largest distance in gamma")
    for kind in ("GK", "DK"):
        for rb in RB:
            for nu in NU:
                key = panel_key(kind, rb, nu)
                line = f"{kind}  R_B = {rb:3.1f}  nu = {nu:4.2f}:"
                curves = dict(results[kind, rb, nu], collisionless=free[rb])
                for name, band in panels[key].items():
                    d = distance_to_band(band, KPERP, curves[name])
                    d = d[~np.isnan(d)]
                    if d.size == 0:
                        continue
                    inside = int(np.sum(d <= pixel[key]["gamma"]))
                    line += f"  {LABELS.get(name, name)} {inside}/{d.size}, {d.max():.4f}"
                    if name in ("SG", "LD", "LR"):
                        worst = max(worst, d.max())
                print(line)
    print(f"largest distance, Sugama, Coulomb and pitch-angle: {worst:.4f}")
    return worst


def matrices(gyrokinetic, pmax, jmax):
    """Like-species matrices of every model on the k_perp grid."""
    builders = {"SG": SugamaPair(pmax, jmax, ION, ION), "LD": LandauPair(pmax, jmax, ION, ION),
                "LR": LorentzPair(pmax, jmax, ION, ION),
                "IS": ImprovedSugamaPair(pmax, jmax, ION, ION)}
    out = {}
    for k in KPERP:
        k_coll = float(k) if gyrokinetic else 0.0
        for model, builder in builders.items():
            out[model, k] = sum(builder.matrices(k_coll))
        out["DG", k] = sum(dougherty.analytic(pmax, jmax, float(ION.larmor(k_coll))))
    return out


def growth_rates(collisions, nu, rb, pmax, jmax, gyrokinetic):
    return {model: np.array([itg.growth(pmax, jmax, k, KPAR, ETA, rb=rb, nu=nu,
                                        collision=collisions[model, k],
                                        gyrocentre=not gyrokinetic).imag for k in KPERP])
            for model in LABELS}


def collisionless(rb):
    """Converged collisionless growth rate (many moments, vanishing collisions)."""
    out = []
    for k in KPERP:
        c = sum(dougherty.analytic(60, 16, float(ION.larmor(k))))
        out.append(itg.growth(60, 16, k, KPAR, ETA, rb=rb, nu=1e-4, collision=c).imag)
    return np.array(out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--plot", default=None, help="write the figure to this file")
    parser.add_argument("--pmax", type=int, default=PMAX)
    parser.add_argument("--jmax", type=int, default=JMAX)
    args = parser.parse_args(argv)
    results = {}
    free = {rb: collisionless(rb) for rb in RB}
    for gyrokinetic in (True, False):
        collisions = matrices(gyrokinetic, args.pmax, args.jmax)
        kind = "GK" if gyrokinetic else "DK"
        for rb in RB:
            for nu in NU:
                gamma = growth_rates(collisions, nu, rb, args.pmax, args.jmax, gyrokinetic)
                results[kind, rb, nu] = gamma
                line = f"{kind}  R_B = {rb:3.1f}  nu = {nu:4.2f}  peak gamma (k_perp):"
                for model in LABELS:
                    n = np.argmax(gamma[model])
                    line += f"  {LABELS[model]} {gamma[model][n]:.3f} ({KPERP[n]:.2f})"
                print(line, flush=True)
    agreement(results, free)
    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        panels = published()[0]
        fig, axes = plt.subplots(4, 3, figsize=(15, 17), sharex=True)
        tops = {("GK", 0.0): 0.13, ("GK", 0.1): 0.25, ("DK", 0.0): 0.14, ("DK", 0.1): 0.21}
        row = 0
        for kind in ("GK", "DK"):
            for rb in RB:
                for col, nu in enumerate(NU):
                    ax = axes[row, col]
                    paper = panels[panel_key(kind, rb, nu)]
                    for model in LABELS:
                        if model in paper:
                            ax.fill_between(*paper[model], color=COLORS[model], alpha=0.35, lw=0)
                        ax.plot(KPERP, results[kind, rb, nu][model], color=COLORS[model], lw=0.8,
                                ls="-" if model in paper else "--", label=f"{kind} {LABELS[model]}")
                    ax.fill_between(*paper["collisionless"], color="k", alpha=0.3, lw=0)
                    ax.plot(KPERP, free[rb], "k:", lw=0.8, label="collisionless")
                    ax.fill_between([], [], [], color="0.5", alpha=0.5, lw=0,
                                    label="shaded: published line")
                    ax.set_ylim(0, tops[kind, rb])
                    ax.set_xlim(0, 1.5)
                    ax.set_title(rf"{kind}, $\nu = {nu}$, $R_B = {rb}$", fontsize=10)
                    ax.grid(alpha=0.3)
                    if col == 0:
                        ax.set_ylabel(r"$\gamma$")
                    if row == 3:
                        ax.set_xlabel(r"$k_\perp$")
                axes[row, 2].legend(fontsize=7)
                row += 1
        fig.suptitle(f"Local ITG, (P,J) = ({args.pmax},{args.jmax}), eta = 3, k_par = 0.1. "
                     "Lines: new matrices. Shaded: "
                     "stroke of the published lines (Frei, Hoffmann & Ricci 2022, Figs 8 and 9)",
                     fontsize=12)
        fig.tight_layout(rect=(0, 0, 1, 0.98))
        fig.savefig(args.plot, dpi=150)
        print("wrote", args.plot)
    return 0


if __name__ == "__main__":
    sys.exit(main())
