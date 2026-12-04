"""Entropy mode growth rates in a Z-pinch with the gyrokinetic collision operators.

Compares with Fig. 10 of Hoffmann, Frei & Ricci, J. Plasma Phys. 89 (2023),
905890214: linear growth rate against ky rho_s for the Dougherty, Sugama,
Lorentz and Coulomb operators at nu = 0.1 and 0.01 and kappa_N = L_B/L_N =
1.6, 2.0, 2.5 with eta = 0.25, two kinetic species (hydrogen mass ratio,
T_i = T_e), (P, J) = (4, 2), kx = 0. The published curves were read from the
vector graphics of the paper (data/hoffmann2023_fig10.json).

The growth rates are the eigenvalues of the linear Z-pinch hierarchy
(cosolver.zpinch) with the matrices of this package. With --gyacomo the same
matrices are written to files and a few points are run with GYACOMO, which
must give the same growth rates. With --convergence the (P, J) scan of Fig. 8
of the same paper is printed for the Sugama operator.

Result: the published Dougherty and Sugama curves are reproduced. The published
Coulomb and Lorentz curves are reproduced only if the electron-electron matrix
is evaluated at the ion Larmor radius ('legacy' curves); with the electron
Larmor radius the Coulomb and Lorentz operators damp the mode much less at
ky rho_s ~ 1 and the Coulomb result stays close to the Sugama one.

Usage (from the repository root):
    python -m cosolver.validation.zpinch_entropy_mode [--plot fig10.png] [--gyacomo]
"""
import argparse
import json
import os
import sys

import numpy as np

from cosolver import cli, dougherty, zpinch
from cosolver.operators import FileOperators
from cosolver.species import electron_ion
from cosolver.validation import gyacomo

KAPPA_N = (1.6, 2.0, 2.5)
NU = (0.1, 0.01)
ETA = 0.25
PMAX, JMAX = 4, 2
KY = 2.0 * np.pi / 120.0 * np.arange(1, 29)        # the ky of the published curves
LABELS = {"DG": "Dougherty", "SG": "Sugama", "LR": "Lorentz", "LD": "Coulomb"}
COLORS = {"DG": "tab:red", "SG": "tab:blue", "LR": "goldenrod", "LD": "tab:green"}
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "hoffmann2023_fig10.json")


def collision_matrices(model, legacy_ee=False, pmax=PMAX, jmax=JMAX, ky=KY):
    """collisions[ky index][(a, b)] for the species order (ions, electrons)."""
    electrons, ions = electron_ion()
    if model == "DG":
        return [{(n, n): dougherty.analytic(pmax, jmax, float(s.larmor(k)))
                 for n, s in enumerate((ions, electrons))} for k in ky]
    operators = FileOperators(model, pmax, jmax, electrons, ions, legacy_ee=legacy_ee)
    out = []
    for k in ky:
        blocks = {}
        for a, la in enumerate("ie"):
            for b, lb in enumerate("ie"):
                if model == "LR" and a != b:
                    continue        # GYACOMO applies the Lorentz operator to like species only
                blocks[(a, b)] = operators.pairs[la + lb].matrices(float(k))
        out.append(blocks)
    return out


def growth_curves(collisions, kappa_n, nu, pmax=PMAX, jmax=JMAX, ky=KY):
    species = zpinch.hydrogen(kappa_n, ETA * kappa_n)
    return np.array([zpinch.growth_rate(pmax, jmax, k, species, nu, c)[0]
                     for k, c in zip(ky, collisions)])


def published():
    with open(DATA) as f:
        return json.load(f)["panels"]


def deviation(gamma, reference):
    """Largest |difference| to the published curve over its ky, where either is growing."""
    ky_ref, g_ref = np.array(reference["ky"]), np.array(reference["gamma"])
    keep = (ky_ref >= KY[0]) & (ky_ref <= KY[-1])
    ours = np.maximum(np.interp(ky_ref[keep], KY, gamma), 0.0)
    return np.abs(ours - np.maximum(g_ref[keep], 0.0)).max()


def scan():
    variants = {("DG", False): collision_matrices("DG"), ("SG", False): collision_matrices("SG")}
    for model in ("LR", "LD"):
        for legacy in (False, True):
            variants[(model, legacy)] = collision_matrices(model, legacy)
    reference = published()
    results = {}
    print("largest difference to the published curve (gamma L_B/c_s):")
    for nu in NU:
        for kappa_n in KAPPA_N:
            panel = f"kN{kappa_n}_nu{nu}"
            results[(kappa_n, nu, "none", False)] = growth_curves([None] * KY.size, kappa_n, 0.0)
            line = f"  kappa_N = {kappa_n}, nu = {nu:4.2f}:"
            for (model, legacy), collisions in variants.items():
                gamma = growth_curves(collisions, kappa_n, nu)
                results[(kappa_n, nu, model, legacy)] = gamma
                dev = deviation(gamma, reference[panel][model])
                line += f"  {LABELS[model]}{' (legacy ee)' if legacy else ''} {dev:.3f}"
            print(line, flush=True)
    return results, reference


def plot(results, reference, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    fig, axes = plt.subplots(len(NU), len(KAPPA_N), figsize=(12, 6.5), sharex=True)
    tops = {1.6: 0.25, 2.0: 0.6, 2.5: 1.0}
    for i, nu in enumerate(NU):
        for j, kappa_n in enumerate(KAPPA_N):
            ax = axes[i, j]
            ref = reference[f"kN{kappa_n}_nu{nu}"]
            ax.plot(KY, results[(kappa_n, nu, "none", False)], color="0.5", lw=1, ls=":")
            for model in LABELS:
                ax.plot(ref[model]["ky"], ref[model]["gamma"], color=COLORS[model], lw=4,
                        alpha=0.3)
                ax.plot(KY, results[(kappa_n, nu, model, False)], color=COLORS[model], lw=1.4)
                if (kappa_n, nu, model, True) in results:
                    ax.plot(KY, results[(kappa_n, nu, model, True)], color=COLORS[model],
                            lw=1.4, ls="--")
            ax.set_ylim(0, tops[kappa_n])
            ax.set_xlim(0, 1.5)
            ax.set_title(rf"$\kappa_N = {kappa_n}$, $\nu = {nu}$", fontsize=10)
            ax.grid(alpha=0.3)
            if i == len(NU) - 1:
                ax.set_xlabel(r"$k_y \rho_s$")
            if j == 0:
                ax.set_ylabel(r"$\gamma L_B/c_s$")
    handles = [Line2D([], [], color=COLORS[m], lw=2, label=LABELS[m]) for m in LABELS]
    handles += [Line2D([], [], color="k", lw=4, alpha=0.3, label="published (Fig. 10)"),
                Line2D([], [], color="k", lw=1.4, label="new matrices"),
                Line2D([], [], color="k", lw=1.4, ls="--",
                       label="new, ee matrix at the ion Larmor radius"),
                Line2D([], [], color="0.5", lw=1, ls=":", label="collisionless, (4,2)")]
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("Z-pinch entropy mode, (P,J) = (4,2): new collision matrices against "
                 "Hoffmann, Frei & Ricci (2023), Fig. 10", fontsize=11)
    fig.tight_layout(rect=(0, 0.07, 1, 0.97))
    fig.savefig(path, dpi=150)
    print("wrote", path)


def check_with_gyacomo():
    """A few points with GYACOMO reading the matrix files (uniform k grid = ky of the run)."""
    worst = 0.0
    ky_run = 0.1 * np.arange(1, 16)
    for model, legacy in (("SG", False), ("LD", False), ("LD", True), ("LR", True)):
        path = os.path.join(gyacomo.WORK, f"zpinch_gk_{model}{'_legacy' if legacy else ''}.h5")
        os.makedirs(gyacomo.WORK, exist_ok=True)
        cli.main(["--model", model, "--pmax", str(PMAX), "--jmax", str(JMAX), "--kmax", "1.6",
                  "--nk", "17", "--grid", "uniform", "--out", path]
                 + (["--legacy-ee"] if legacy else []))
        collisions = collision_matrices(model, legacy, ky=ky_run)
        for kappa_n, nu in ((2.0, 0.1), (2.5, 0.01)):
            _, gamma, _ = gyacomo.run_zpinch(
                f"entropy_{model}{'_legacy' if legacy else ''}_kN{kappa_n}_nu{nu}", nu=nu,
                model=model, gk_co=True, mat_file=path, pmax=PMAX, jmax=JMAX, k_n=kappa_n,
                k_t=ETA * kappa_n, tmax=80.0, dt=0.01)
            eig = growth_curves(collisions, kappa_n, nu, ky=ky_run)
            growing = eig > 0.1          # the run measures growing modes reliably
            diff = np.abs(gamma[1:16] - eig)[growing].max()
            worst = max(worst, diff)
            print(f"GYACOMO vs eigenvalues, {LABELS[model]}{' (legacy ee)' if legacy else ''}, "
                  f"kappa_N = {kappa_n}, nu = {nu}: {diff:.1e}", flush=True)
    return worst


def convergence():
    """(P, J) scan with the Sugama operator (Fig. 8 of the same paper)."""
    ky = 0.1 * np.arange(1, 16)
    for kappa_n in (2.2, 1.6):
        for nu in (0.01, 0.1):
            print(f"Sugama, kappa_N = {kappa_n}, nu = {nu}: gamma at ky = 0.1 ... 1.5")
            for pmax, jmax in ((2, 1), (4, 2), (6, 3), (8, 4), (10, 5)):
                collisions = collision_matrices("SG", pmax=pmax, jmax=jmax, ky=ky)
                gamma = growth_curves(collisions, kappa_n, nu, pmax, jmax, ky)
                print(f"  ({pmax:2d},{jmax}) " + " ".join(f"{max(g, 0.0):5.3f}" for g in gamma),
                      flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--plot", default=None, help="write the figure to this file")
    parser.add_argument("--convergence", action="store_true",
                        help="(P,J) scan with the Sugama operator instead (Fig. 8)")
    parser.add_argument("--gyacomo", action="store_true",
                        help="also run GYACOMO with the matrix files on a few cases")
    args = parser.parse_args(argv)
    if args.convergence:
        convergence()
        return 0
    results, reference = scan()
    if args.plot:
        plot(results, reference, args.plot)
    if args.gyacomo:
        worst = check_with_gyacomo()
        if worst > 1e-4:
            print("FAIL: GYACOMO and the eigenvalue solver disagree")
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
