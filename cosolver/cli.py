"""Command line: write a collision matrix file for GYACOMO.

    python -m cosolver --model SG --pmax 20 --jmax 10 --kmax 8 --nk 150
"""
import argparse
import datetime
import multiprocessing
import os
import subprocess
import sys
import time

import numpy as np

from . import io
from .operators import MODELS, FileOperators
from .species import electron_ion

MODEL_NAMES = {"SG": "sugama", "IS": "improved_sugama", "LD": "landau", "LR": "lorentz",
               "DG": "dougherty"}


def kperp_grid(kmax, nk, kind="quadratic"):
    """k_perp grid of nk points from 0 to kmax.

    GYACOMO interpolates the matrices linearly in k_perp while the test part
    grows like k_perp^2, so the default grid is quadratic, dense near 0.
    """
    n = np.arange(nk) / max(nk - 1, 1)
    if kind == "quadratic":
        return kmax * n**2
    if kind == "uniform":
        return kmax * n
    raise ValueError(f"unknown grid {kind!r}")


def default_name(args):
    kind = "dk" if args.dk else "gk"
    name = f"{kind}_{MODEL_NAMES[args.model]}_P_{args.pmax}_J_{args.jmax}"
    if not args.dk:
        name += f"_N_{args.nk}_kpm_{args.kmax:.1f}"
    name += f"_sige_{args.sigma_e:.6f}_taui_{args.tau_i:.3f}"
    return name + ("_legacy_ee.h5" if args.legacy_ee else ".h5")


def git_revision():
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                              text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def parse(argv=None):
    parser = argparse.ArgumentParser(prog="cosolver", description=__doc__.splitlines()[0])
    parser.add_argument("--model", choices=MODELS, required=True,
                        help="SG Sugama, IS improved Sugama, LD Landau (Coulomb), LR Lorentz, "
                             "DG Dougherty")
    parser.add_argument("--pmax", type=int, required=True, help="largest Hermite degree")
    parser.add_argument("--jmax", type=int, required=True, help="largest Laguerre degree")
    parser.add_argument("--kmax", type=float, default=8.0, help="largest k_perp rho_s")
    parser.add_argument("--nk", type=int, default=150, help="number of k_perp points")
    parser.add_argument("--grid", choices=("quadratic", "uniform"), default="quadratic")
    parser.add_argument("--dk", action="store_true",
                        help="drift-kinetic file: the k_perp = 0 matrices only (GK_CO = .f.)")
    parser.add_argument("--sigma-e", type=float, default=0.023338, help="sqrt(m_e/m_i)")
    parser.add_argument("--tau-i", type=float, default=1.0, help="T_i/T_e")
    parser.add_argument("--legacy-ee", action="store_true",
                        help="not physical: electron-electron matrix evaluated at the ion Larmor "
                             "radius, as in the Coulomb and Lorentz files behind Hoffmann et al. "
                             "(2023)")
    parser.add_argument("--out", default=None, help="output file (default: built from the options)")
    parser.add_argument("--nproc", type=int, default=1, help="processes, one k_perp point each")
    parser.add_argument("--resume", action="store_true",
                        help="keep the k_perp points already in the output file")
    return parser.parse_args(argv)


_OPERATORS = None


def _init_worker(model, pmax, jmax, sigma_e, tau_i, legacy_ee):
    global _OPERATORS
    electrons, ions = electron_ion(sigma_e, tau_i)
    _OPERATORS = FileOperators(model, pmax, jmax, electrons, ions, legacy_ee=legacy_ee)


def _point(task):
    n, k = task
    return n, k, _OPERATORS.blocks(k)


def main(argv=None):
    args = parse(argv)
    path = args.out or default_name(args)
    kperp = np.array([0.0]) if args.dk else kperp_grid(args.kmax, args.nk, args.grid)
    setup = (args.model, args.pmax, args.jmax, args.sigma_e, args.tau_i, args.legacy_ee)
    done = set()
    if args.resume and os.path.exists(path):
        pmax, jmax, old_k, _, attrs = io.read_matrix_file(path)
        same = ((pmax, jmax) == (args.pmax, args.jmax) and old_k.shape == kperp.shape
                and np.allclose(old_k, kperp) and attrs.get("model") == args.model
                and attrs.get("sigma_e") == args.sigma_e and attrs.get("tau_i") == args.tau_i
                and bool(attrs.get("legacy_ee")) == bool(args.legacy_ee))
        if not same:
            raise SystemExit(f"{path} was written with other options: cannot resume")
        done = set(io.points_written(path))
    else:
        io.create_matrix_file(path, args.pmax, args.jmax, kperp, {
            "model": args.model,
            "sigma_e": args.sigma_e,
            "tau_i": args.tau_i,
            "legacy_ee": bool(args.legacy_ee),
            "grid": "single point" if args.dk else args.grid,
            "normalization": "per unit nu_ab (Frei et al. 2021), acts on non-adiabatic moments",
            "created": datetime.datetime.now().isoformat(timespec="seconds"),
            "revision": git_revision(),
        })
    # the largest k_perp are the most expensive: start with them
    tasks = [(n, float(k)) for n, k in enumerate(kperp) if n not in done][::-1]
    start, count = time.time(), len(done)

    def store(result):
        nonlocal count
        n, k, blocks = result
        io.write_point(path, n, blocks)
        count += 1
        print(f"k_perp = {k:8.4f}  ({count}/{kperp.size}, {time.time() - start:6.1f} s)",
              flush=True)

    if args.nproc > 1 and len(tasks) > 1:
        for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                     "MKL_NUM_THREADS"):
            os.environ.setdefault(name, "1")
        with multiprocessing.get_context("spawn").Pool(args.nproc, _init_worker, setup) as pool:
            for result in pool.imap_unordered(_point, tasks):
                store(result)
    else:
        _init_worker(*setup)
        for task in tasks:
            store(_point(task))
    print("wrote", path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
