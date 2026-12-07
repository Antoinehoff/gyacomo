"""Does GYACOMO apply a gyrokinetic matrix file as it is meant?

The gyrokinetic Dougherty operator is written as a matrix file and read with
GK_CO = .t. through the matrix path (collision_model = 'SG' only selects that
path: the file decides the operator). The linear growth rates must equal those
of GYACOMO's own analytic Dougherty operator (collision_model = 'DG'). This
tests the Larmor radius convention of each species, the sign of the J1 terms,
the k_perp grid and its interpolation, and that the matrices act on the
non-adiabatic moments.

The file's k_perp grid holds the ky of the run, so the interpolation is exact
for the kx = 0 modes.

Usage (from the repository root): python -m cosolver.validation.dougherty_check
"""
import os
import sys

import numpy as np

from cosolver import cli
from cosolver.validation import gyacomo

TOLERANCE = 1.0e-6


def main():
    os.makedirs(gyacomo.WORK, exist_ok=True)
    matfile = os.path.join(gyacomo.WORK, "gk_dougherty.h5")
    cli.main(["--model", "DG", "--pmax", "4", "--jmax", "2", "--kmax", "1.6", "--nk", "17",
              "--grid", "uniform", "--out", matfile])
    common = dict(nu=0.5, tmax=20.0, gk_co=True)
    ky, g_code, w_code = gyacomo.run_zpinch("dougherty_code", model="DG", **common)
    _, g_file, w_file = gyacomo.run_zpinch("dougherty_file", model="SG", mat_file=matfile,
                                           **common)
    _, g_dk, _ = gyacomo.run_zpinch("dougherty_code_dk", model="DG", **dict(common, gk_co=False))
    diff = max(np.abs(g_file - g_code).max(), np.abs(w_file - w_code).max())
    effect = np.abs(g_code - g_dk).max()
    ok = diff < TOLERANCE and effect > 1.0e3 * TOLERANCE
    print(f"matrix file vs analytic Dougherty: {diff:.2e}; "
          f"finite Larmor radius terms change gamma by {effect:.2e} -> {'ok' if ok else 'FAIL'}")
    for k, gc, gf in zip(ky[1::3], g_code[1::3], g_file[1::3]):
        print(f"   ky = {k:4.2f}  gamma analytic {gc: .8f}  file {gf: .8f}")
    return int(not ok)


if __name__ == "__main__":
    sys.exit(main())
