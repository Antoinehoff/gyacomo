"""Does GYACOMO read the matrix files as they are meant?

A drift-kinetic file read with GK_CO = .f. must give the same linear growth
rates as the matrices GYACOMO builds itself (mat_file = 'none'): that tests the
dataset names, the index order, the transposition and the normalization.

Linear Z-pinch cases with kinetic electrons and inter-species collisions:
  - Sugama, hydrogen mass ratio, T_i = T_e;
  - Landau and improved Sugama with m_e/m_i = 0.5 and T_e/T_i = 2 (not a
    physical plasma: the electron-ion matrices are far from symmetric there, so
    a transposed or swapped matrix cannot go unnoticed).

Usage (from the repository root): python -m cosolver.validation.round_trip
"""
import os
import sys

import numpy as np

from cosolver import cli
from cosolver.validation import gyacomo

CASES = [
    dict(label="sugama_hydrogen", model="SG", sigma_e=0.023338, tau_i=1.0, dt=0.01),
    dict(label="landau_mu0.5_tau2", model="LD", sigma_e=np.sqrt(0.5), tau_i=0.5, dt=0.02),
    dict(label="improved_sugama_mu0.5_tau2", model="IS", sigma_e=np.sqrt(0.5), tau_i=0.5, dt=0.02),
]
TOLERANCE = 1.0e-8


def main():
    failures = 0
    for case in CASES:
        label = case.pop("label")
        matfile = os.path.join(gyacomo.WORK, f"dk_{label}.h5")
        os.makedirs(gyacomo.WORK, exist_ok=True)
        cli.main(["--model", case["model"], "--pmax", "4", "--jmax", "2", "--dk",
                  "--sigma-e", repr(float(case["sigma_e"])), "--tau-i", repr(case["tau_i"]),
                  "--out", matfile])
        common = dict(case, gk_co=False, interspecies=True, nu=0.5, tmax=20.0)
        ky, g_native, w_native = gyacomo.run_zpinch(f"{label}_native", **common)
        _, g_file, w_file = gyacomo.run_zpinch(f"{label}_file", mat_file=matfile, **common)
        _, g_none, _ = gyacomo.run_zpinch(f"{label}_nocoll", **dict(common, nu=0.0))
        diff = max(np.abs(g_file - g_native).max(), np.abs(w_file - w_native).max())
        effect = np.abs(g_native - g_none).max()
        ok = diff < TOLERANCE and effect > 1.0e3 * TOLERANCE
        failures += not ok
        print(f"{label}: file vs built-in {diff:.2e}, collisions change gamma by {effect:.2e} "
              f"-> {'ok' if ok else 'FAIL'}")
        for k, gn, gf in zip(ky[1::3], g_native[1::3], g_file[1::3]):
            print(f"   ky = {k:4.2f}  gamma built-in {gn: .8f}  file {gf: .8f}")
    return failures


if __name__ == "__main__":
    sys.exit(main())
