"""Check a matrix file end to end with GYACOMO.

A linear Z-pinch entropy mode case at (P, J) = (4, 2) is run with the file
(GYACOMO takes the (4, 2) block of a larger file and interpolates between its
k_perp points) and compared with the eigenvalues of the same hierarchy
(cosolver.zpinch) with matrices computed directly at each ky. The difference
measures the interpolation in k_perp on top of everything the other checks
cover; a wrong block, order or normalization in the file shows as an O(1)
error.

Usage (from the repository root):
    python -m cosolver.validation.file_check iCa/gk_sugama_P_20_J_10_....h5
"""
import sys

import numpy as np

from cosolver import io
from cosolver.validation import gyacomo
from cosolver.validation.zpinch_entropy_mode import ETA, collision_matrices, growth_curves

PMAX, JMAX = 4, 2
TOLERANCE = 2.0e-3


def main(path):
    pmax, jmax, kperp, _, attrs = io.read_matrix_file(path)
    model, legacy = str(attrs["model"]), bool(attrs.get("legacy_ee", False))
    if pmax < PMAX or jmax < JMAX or kperp[-1] < 1.5:
        raise SystemExit("the file must hold (P,J) >= (4,2) and k_perp up to 1.5")
    if abs(float(attrs["sigma_e"]) - 0.023338) > 1e-9 or float(attrs["tau_i"]) != 1.0:
        raise SystemExit("this check runs hydrogen at T_i = T_e only")
    print(f"{path}: {model}, (P,J) = ({pmax},{jmax}), {kperp.size} k_perp points to "
          f"{kperp[-1]:g}, complete: {len(io.points_written(path)) == kperp.size}")
    ky = 0.1 * np.arange(1, 16)
    collisions = collision_matrices(model, legacy, ky=ky)
    worst = 0.0
    for kappa_n, nu in ((2.0, 0.1), (2.5, 0.01)):
        _, gamma, _ = gyacomo.run_zpinch(f"file_check_{model}_kN{kappa_n}_nu{nu}", nu=nu,
                                         model=model, gk_co=True, mat_file=path, pmax=PMAX,
                                         jmax=JMAX, k_n=kappa_n, k_t=ETA * kappa_n, tmax=80.0,
                                         dt=0.01)
        eig = growth_curves(collisions, kappa_n, nu, ky=ky)
        growing = eig > 0.1
        diff = np.abs(gamma[1:16] - eig)[growing].max()
        worst = max(worst, diff)
        print(f"  kappa_N = {kappa_n}, nu = {nu}: GYACOMO with the file vs direct matrices "
              f"{diff:.1e}")
    ok = worst < TOLERANCE
    print("ok" if ok else "FAIL")
    return int(not ok)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    sys.exit(main(sys.argv[1]))
