"""Independent cross-check: gyrokinetic matrices through a Legendre-Sonine series.

This is the structure of the gyro-moment formulas of Frei et al., J. Plasma
Phys. 87 (2021), eqs 3.35 and 3.47-3.48: the Bessel-weighted Hermite-Laguerre
functions are expanded on the functions

    LS_lkm = N_lk v^l L_k^(l+1/2)(v^2) sqrt(2/(2l+1)) Pbar_l^m(xi) e^{i m theta},

orthonormal with the Maxwellian weight, where the operator is block diagonal in
l and independent of m (the drift-kinetic blocks of dk.landau_blocks):

    C(k_perp) = NU_NORM sum_{m>=0} a_m sum_l T^a_lm(b_a) B_l T^b_lm(b_b)^T.

The generalized transform T_lm(b)[pj, k] = <J_m HL_pj, LS_lkm> is computed here
by quadrature of its definition. The expansion is infinite for b /= 0 and is
truncated at degree l + 2k <= `degree`; it converges fast only for small
(P, J) and small b, which is all a cross-check needs. The production route
(operators.py) uses no such expansion.
"""
import numpy as np

from .dk import (NU_NORM, improved_sugama_blocks, landau_blocks, sonine_radial,
                 sugama_blocks)
from .gyro import Projector, maxwellian_moment, speed_grid, xi_order


def sonine_labels(degree):
    """Legendre index of the Legendre-Sonine functions of degree <= `degree`."""
    return np.concatenate([np.full((degree - l) // 2 + 1, l) for l in range(degree + 1)])


def generalized_transform(pmax, jmax, b, degree, m):
    """T_lm(b)[pj, lk] on the Legendre-Sonine functions of degree <= `degree`, l >= m.

    Columns in the order of sonine_labels (zero for l < m).
    """
    v, w = speed_grid(max(degree, pmax + 2 * jmax), b)
    projector = Projector(pmax, jmax, v, xi_order(pmax + 2 * jmax, degree, b, v.max()))
    components = projector.components(b, m, degree)
    columns = []
    for l in range(degree + 1):
        count = (degree - l) // 2 + 1
        if l < m:
            columns.append(np.zeros((components.shape[1], count)))
            continue
        # sonine_radial carries e^{-v^2/2}; maxwellian_moment supplies the other half
        radial = sonine_radial(v, l, count)[0] * np.exp(0.5 * v**2) * np.sqrt(2.0 / (2 * l + 1))
        columns.append(np.stack([maxwellian_moment(components[l - m], v, w, radial[k])
                                 for k in range(count)], axis=1))
    return np.concatenate(columns, axis=1)


def series_matrices(pmax, jmax, mu, tau, b_a, b_b, degree, exact=True,
                    pitch_angle_only=False, mmax=None, model="LD"):
    """(test, field) at finite Larmor arguments, per unit nu_ab.

    model 'LD': the Landau operator (exact) or its self-adjoint test part
    (exact = False); model 'SG': the Sugama operator; 'IS': the improved Sugama one.
    """
    labels = sonine_labels(degree)
    if model in ("SG", "IS"):
        blocks = sugama_blocks if model == "SG" else improved_sugama_blocks
        test_blocks, field_blocks = blocks(labels, degree, mu, tau)
        exact = True
    else:
        test_blocks, field_blocks = landau_blocks(labels, degree, mu, tau, exact,
                                                  pitch_angle_only)
    size = (pmax + 1) * (jmax + 1)
    test, field = np.zeros((size, size)), np.zeros((size, size))
    for m in range((degree if mmax is None else mmax) + 1):
        a_m = 1.0 if m == 0 else 2.0
        t_a = generalized_transform(pmax, jmax, b_a, degree, m)
        test += a_m * t_a @ test_blocks @ t_a.T
        if exact:
            t_b = generalized_transform(pmax, jmax, b_b, degree, m)
            field += a_m * t_a @ field_blocks @ t_b.T
        if b_a == 0.0 and b_b == 0.0:
            break
    return NU_NORM * test, NU_NORM * field
