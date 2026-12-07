"""Gyrokinetic Dougherty operator (like species).

In particle space, with velocities in thermal units and per unit nu,

    C^T f = d/dv . (v f + (1/2) df/dv),
    C^F f = F_M [2 v.u + (4/3) (v^2 - 3/2) E],  u = int v f,  E = int (v^2 - 3/2) f.

Two independent constructions of its Hermite-Laguerre matrix at finite k_perp:
`analytic`, the closed form in the kernels K_n (Frei, Hoffmann & Ricci, J. Plasma
Phys. 88, 2022, eqs C3-C5), and `engine`, through the Bessel-weighted
projections of gyro.py. Their agreement tests the engine and its conventions.
"""
import numpy as np
from scipy.special import gammaln

from .gyro import MomentVectors, rank_one


def kernels(b, n):
    """K_j(b) = (b/2)^{2j} e^{-b^2/4}/j!, j = -1..n (K_{-1} = 0); returns K with K[j+1]."""
    y = 0.25 * b * b
    k = np.zeros(n + 2)
    j = np.arange(n + 1)
    if y == 0.0:
        k[1] = 1.0
    else:
        k[1:] = np.exp(j * np.log(y) - y - gammaln(j + 1))
    return k


def analytic(pmax, jmax, b):
    """(test, field) of the GK Dougherty operator from eqs C3-C5, per unit nu."""
    size = (pmax + 1) * (jmax + 1)
    kern = kernels(b, jmax + 1)

    def K(j):
        return kern[j + 1]

    def bar(p, j):
        return (jmax + 1) * p + j

    p = np.repeat(np.arange(pmax + 1), jmax + 1)
    j = np.tile(np.arange(jmax + 1), pmax + 1)
    test = -np.diag(p + 2.0 * j + 0.5 * b * b)
    # fluid moments of h as row vectors acting on n^{pj} (C5)
    dens, u_par, u_perp, t_par, t_perp = (np.zeros(size) for _ in range(5))
    for jj in range(jmax + 1):
        dens[bar(0, jj)] = K(jj)
        if pmax >= 1:
            u_par[bar(1, jj)] = K(jj)
        u_perp[bar(0, jj)] = 0.5 * b * (K(jj) - K(jj - 1))
        t_par[bar(0, jj)] = K(jj)
        if pmax >= 2:
            t_par[bar(2, jj)] = np.sqrt(2.0) * K(jj)
        t_perp[bar(0, jj)] = (2 * jj + 1) * K(jj) - (jj + 1) * K(jj + 1) - jj * K(jj - 1)
    temp = (t_par + 2.0 * t_perp) / 3.0 - dens
    field = np.zeros((size, size))
    for k in range(jmax + 1):
        field[bar(0, k)] += temp * 2.0 * (2 * k * K(k) - (k + 1) * K(k + 1) - k * K(k - 1))
        field[bar(0, k)] += u_perp * b * (K(k) - K(k - 1))
        if pmax >= 1:
            field[bar(1, k)] += u_par * K(k)
        if pmax >= 2:
            field[bar(2, k)] += temp * np.sqrt(2.0) * K(k)
    return test, field


def engine(pmax, jmax, b):
    """(test, field) of the GK Dougherty operator through the projection engine."""
    size = (pmax + 1) * (jmax + 1)
    p = np.repeat(np.arange(pmax + 1), jmax + 1)
    j = np.tile(np.arange(jmax + 1), pmax + 1)
    test = -np.diag(p + 2.0 * j + 0.5 * b * b)
    vec = MomentVectors(pmax, jmax, b)

    def speed(v):
        return v

    def energy(v):
        return v**2 - 1.5

    field = (rank_one(vec, vec, 1, lambda v: 2.0 * v, speed)
             + rank_one(vec, vec, 0, lambda v: 4.0 / 3.0 * energy(v), energy))
    assert field.shape == (size, size)
    return test, field
