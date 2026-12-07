"""Regenerate unit/fixtures/coulomb_matrices_ref.txt (Python + NumPy + SciPy).

Reference drift-kinetic Landau, Sugama, improved Sugama and pitch-angle pair
matrices for unit/test_coulomb_matrices.f90, computed here with NumPy/SciPy
special functions and quadrature rules, independently of the Fortran
quadrature code. Same construction and conventions as
src/coulomb_matrices_mod.f90:

* the Hermite-Laguerre box p <= P, j <= J is mapped onto the Legendre-Sonine
  functions N_lk v^l P_l(xi) L_k^(l+1/2)(v^2) of degree l + 2k <= P + 2J, where
  the operator is block diagonal in l; test part with the Maxwellian Rosenbluth
  potentials of species b, field part with the multipole Rosenbluth potentials
  of the perturbation of species b; C = T B T^T;
* velocities in v_ta = sqrt(2 T_a/m_a), orthonormal Hermite H_p/sqrt(2^p p!),
  ordinary Laguerre L_j, order bar(p,j) = (J+1) p + j + 1;
* mu = m_a/m_b, tau = T_a/T_b; per unit nu_ab in the normalization of Frei et
  al., J. Plasma Phys. 87 (2021) (COSOlver), i.e. half the GS2 vnewk
  nu_D(v) = vnewk [erf(x_b) - G(x_b)]/x_a^3.

Run: python3 unit/coulomb_matrices_reference.py
"""
import os

import numpy as np
from scipy.special import erf, gammaln, roots_genlaguerre, roots_hermite, roots_legendre

NU_NORM = 2.0  # quadrature below is per unit vnewk; nu_ab(Frei) = vnewk/2
ME_MI = 1.0 / 1836.0
# (pmax, jmax, m_a/m_b, T_a/T_b, model)
CASES = [
    (4, 2, 1.0, 1.0, "LD"),
    (4, 2, ME_MI, 1.0, "LD"),
    (4, 2, 1.0 / ME_MI, 1.0, "LD"),
    (3, 2, 0.5, 2.0, "LD"),
    (4, 2, 1.0, 1.0, "SG"),
    (4, 2, ME_MI, 1.0, "SG"),
    (4, 2, 1.0 / ME_MI, 1.0, "SG"),
    (3, 2, 0.5, 2.0, "SG"),
    (4, 2, 1.0, 1.0, "IS"),
    (3, 2, 0.5, 2.0, "IS"),
    (4, 2, 1.0, 1.0, "LR"),
    (10, 5, 1.0, 1.0, "LD"),
    (10, 5, ME_MI, 1.0, "SG"),
]


def hermite(x, n):
    """Orthonormal Hermite functions H_p(x)/sqrt(2^p p!), p < n."""
    h = np.zeros((n,) + np.shape(x))
    h[0] = 1.0
    if n > 1:
        h[1] = np.sqrt(2.0) * x
    for p in range(1, n - 1):
        h[p + 1] = np.sqrt(2.0 / (p + 1)) * x * h[p] - np.sqrt(p / (p + 1)) * h[p - 1]
    return h


def laguerre(y, n, alpha=0.0):
    """Generalized Laguerre L_k^(alpha)(y), k < n."""
    lag = np.zeros((n,) + np.shape(y))
    lag[0] = 1.0
    if n > 1:
        lag[1] = 1.0 + alpha - y
    for k in range(1, n - 1):
        lag[k + 1] = ((2 * k + 1 + alpha - y) * lag[k] - (k + alpha) * lag[k - 1]) / (k + 1)
    return lag


def sonine_norm(l, k):
    return np.exp(0.5 * (0.5 * np.log(np.pi) + np.log(2 * l + 1) + gammaln(k + 1)
                         - np.log(2.0) - gammaln(k + l + 1.5)))


def transform(pmax, jmax):
    """T[a, b] = <HL_a, LS_b> and the Legendre index of every LS function."""
    degree = pmax + 2 * jmax
    t, wt = roots_hermite(degree + 2)
    y, wy = roots_genlaguerre(degree + 2, 0.0)
    par, perp = np.meshgrid(t, y, indexing="ij")
    weight = np.outer(wt, wy) / np.sqrt(np.pi)
    hl = (hermite(par, pmax + 1)[:, None] * laguerre(perp, jmax + 1)[None]).reshape(
        ((pmax + 1) * (jmax + 1),) + par.shape)
    r2 = par**2 + perp
    solid = np.zeros((degree + 1,) + par.shape)  # r^l P_l(xi)
    solid[0] = 1.0
    if degree:
        solid[1] = par
    for l in range(1, degree):
        solid[l + 1] = ((2 * l + 1) * par * solid[l] - l * r2 * solid[l - 1]) / (l + 1)
    labels, ls = [], []
    for l in range(degree + 1):
        count = (degree - l) // 2 + 1
        ls.append(sonine_norm(l, np.arange(count))[:, None, None] * solid[l]
                  * laguerre(r2, count, l + 0.5))
        labels += [l] * count
    return np.einsum("aij,bij,ij->ab", hl, np.concatenate(ls), weight), np.array(labels)


def chandrasekhar(y):
    y = np.asarray(y, dtype=float)
    small = y < 0.1
    out = np.empty_like(y)
    ys = y[~small]
    out[~small] = (erf(ys) - 2 * ys * np.exp(-ys**2) / np.sqrt(np.pi)) / (2 * ys**2)
    ys = y[small]
    series, term = np.zeros_like(ys), ys.copy()
    for n in range(1, 9):
        series += term * n / (2 * n + 1)
        term = -term * ys**2 / (n + 1)
    out[small] = 2 / np.sqrt(np.pi) * series
    return out


def composite_gauss(xmax, scale, fine):
    edges = np.concatenate([[0.0], np.geomspace(1e-3 * fine, scale, 20)[:-1],
                            scale * np.arange(1, int(np.ceil(xmax / scale - 1e-12)) + 1)])
    nodes, weights = roots_legendre(16)
    lo, hi = edges[:-1, None], edges[1:, None]
    return ((hi - lo) / 2 * nodes + (hi + lo) / 2).ravel(), ((hi - lo) / 2 * weights).ravel()


def sonine_radial(x, l, count, scale=1.0):
    """N_lk u^l L_k^(l+1/2)(u^2) e^{-u^2/2} and its x derivative, u = x/scale."""
    u = x / scale
    keep = u < 60.0
    base = np.where(keep, np.minimum(u, 60.0) ** l, 0.0)
    damp = np.exp(-0.5 * u**2)
    lag = laguerre(u**2, count, l + 0.5) * damp
    dlag = np.zeros_like(lag)
    if count > 1:
        dlag[1:] = -laguerre(u**2, count - 1, l + 1.5) * damp
    norm = sonine_norm(l, np.arange(count))[:, None]
    l_over_u = np.where(u > 0, l / np.where(u > 0, u, 1.0), 0.0)
    return norm * base * lag, norm * base * ((l_over_u - u) * lag + 2 * u * dlag) / scale


def landau_blocks(labels, degree, mu, tau, exact, pitch_angle_only=False):
    s = np.sqrt(mu / tau)
    extent = np.sqrt(4.0 * degree + 120.0)
    x, w = composite_gauss(extent, 1.0, min(1.0, s))
    chandra = chandrasekhar(x / s)
    d_par, d_perp = 2 * chandra / x, (erf(x / s) - chandra) / x
    drift = 2 * chandra * (1.0 - tau) * exact
    t, wt = roots_legendre(48)
    t, wt = (t + 1) / 2, wt / 2
    v, wv = composite_gauss(s * extent, s, s)
    n = labels.size
    test, field = np.zeros((n, n)), np.zeros((n, n))

    def perturbed(points, l, count):
        val = sonine_radial(points.ravel(), l, count, s)[0]
        g = np.exp(-0.5 * (points.ravel() / s) ** 2) * np.pi**-1.5 / s**3
        return (val * g).reshape((count,) + points.shape)

    for l in range(degree + 1):
        count = (degree - l) // 2 + 1
        c = 4 * np.pi / (2 * l + 1)
        r, dr = sonine_radial(x, l, count)
        dpsi = dr + x * r
        outer = c * w * x**2 * np.pi**-1.5
        blk = -np.einsum("x,kx,qx->kq", outer * 0.5 * d_perp * l * (l + 1) / x**2, r, r)
        if not pitch_angle_only:
            blk -= np.einsum("x,kx,qx->kq", outer * 0.5 * d_par, dpsi, dpsi)
            blk += np.einsum("x,kx,qx->kq", outer * drift, dpsi, r)
        idx = np.flatnonzero(labels == l)
        test[np.ix_(idx, idx)] = blk
        if exact:
            span = np.minimum(x, s * extent)[:, None]
            inner = span * t[None, :]
            below = perturbed(inner, l, count) * ((inner / x[:, None]) ** (l + 1) * inner * span)
            t1 = np.einsum("qxt,t->qx", below, wt)
            t2 = np.einsum("qxt,xt,t->qx", below, inner**2, wt)
            outer_pts = x[:, None] + v[None, :]
            above = perturbed(outer_pts, l, count) * ((x[:, None] / outer_pts) ** l * outer_pts)
            t3 = np.einsum("qxv,v->qx", above, wv)
            t4 = np.einsum("qxv,xv,v->qx", above, outer_pts**2, wv)
            odd, even = 1.0 / (2 * l - 1), (l + 1) * (l + 2) / (2 * l + 3)
            src = 4 * np.pi * mu * perturbed(x, l, count) + c * (
                -2 * (t1 + t3) + 2 * (mu - 1) * (l * t3 - (l + 1) * t1)
                + 2 * (even * (t2 + x**2 * t3) - l * (l - 1) * odd * (x**2 * t1 + t4)))
            field[np.ix_(idx, idx)] = np.einsum("x,kx,qx->kq", outer * np.exp(-0.5 * x**2), r, src)
    return test, field


def sugama_blocks(labels, degree, mu, tau):
    modes = (int(np.flatnonzero(labels == 1)[0]), 1)  # (l=1,k=0), (l=0,k=1)

    def tilted(mu_, tau_):
        test = landau_blocks(labels, degree, mu_, tau_, False)[0]
        chi2 = tau_ / mu_
        scale = np.ones(labels.size)
        scale[list(modes)] = np.sqrt((tau_ + chi2) / (1 + chi2))
        return scale[:, None] * test * scale

    test, back = tilted(mu, tau), tilted(1 / mu, 1 / tau)
    field = np.zeros_like(test)
    for mode, weight in zip(modes, (tau, np.sqrt(mu * tau))):
        field -= weight * np.outer(test[:, mode], back[:, mode]) / test[mode, mode]
    return test, field


def pair_matrices(pmax, jmax, mu, tau, model):
    T, labels = transform(pmax, jmax)
    degree = pmax + 2 * jmax
    if model == "LD":
        test, field = landau_blocks(labels, degree, mu, tau, True)
    elif model == "LR":
        test = landau_blocks(labels, degree, mu, tau, False, pitch_angle_only=True)[0]
        field = np.zeros_like(test)
    else:
        test, field = sugama_blocks(labels, degree, mu, tau)
        if model == "IS":
            exact_test, exact_field = landau_blocks(labels, degree, mu, tau, True)
            plane = np.zeros(labels.size)
            first = int(np.flatnonzero(labels == 1)[0])
            plane[first:first + min(2, int(np.sum(labels == 1)))] = 1.0
            test = test + plane[:, None] * (exact_test - test) * plane
            field = field + plane[:, None] * (exact_field - field) * plane
    return NU_NORM * T @ test @ T.T, NU_NORM * T @ field @ T.T


def main():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures",
                        "coulomb_matrices_ref.txt")
    with open(path, "w") as out:
        out.write(f"{len(CASES)}\n")
        for pmax, jmax, mu, tau, model in CASES:
            test, field = pair_matrices(pmax, jmax, mu, tau, model)
            out.write(f"{model} {pmax} {jmax} {mu:.17e} {tau:.17e}\n")
            for matrix in (test, field):
                for row in matrix:
                    out.write(" ".join(f"{v:.17e}" for v in row) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
