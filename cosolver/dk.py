"""Drift-kinetic (k_perp = 0) pair matrices.

Same construction as src/coulomb_matrices_mod.f90 and
unit/coulomb_matrices_reference.py: the Hermite-Laguerre box is mapped onto
Legendre-Sonine functions, where the operator is block diagonal in the Legendre
index l; test part with the Maxwellian Rosenbluth potentials of species b,
field part with the multipole Rosenbluth potentials of the perturbation of
species b; C = NU_NORM T B T^T.

mu = m_a/m_b, tau = T_a/T_b. Matrices are per unit nu_ab in the normalization
of Frei et al., J. Plasma Phys. 87 (2021), i.e. half the frequency vnewk of
nu_D(v) = vnewk [erf(x_b) - G(x_b)]/x_a^3.
"""
import numpy as np
from scipy.special import erf, roots_legendre

from .basis import laguerre, sonine_norm, transform
from .quadrature import composite_gauss

NU_NORM = 2.0  # the quadratures are per unit vnewk; nu_ab(Frei) = vnewk/2

DK_MODELS = ("LD", "SG", "IS", "LR")


def chandrasekhar(y):
    """G(y) = [erf(y) - y erf'(y)]/(2 y^2)."""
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


def diffusion_coefficients(x, mu, tau):
    """d_par(x), d_perp(x) of the test operator (per unit vnewk), x = v/v_ta."""
    s = np.sqrt(mu / tau)  # v_tb/v_ta
    chandra = chandrasekhar(x / s)
    return 2 * chandra / x, (erf(x / s) - chandra) / x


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
    """Test and field blocks in the Legendre-Sonine basis (per unit vnewk).

    exact = .true.: linearized Landau operator (friction for T_a /= T_b and
    field part included). exact = .false.: the self-adjoint test part used by
    the Sugama model, no field part.
    """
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
    """Sugama (2009) test and field blocks in the Legendre-Sonine basis."""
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


def improved_plane(labels):
    """Indices of the Legendre-Sonine functions (l = 1, k = 0, 1): momentum and heat flux."""
    first = int(np.flatnonzero(labels == 1)[0])
    return np.arange(first, first + min(2, int(np.sum(labels == 1))))


def improved_sugama_blocks(labels, degree, mu, tau):
    """Improved Sugama (Sugama et al. 2019) blocks in the Legendre-Sonine basis:
    the Sugama operator with the Landau matrix elements in the l = 1, k <= 1 plane."""
    test, field = sugama_blocks(labels, degree, mu, tau)
    exact_test, exact_field = landau_blocks(labels, degree, mu, tau, True)
    plane = np.ix_(improved_plane(labels), improved_plane(labels))
    test[plane] = exact_test[plane]
    field[plane] = exact_field[plane]
    return test, field


def pair_matrices(pmax, jmax, mu, tau, model):
    """Test and field matrices of species a colliding on b, Hermite-Laguerre basis.

    model: 'LD' linearized Landau, 'SG' Sugama, 'IS' improved Sugama (exact
    Landau elements in the l = 1, k <= 1 plane), 'LR' pitch-angle scattering
    (test part only).
    """
    T, labels = transform(pmax, jmax)
    degree = pmax + 2 * jmax
    if model == "LD":
        test, field = landau_blocks(labels, degree, mu, tau, True)
    elif model == "LR":
        test = landau_blocks(labels, degree, mu, tau, False, pitch_angle_only=True)[0]
        field = np.zeros_like(test)
    elif model == "SG":
        test, field = sugama_blocks(labels, degree, mu, tau)
    elif model == "IS":
        test, field = improved_sugama_blocks(labels, degree, mu, tau)
    else:
        raise ValueError(f"unknown drift-kinetic model {model!r}")
    return NU_NORM * T @ test @ T.T, NU_NORM * T @ field @ T.T
