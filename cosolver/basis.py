"""Velocity-space basis functions.

Velocities are in units of v_ta = sqrt(2 T_a/m_a): s_par = v_par/v_ta,
x = v_perp^2/v_ta^2, s^2 = s_par^2 + x, xi = s_par/s.

Hermite-Laguerre functions: HL_pj = H_p(s_par)/sqrt(2^p p!) L_j(x), orthonormal
with the weight exp(-s_par^2 - x)/sqrt(pi) ds_par dx. Flat index (0-based)
bar(p, j) = (J+1) p + j, as in GYACOMO.
"""
import numpy as np
from scipy.special import gammaln, roots_genlaguerre, roots_hermite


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


def hermite_laguerre(s_par, x, pmax, jmax):
    """HL_pj on the points (s_par, x), shape ((pmax+1)(jmax+1),) + points."""
    s_par, x = np.broadcast_arrays(s_par, x)
    hl = hermite(s_par, pmax + 1)[:, None] * laguerre(x, jmax + 1)[None]
    return hl.reshape(((pmax + 1) * (jmax + 1),) + s_par.shape)


def sonine_norm(l, k):
    """Norm of the Legendre-Sonine functions v^l P_l(xi) L_k^(l+1/2)(v^2)."""
    return np.exp(0.5 * (0.5 * np.log(np.pi) + np.log(2 * l + 1) + gammaln(k + 1)
                         - np.log(2.0) - gammaln(k + l + 1.5)))


def transform(pmax, jmax):
    """T[a, b] = <HL_a, LS_b> and the Legendre index of every LS function.

    The Hermite-Laguerre box p <= pmax, j <= jmax is contained in the span of
    the Legendre-Sonine functions of degree l + 2k <= pmax + 2 jmax, so the
    Gauss-Hermite x Gauss-Laguerre rule below is exact.
    """
    degree = pmax + 2 * jmax
    t, wt = roots_hermite(degree + 2)
    y, wy = roots_genlaguerre(degree + 2, 0.0)
    par, perp = np.meshgrid(t, y, indexing="ij")
    weight = np.outer(wt, wy) / np.sqrt(np.pi)
    hl = hermite_laguerre(par, perp, pmax, jmax)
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
