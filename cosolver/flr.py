"""Finite Larmor radius part of the test operators.

The test part of a Fokker-Planck operator is local in velocity,
C^T f = d/dv . [D . d/dv f + ...] with D = D_par vv/v^2 + D_perp (1 - vv/v^2).
Acting on e^{-i k.rho} h and gyro-averaged with e^{+i k.rho}, every derivative
becomes d/dv - i kappa with kappa = k x b/Omega a constant vector (|kappa| = b_a
in thermal units). The terms linear in kappa gyro-average to zero, the friction
included, and what remains is the drift-kinetic operator plus

    R_perp h = -<kappa . D . kappa> h
             = -(b_a^2/2) [D_perp (1 + xi^2) + D_par (1 - xi^2)] h,

the classical diffusion term (Frei et al. 2021, eq 3.72). Hence, exactly,

    C_test(k_perp) = C_test(0) + b_a^2 R2

with R2 the Hermite-Laguerre matrix of -(1/2) [D_perp (1 + xi^2) + D_par (1 - xi^2)].
"""
import numpy as np
from scipy.special import roots_legendre

from .basis import hermite_laguerre
from .dk import NU_NORM, diffusion_coefficients
from .gyro import speed_grid


def weighted_gram(pmax, jmax, v, w, even, quadratic):
    """Matrix of int d^3v F_M HL_pj HL_p'j' [even(v) + quadratic(v) xi^2].

    v, w: rule on the speed axis; even, quadratic: arrays on v.
    """
    degree = pmax + 2 * jmax
    xi, w_xi = roots_legendre(degree + 2)  # exact for the polynomial in xi
    s_par = v[:, None] * xi[None, :]
    perp2 = v[:, None] ** 2 * (1.0 - xi[None, :] ** 2)
    hl = hermite_laguerre(s_par, perp2, pmax, jmax) * np.exp(-0.5 * v**2)[None, :, None]
    weight = (2.0 / np.sqrt(np.pi) * (w * v**2)[:, None] * w_xi[None, :]
              * (even[:, None] + quadratic[:, None] * xi[None, :] ** 2))
    flat = hl.reshape(hl.shape[0], -1)
    return (flat * weight.ravel()) @ flat.T


def flr_matrix(pmax, jmax, mu, tau, pitch_angle_only=False):
    """R2 of species a colliding on b (mu = m_a/m_b, tau = T_a/T_b), per unit nu_ab."""
    fine = min(1.0, np.sqrt(mu / tau))
    v, w = speed_grid(pmax + 2 * jmax, fine=fine)
    d_par, d_perp = diffusion_coefficients(v, mu, tau)  # D = d/2 per unit vnewk
    if pitch_angle_only:
        d_par = np.zeros_like(d_par)
    return NU_NORM * weighted_gram(pmax, jmax, v, w, -0.25 * (d_perp + d_par),
                                   -0.25 * (d_perp - d_par))
