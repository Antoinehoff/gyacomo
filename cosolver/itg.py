"""Local linear ITG gyro-moment hierarchy (validation tool).

Eigenvalue problem of Frei, Hoffmann & Ricci, J. Plasma Phys. 88 (2022), eqs
2.14-2.19: one kinetic ion species, adiabatic electrons, shearless local limit
with a single (k_par, k_perp). Units: t in L_N/c_s, k_perp in 1/rho_s, k_par in
1/L_N, nu = nu_ii L_N/c_s. tau = T_i/T_e, q = 1, eta = L_N/L_T,
rb = L_N/L_B (0: slab), b = k_perp sqrt(2 tau).

The collision term is nu C n with C a like-species matrix of this package
(per unit nu_ii) acting on the non-adiabatic moments
n^{pj} = N^{pj} + (q/tau) K_j phi delta_p0. With gyrocentre = True it is
nu C N: the drift-kinetic limit, where K_j -> delta_j0 in the collision term and
C annihilates the density.
"""
import numpy as np

from .dougherty import kernels


def hierarchy_matrix(pmax, jmax, kperp, kpar, eta, rb=0.0, tau=1.0, q=1.0, nu=0.0,
                     collision=None, gyrocentre=False):
    """A with dN/dt = A N, N^{pj} in the order bar(p, j) = (jmax+1) p + j."""
    size = (pmax + 1) * (jmax + 1)
    kern = kernels(kperp * np.sqrt(2.0 * tau), jmax + 1)

    def K(j):
        return kern[j + 1]  # K_{-1} = 0

    def bar(p, j):
        return (jmax + 1) * p + j

    omega_star, omega_b = kperp, kperp * rb
    A = np.zeros((size, size), dtype=complex)
    drive = np.zeros(size, dtype=complex)      # (F - F_B) phi
    adiabatic = np.zeros(size)                 # n = N + adiabatic phi
    for p in range(pmax + 1):
        for j in range(jmax + 1):
            row = bar(p, j)
            # parallel streaming
            if p + 1 <= pmax:
                A[row, bar(p + 1, j)] += -1j * kpar * np.sqrt(tau) * np.sqrt(p + 1)
            if p >= 1:
                A[row, bar(p - 1, j)] += -1j * kpar * np.sqrt(tau) * np.sqrt(p)
            # magnetic drifts
            drift = -1j * tau / q * omega_b
            if p + 2 <= pmax:
                A[row, bar(p + 2, j)] += drift * np.sqrt((p + 1) * (p + 2))
            A[row, row] += drift * (2 * p + 1)
            if p >= 2:
                A[row, bar(p - 2, j)] += drift * np.sqrt(p * (p - 1))
            A[row, row] += drift * (2 * j + 1)
            if j >= 1:
                A[row, bar(p, j - 1)] += -drift * j
            if j + 1 <= jmax:
                A[row, bar(p, j + 1)] += -drift * (j + 1)
            # drive by the gradients and by phi
            if p == 0:
                drive[row] += 1j * omega_star * (K(j) + eta * (2 * j * K(j) - j * K(j - 1)
                                                               - (j + 1) * K(j + 1)))
                drive[row] -= 1j * omega_b * (2 * (j + 1) * K(j) - j * K(j - 1)
                                              - (j + 1) * K(j + 1))
                adiabatic[row] = q / tau * K(j)
            if p == 1:
                drive[row] -= 1j * kpar * K(j) / np.sqrt(tau)
            if p == 2:
                drive[row] += 1j * omega_star * eta * K(j) / np.sqrt(2.0)
                drive[row] -= 1j * omega_b * K(j) * np.sqrt(2.0)
    # quasineutrality truncated at jmax (eq 2.19)
    k0 = np.array([K(j) for j in range(jmax + 1)])
    poisson = np.zeros(size)
    poisson[: jmax + 1] = q * k0 / (1.0 + q * q / tau * (1.0 - np.sum(k0**2)))
    A += np.outer(drive, poisson)
    if collision is not None and nu != 0.0:
        if gyrocentre:
            A += nu * collision
        else:
            A += nu * collision @ (np.eye(size) + np.outer(adiabatic, poisson))
    return A


def growth(pmax, jmax, kperp, kpar, eta, **options):
    """Complex frequency omega = omega_r + i gamma of the most unstable mode.

    Convention exp(-i omega t): omega = i lambda for the eigenvalue lambda of A.
    """
    eig = np.linalg.eigvals(hierarchy_matrix(pmax, jmax, kperp, kpar, eta, **options))
    lam = eig[np.argmax(eig.real)]
    return 1j * lam
