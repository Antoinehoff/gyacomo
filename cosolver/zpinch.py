"""Linear gyro-moment hierarchy in a Z-pinch (validation tool).

Eigenvalue problem of the linearized equations of Hoffmann, Frei & Ricci,
J. Plasma Phys. 89 (2023), eqs 2.14-2.20, the model GYACOMO solves with
geom = 'z-pinch', Nz = 1, kx = 0: kinetic ions and electrons, k_par = 0,
lengths in L_B = R, time in R/c_s, ky in 1/rho_s.

    d/dt N_a^{pj} = (tau_a/z_a) i ky [curvature and grad-B couplings of n_a]
                    - i ky phi [k_N K_j d_p0 + k_T K_j d_p2/sqrt(2)
                                + k_T (2j K_j - (j+1) K_{j+1} - j K_{j-1}) d_p0]
                    + sum_b nu_ab (C^T_ab n_a + C^F_ab n_b),

n_a^{pj} = N_a^{pj} + (z_a/tau_a) K_j phi d_p0 the non-adiabatic moments (kept
for j = jmax + 1, where N = 0, as GYACOMO does), phi from quasineutrality with
the kernel sums truncated at jmax. The collision
matrices are those of this package, applied as GYACOMO applies a matrix file:
nu_ab = nu for ions and nu tau_e^{3/2}/sigma_e for electrons.
"""
import numpy as np

from .dougherty import kernels


def species_blocks(pmax, jmax, ky, tau, z, k_n, k_t, larmor):
    """Collisionless operator on n, drive vector on phi, adiabatic vector, K_j."""
    size = (pmax + 1) * (jmax + 1)
    kern = kernels(larmor, jmax + 1)

    def K(j):
        return kern[j + 1]

    def bar(p, j):
        return (jmax + 1) * p + j

    M = np.zeros((size, size), dtype=complex)
    drive = np.zeros(size, dtype=complex)
    adiabatic = np.zeros(size)
    drift = 1j * ky * tau / z
    for p in range(pmax + 1):
        for j in range(jmax + 1):
            row = bar(p, j)
            if p + 2 <= pmax:
                M[row, bar(p + 2, j)] += drift * np.sqrt((p + 1) * (p + 2))
            M[row, row] += drift * (2 * p + 1 + 2 * j + 1)
            if p >= 2:
                M[row, bar(p - 2, j)] += drift * np.sqrt(p * (p - 1))
            if j + 1 <= jmax:
                M[row, bar(p, j + 1)] -= drift * (j + 1)
            elif p == 0:
                # N^{0,J+1} = 0 but its non-adiabatic part (z/tau) K_{J+1} phi is kept
                drive[row] -= drift * (j + 1) * z / tau * K(j + 1)
            if j >= 1:
                M[row, bar(p, j - 1)] -= drift * j
            if p == 0:
                drive[row] += -1j * ky * (k_n * K(j) + k_t * (2 * j * K(j) - (j + 1) * K(j + 1)
                                                             - j * K(j - 1)))
                adiabatic[row] = z / tau * K(j)
            if p == 2:
                drive[row] = -1j * ky * k_t * K(j) / np.sqrt(2.0)
    return M, drive, adiabatic, np.array([K(j) for j in range(jmax + 1)])


def hierarchy_matrix(pmax, jmax, ky, species, nu=0.0, collisions=None):
    """A with d/dt [N_1; N_2; ...] = A [N_1; N_2; ...].

    species: list of dicts with tau, sigma, q, k_N, k_T (GYACOMO's SPECIES
    namelist). collisions[(a, b)] = (test, field) matrices per unit nu_ab for
    the species indices a, b (missing pairs: no collisions).
    """
    size = (pmax + 1) * (jmax + 1)
    n_species = len(species)
    blocks, poisson_rhs, denominator = [], [], 0.0
    for s in species:
        larmor = ky * s["sigma"] * np.sqrt(2.0 * s["tau"])
        M, drive, adiabatic, k0 = species_blocks(pmax, jmax, ky, s["tau"], s["q"], s["k_N"],
                                                 s["k_T"], larmor)
        blocks.append((M, drive, adiabatic))
        row = np.zeros(size)
        row[: jmax + 1] = s["q"] * k0
        poisson_rhs.append(row)
        denominator += s["q"] ** 2 / s["tau"] * (1.0 - np.sum(k0**2))
    poisson = np.concatenate(poisson_rhs) / denominator      # phi = poisson . N
    total = n_species * size
    # n = to_nonadiabatic N
    to_nonadiabatic = np.eye(total)
    for a, (_, _, adiabatic) in enumerate(blocks):
        to_nonadiabatic[a * size:(a + 1) * size] += np.outer(adiabatic, poisson)
    on_n = np.zeros((total, total), dtype=complex)
    A = np.zeros((total, total), dtype=complex)
    for a, (M, drive, _) in enumerate(blocks):
        sl_a = slice(a * size, (a + 1) * size)
        on_n[sl_a, sl_a] += M
        A[sl_a] += np.outer(drive, poisson)
        if collisions and nu != 0.0:
            s = species[a]
            nu_a = nu * s["tau"] ** 1.5 / s["sigma"] if s["q"] < 0 else nu
            for b in range(n_species):
                if (a, b) not in collisions:
                    continue
                test, field = collisions[(a, b)]
                on_n[sl_a, sl_a] += nu_a * test
                on_n[sl_a, slice(b * size, (b + 1) * size)] += nu_a * field
    return A + on_n @ to_nonadiabatic


def growth_rate(pmax, jmax, ky, species, nu=0.0, collisions=None):
    """Largest growth rate and the frequency of that mode."""
    eig = np.linalg.eigvals(hierarchy_matrix(pmax, jmax, ky, species, nu, collisions))
    lam = eig[np.argmax(eig.real)]
    return lam.real, -lam.imag


def hydrogen(k_n, k_t, sigma_e=0.023338, tau_i=1.0):
    """Ions and electrons with the same gradients."""
    return [dict(tau=tau_i, sigma=1.0, q=1.0, k_N=k_n, k_T=k_t),
            dict(tau=1.0, sigma=sigma_e, q=-1.0, k_N=k_n, k_T=k_t)]
