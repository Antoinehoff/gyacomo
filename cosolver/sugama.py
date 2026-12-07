"""Gyrokinetic Sugama operator (Sugama, Watanabe & Nunami, Phys. Plasmas 16, 2009).

Particle-space form used here (velocities in thermal units, per unit of the
frequency vnewk of dk.py; chi = v_ta/v_tb, theta = sqrt((tau + chi^2)/(1 + chi^2)),
tau = T_a/T_b):

  C^S_ab f = d/dv . [F_Ma D . d/dv (f/F_Ma)]       pitch-angle scattering and
                                                   energy diffusion on Maxwellian b,
  C^T_ab   = Q C^S_ab Q,  Q = 1 + (theta_ab - 1) P,
             P the projector on the four functions F_Ma {sqrt(2) v, sqrt(2/3)(v^2 - 3/2)},
  C^F_ab f_b = - sum_modes w_mode C^T_ab(F_Ma e_mode) <e_mode, C^T_ba f_b>
               / <e_mode, C^T_ab(F_Ma e_mode)>,    w = tau (momentum), sqrt(mu tau) (energy).

For T_a = T_b, Q = 1 and C^T is the test part of the Landau operator. The same
construction in the Legendre-Sonine basis is dk.sugama_blocks; the k_perp = 0
matrices built here must reproduce it, which pins every coefficient.

Everything beyond C^S has finite rank, in the l = 1 (momentum) and l = 0
(energy) harmonics, with radial functions known in closed form:

  C^S(F_M v)   = -2 (1 + chi^2) [G(chi v)/v] F_M v,
  C^S(F_M v^2) = [2 chi erf'(chi v) - 4 v G(chi v)] F_M,

G the Chandrasekhar function. At finite k_perp these pieces get Bessel weights
(gyro.rank_one), and C^S gets the classical diffusion term b_a^2 R2 (flr.py).
"""
import numpy as np

from .basis import laguerre, sonine_norm, transform
from .dk import NU_NORM, chandrasekhar, improved_plane, landau_blocks, sugama_blocks
from .flr import flr_matrix
from .gyro import MomentVectors, rank_one, speed_grid
from .series import sonine_labels
from .species import mass_ratio, temperature_ratio

NORM0 = np.sqrt(2.0 / 3.0)  # sqrt(2/3) (v^2 - 3/2) has unit norm with the Maxwellian weight


def momentum_function(v, chi):
    """c1(v): C^S(F_M v_i) = c1(v) F_M v_i."""
    return -2.0 * (1.0 + chi**2) * chandrasekhar(chi * v) / v


def energy_function(v, chi):
    """c0(v): C^S(F_M v^2) = c0(v) F_M."""
    return (4.0 * chi / np.sqrt(np.pi) * np.exp(-((chi * v) ** 2))
            - 4.0 * v * chandrasekhar(chi * v))


class Coefficients:
    """Scalars and radial functions of the Sugama terms of a colliding on b."""

    def __init__(self, mu, tau):
        self.mu, self.tau = mu, tau
        self.chi = np.sqrt(tau / mu)
        self.theta = np.sqrt((tau + self.chi**2) / (1.0 + self.chi**2))
        v, w = speed_grid(8, fine=min(1.0, 1.0 / self.chi))
        maxwellian = 4.0 / np.sqrt(np.pi) * w * v**2 * np.exp(-(v**2))
        # diagonal elements of C^S on the normalized momentum and energy functions
        self.t1 = 2.0 / 3.0 * np.sum(maxwellian * v**2 * momentum_function(v, self.chi))
        self.t0 = NORM0**2 * np.sum(maxwellian * (v**2 - 1.5) * energy_function(v, self.chi))

    def c1(self, v):
        return momentum_function(v, self.chi)

    def c0(self, v):
        return energy_function(v, self.chi)

    def tilted_momentum(self, v):
        """Radial part of C^T(F_M sqrt(2) v_i)/(theta sqrt(2) F_M v_i) times v."""
        return (self.c1(v) + (self.theta - 1.0) * self.t1) * v

    def tilted_energy(self, v):
        """C^T(F_M sqrt(2/3)(v^2 - 3/2))/(theta sqrt(2/3) F_M)."""
        return self.c0(v) + (self.theta - 1.0) * self.t0 * (v**2 - 1.5)


def speed(v):
    return v


def energy(v):
    return v**2 - 1.5


class SugamaPair:
    """Test and field matrices of the Sugama operator for species a on b."""

    def __init__(self, pmax, jmax, a, b):
        self.pmax, self.jmax, self.a, self.b = pmax, jmax, a, b
        mu, tau = mass_ratio(a, b), temperature_ratio(a, b)
        self.ab, self.ba = Coefficients(mu, tau), Coefficients(1.0 / mu, 1.0 / tau)
        self.weights = (tau, np.sqrt(mu * tau))  # momentum, energy
        T, labels = transform(pmax, jmax)
        base = landau_blocks(labels, pmax + 2 * jmax, mu, tau, False)[0]
        self.base = NU_NORM * T @ base @ T.T
        self.flr = flr_matrix(pmax, jmax, mu, tau)

    def vectors(self, kperp):
        """Signed Larmor argument of a and the Bessel-weighted moment vectors of a and b."""
        b_a, b_b = float(self.a.larmor(kperp)), float(self.b.larmor(kperp))
        vec_a = MomentVectors(self.pmax, self.jmax, b_a, fine=min(1.0, 1.0 / self.ab.chi))
        vec_b = MomentVectors(self.pmax, self.jmax, b_b, fine=min(1.0, 1.0 / self.ba.chi))
        return b_a, vec_a, vec_b

    def matrices(self, kperp):
        """(test, field) at k_perp in rho_s units, per unit nu_ab."""
        return self.assemble(*self.vectors(kperp))

    def assemble(self, b_a, vec_a, vec_b):
        ab, ba = self.ab, self.ba
        test = self.base + b_a**2 * self.flr
        if ab.theta != 1.0:
            d = ab.theta - 1.0
            # Q C^S Q - C^S = d (P C^S + C^S P) + d^2 P C^S P
            tilt = d * (rank_one(vec_a, vec_a, 1, lambda v: 2.0 * ab.c1(v) * v, speed)
                        + rank_one(vec_a, vec_a, 1, lambda v: 2.0 * v, lambda v: ab.c1(v) * v)
                        + NORM0**2 * (rank_one(vec_a, vec_a, 0, ab.c0, energy)
                                      + rank_one(vec_a, vec_a, 0, energy, ab.c0)))
            tilt += d**2 * (rank_one(vec_a, vec_a, 1, lambda v: 2.0 * ab.t1 * v, speed)
                            + NORM0**2 * ab.t0 * rank_one(vec_a, vec_a, 0, energy, energy))
            test = test + NU_NORM * tilt
        w1, w0 = self.weights
        ratio = ba.theta / ab.theta
        field = (-w1 * ratio / ab.t1 * 2.0
                 * rank_one(vec_a, vec_b, 1, ab.tilted_momentum, ba.tilted_momentum)
                 - w0 * ratio / ab.t0 * NORM0**2
                 * rank_one(vec_a, vec_b, 0, ab.tilted_energy, ba.tilted_energy))
        return test, NU_NORM * field


class ImprovedSugamaPair(SugamaPair):
    """Improved Sugama operator (Sugama et al., Phys. Plasmas 26, 102108, 2019).

    The Sugama operator plus a correction that makes its matrix elements in the
    plane of the functions F_M v L_k^(3/2)(v^2), k = 0, 1 (momentum and heat
    flux, all three components of v) those of the linearized Landau operator:

        C^IS = C^S + P_a (C^L - C^S) P_b,

    P the projector on that plane. This is the operator GYACOMO builds in its
    drift-kinetic form (collision_model = 'IS', src/coulomb_matrices_mod.f90).
    The correction has finite rank in the l = 1 harmonic with polynomial radial
    functions, and gets its Bessel weights from gyro.rank_one like the other
    Sugama terms. As in GYACOMO, k = 1 is left out when the Hermite-Laguerre
    box does not hold it (P + 2 J < 3).
    """

    def __init__(self, pmax, jmax, a, b):
        super().__init__(pmax, jmax, a, b)
        mu, tau = self.ab.mu, self.ab.tau
        labels = sonine_labels(3)       # holds (l = 1, k = 0, 1); the elements do not depend on it
        plane = improved_plane(labels)[: max(0, min(2, (pmax + 2 * jmax + 1) // 2))]
        plane = np.ix_(plane, plane)
        sugama = sugama_blocks(labels, 3, mu, tau)
        landau = landau_blocks(labels, 3, mu, tau, True)
        self.delta_test = (landau[0] - sugama[0])[plane]
        self.delta_field = (landau[1] - sugama[1])[plane]

    @staticmethod
    def plane_function(k):
        """Radial part of the normalized function N_1k v L_k^(3/2)(v^2)."""
        return lambda v: sonine_norm(1, k) * v * laguerre(v**2, k + 1, 1.5)[k]

    def assemble(self, b_a, vec_a, vec_b):
        test, field = super().assemble(b_a, vec_a, vec_b)
        test, field = test.copy(), field.copy()
        for k in range(self.delta_test.shape[0]):
            for q in range(self.delta_test.shape[1]):
                out, into = self.plane_function(k), self.plane_function(q)
                test += NU_NORM * self.delta_test[k, q] * rank_one(vec_a, vec_a, 1, out, into)
                field += NU_NORM * self.delta_field[k, q] * rank_one(vec_a, vec_b, 1, out, into)
        return test, field
