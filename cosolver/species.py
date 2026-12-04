"""Species parameters in GYACOMO's normalization."""
from dataclasses import dataclass, replace

import numpy as np


@dataclass(frozen=True)
class Species:
    """sigma = sqrt(m_a/m_i), tau = T_a/T_e, q = charge in units of e (+-1)."""
    name: str
    sigma: float
    tau: float
    q: float
    larmor_scale: float = None   # overrides sigma sqrt(2 tau) in larmor(), see with_larmor_of

    @property
    def letter(self):
        return self.name[0]

    def with_larmor_of(self, other):
        """Same species, but gyrating with the Larmor radius of `other`.

        Not physical: it reproduces matrix files in which the like-species
        matrix of one species was stored for the other one at the same k_perp.
        """
        return replace(self, larmor_scale=other.sigma * (2.0 * other.tau) ** 0.5)

    def larmor(self, kperp):
        """Signed Larmor argument b_a = k_perp v_ta/Omega_a, k_perp in rho_s units.

        GYACOMO's kernels use (b_a/2)^2 = k_perp^2 sigma_a^2 tau_a/2, without
        any charge factor, so |q| = 1 is assumed; the sign of the charge is the
        sense of gyration.
        """
        scale = self.larmor_scale
        if scale is None:
            scale = self.sigma * np.sqrt(2.0 * self.tau)
        return np.sign(self.q) * np.asarray(kperp) * scale


def electron_ion(sigma_e=0.023338, tau_i=1.0):
    """The (electrons, ions) pair GYACOMO accepts: T_e and m_i are the references."""
    return Species("electrons", sigma_e, 1.0, -1.0), Species("ions", 1.0, tau_i, 1.0)


def mass_ratio(a, b):
    """m_a/m_b."""
    return (a.sigma / b.sigma) ** 2


def temperature_ratio(a, b):
    """T_a/T_b."""
    return a.tau / b.tau
