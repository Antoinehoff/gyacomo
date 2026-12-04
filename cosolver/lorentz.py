"""Gyrokinetic Lorentz operator: pitch-angle scattering with momentum conservation.

Particle-space form (velocities in thermal units; Helander & Sigmar 2002; Frei,
Hoffmann & Ricci, J. Plasma Phys. 88, 2022, eqs A1-A3):

    C^T f = -nu_D(v) L^2 f,                    L^2 Y_lm = l (l + 1) Y_lm,
    C^F f = F_M nu_D(v) v . A,   A = 6 int nu_D(v') v' f d^3v' / int F_M nu_D v^2 d^3v,

nu_D the deflection frequency on a Maxwellian background. The field part
restores the momentum; density and energy are conserved by C^T itself. It is a
like-species model: for a /= b only the test part is built.

At finite k_perp the test part gets the classical diffusion term b_a^2 R2 with
D_par = 0 (flr.py) and the field part its Bessel weights (gyro.rank_one).
"""
import numpy as np

from .basis import transform
from .dk import NU_NORM, diffusion_coefficients, landau_blocks
from .flr import flr_matrix
from .gyro import MomentVectors, rank_one, speed_grid
from .species import mass_ratio, temperature_ratio


class LorentzPair:
    """Test and field matrices of the Lorentz operator for species a on b."""

    def __init__(self, pmax, jmax, a, b):
        self.pmax, self.jmax, self.a, self.b = pmax, jmax, a, b
        self.mu, self.tau = mass_ratio(a, b), temperature_ratio(a, b)
        self.like = a == b
        T, labels = transform(pmax, jmax)
        base = landau_blocks(labels, pmax + 2 * jmax, self.mu, self.tau, False,
                             pitch_angle_only=True)[0]
        self.base = NU_NORM * T @ base @ T.T
        self.flr = flr_matrix(pmax, jmax, self.mu, self.tau, pitch_angle_only=True)
        v, w = speed_grid(8)
        maxwellian = 4.0 / np.sqrt(np.pi) * w * v**2 * np.exp(-(v**2))
        self.momentum_norm = 6.0 / np.sum(maxwellian * self.deflection(v) * v**2)

    def deflection(self, v):
        """nu_D(v) per unit vnewk: D_perp/v^2."""
        return 0.5 * diffusion_coefficients(v, self.mu, self.tau)[1] / v**2

    def matrices(self, kperp):
        """(test, field) at k_perp in rho_s units, per unit nu_ab."""
        b_a = float(self.a.larmor(kperp))
        test = self.base + b_a**2 * self.flr
        if not self.like:
            return test, np.zeros_like(test)
        vec = MomentVectors(self.pmax, self.jmax, b_a)

        def radial(v):
            return self.deflection(v) * v

        field = NU_NORM * self.momentum_norm * rank_one(vec, vec, 1, radial, radial)
        return test, field
