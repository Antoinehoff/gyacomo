"""Gyro-averaging engine: Bessel-weighted spherical-harmonic projections.

For a Fourier mode the distribution of species b at the particle position is
e^{-i k.rho_b} h_b, and the gyrokinetic operator is the gyro-average at fixed
gyrocentre of e^{+i k.rho_a} C[e^{-i k.rho_b} h_b]. With k.rho = z sin(theta),
z = b v_perp (b = k_perp v_t/Omega, signed with the charge), the Jacobi-Anger
expansion e^{-i z sin(theta)} = sum_m J_m(z) e^{-i m theta} turns a gyrotropic
function into gyro-harmonics, and an isotropic operator acts on the component
along Pbar_l^m(xi) e^{-i m theta} as a radial operator K_l that does not depend
on m. The matrix of the operator in the Hermite-Laguerre basis is then

    C[pj, p'j'] = 2 pi sum_{m>=0} a_m sum_{l>=m}
                  int v^2 dv A^a_{pj,lm}(v) K_l[B^b_{p'j',lm}](v),

    A_{pj,lm}(v) = int_{-1}^{1} dxi Pbar_l^m(xi) HL_pj(v xi, v^2 (1 - xi^2))
                                    J_m(b v sqrt(1 - xi^2)),

with a_0 = 1, a_m = 2 (the +-m harmonics contribute equally), Pbar_l^m the
associated Legendre functions orthonormal on [-1, 1], and B the same projection
for species b times its Maxwellian. J_m(-z) = (-1)^m J_m(z) carries the sign of
the charge.

Velocities are in thermal units of the species being projected.
"""
import numpy as np
from scipy.special import assoc_legendre_p_all, jv, roots_legendre

from .basis import hermite_laguerre
from .quadrature import composite_gauss


def speed_grid(degree, b=0.0, fine=1.0, order=16):
    """Composite Gauss rule on the speed axis for polynomial degree `degree`.

    The panels are no wider than half a period of the fastest Bessel
    oscillation, J_m(b v): pi/|b|.
    """
    extent = np.sqrt(4.0 * degree + 120.0)
    scale = min(1.0, np.pi / max(abs(b), 1e-300))
    return composite_gauss(extent, scale, min(fine, scale), order)


def xi_order(degree, lmax, b, extent):
    """Number of Gauss-Legendre nodes in xi for the projections up to lmax."""
    return int(np.ceil(0.5 * (degree + lmax + abs(b) * extent))) + 24


class Projector:
    """Projections A_{pj,lm}(v) of the Hermite-Laguerre functions of one species.

    The stored functions carry a factor e^{-v^2/2} (half of the Maxwellian
    weight), which keeps them of order one at every speed.

    HL_pj has the parity of p in xi and Pbar_l^m that of l + m, so A_{pj,lm}
    vanishes unless p + l + m is even, and the integral over xi is twice the
    one over [0, 1]: only the positive half of a symmetric Gauss-Legendre rule
    is used, and the rows are handled by parity of p.
    """

    def __init__(self, pmax, jmax, v, n_xi):
        self.pmax, self.jmax = pmax, jmax
        self.v = np.asarray(v, dtype=float)
        xi, w_xi = roots_legendre(n_xi + n_xi % 2)
        self.xi, self.w_xi = xi[xi > 0], 2.0 * w_xi[xi > 0]
        s_par = self.v[:, None] * self.xi[None, :]
        self.v_perp = self.v[:, None] * np.sqrt(1.0 - self.xi[None, :] ** 2)
        hl = (hermite_laguerre(s_par, self.v_perp**2, pmax, jmax)
              * np.exp(-0.5 * self.v**2)[None, :, None])
        self.size = hl.shape[0]
        p = np.repeat(np.arange(pmax + 1), jmax + 1)
        self.rows = [np.flatnonzero(p % 2 == parity) for parity in (0, 1)]
        self.hl = [hl[rows] for rows in self.rows]

    def components_by_parity(self, b, m, lmax):
        """For the rows with p even, then odd: (l values, A[l, rows, i] e^{-v_i^2/2}).

        Only the l >= m with p + l + m even are returned.
        """
        bessel = None if b == 0.0 else jv(m, b * self.v_perp)[None]
        legendre = assoc_legendre_p_all(lmax, m, self.xi, norm=True)[0][m:, m] * self.w_xi
        out = []
        for parity in (0, 1):
            ls = np.arange(m, lmax + 1)
            ls = ls[(ls + m + parity) % 2 == 0]
            rows = self.hl[parity]
            if ls.size == 0 or rows.shape[0] == 0 or (b == 0.0 and m > 0):
                out.append((ls, np.zeros((ls.size,) + rows.shape[:2])))
                continue
            weighted = rows if bessel is None else rows * bessel
            out.append((ls, np.tensordot(legendre[ls - m], weighted, axes=(1, 2))))
        return out

    def components(self, b, m, lmax):
        """A[l - m, pj, i] e^{-v_i^2/2} for l = m..lmax at the speeds v_i."""
        full = np.zeros((lmax - m + 1, self.size, self.v.size))
        for rows, (ls, values) in zip(self.rows, self.components_by_parity(b, m, lmax)):
            if ls.size:
                full[np.ix_(ls - m, rows)] = values
        return full


def maxwellian_moment(components, v, w, radial):
    """int d^3v F_M(v) radial(v) Pbar_l^m(xi) J_m HL_pj for one (l, m).

    components: A[pj, i] e^{-v_i^2/2} from Projector.components; F_M =
    pi^{-3/2} e^{-v^2}; the gyro-angle integral is done (factor 2 pi).
    """
    weight = 2.0 / np.sqrt(np.pi) * w * v**2 * np.exp(-0.5 * v**2) * radial
    return components @ weight


class MomentVectors:
    """Bessel-weighted moment vectors of one species at one k_perp.

    vector(l, m, radial)[pj] = int d^3v F_M radial(v) Pbar_l^m(xi) J_m(b v_perp) HL_pj,
    the building block of every finite-rank operator.
    """

    def __init__(self, pmax, jmax, b, lmax=1, fine=1.0):
        degree = pmax + 2 * jmax
        self.b = b
        self.v, self.w = speed_grid(degree, b, fine)
        n_xi = xi_order(degree, lmax, b, self.v.max())
        self.projector = Projector(pmax, jmax, self.v, n_xi)
        self.lmax = lmax
        self._components = {}

    def components(self, m):
        if m not in self._components:
            self._components[m] = self.projector.components(self.b, m, self.lmax)
        return self._components[m]

    def vector(self, l, m, radial):
        """radial: callable of the speed (thermal units) or an array on self.v."""
        values = radial(self.v) if callable(radial) else np.asarray(radial)
        return maxwellian_moment(self.components(m)[l - m], self.v, self.w, values)


def rank_one(vectors_a, vectors_b, l, out_radial, in_radial):
    """Gyro-averaged matrix of C[f] = F_Ma(v) U(v) int d^3v' W(v') P_l(cos g) f(v').

    cos g is the cosine of the angle between v and v'; U = out_radial is a
    function of v/v_ta and W = in_radial of v'/v_tb. vectors_a and vectors_b
    are the MomentVectors of the two species at the same k_perp, with their
    signed Larmor arguments.
    """
    total = 0.0
    for m in range(l + 1):
        a_m = 1.0 if m == 0 else 2.0
        total = total + a_m * 2.0 / (2 * l + 1) * np.outer(
            vectors_a.vector(l, m, out_radial), vectors_b.vector(l, m, in_radial))
    return total
