"""Gyrokinetic linearized Landau (Coulomb) operator.

Test part: the drift-kinetic matrix plus the classical diffusion term,
C_test(k_perp) = C_test(0) + b_a^2 R2 (flr.py).

Field part: with the Jacobi-Anger expansion of e^{-i k.rho} and the isotropy of
the operator (gyro.py),

    C_field[pj, p'j'] = 2 pi sum_{m>=0} a_m sum_{l>=m}
        int x^2 dx A^a_{pj,lm}(x) F_Ma(x) S_l[F_Mb A^b_{p'j',lm}](x),

S_l the multipole Rosenbluth operator of rosenbluth.py. A^a carries J_m(b_a x_perp)
and A^b carries J_m(b_b u_perp), u = x v_ta/v_tb; the charges enter through the
signs of b_a and b_b. The sums over l and m converge super-exponentially once
l exceeds the polynomial degree plus |b| times the thermal extent; they are
truncated when the remaining terms fall below a tolerance.
"""
import numpy as np

from .basis import transform
from .dk import NU_NORM, landau_blocks
from .flr import flr_matrix
from .gyro import Projector, xi_order
from .rosenbluth import FieldOperator, PanelGrid, panel_edges
from .species import mass_ratio, temperature_ratio


def harmonic_cutoff(degree, b):
    """Largest Legendre index carrying the Bessel-weighted functions of this degree."""
    return int(degree + 12 + abs(b) * (np.sqrt(2.0 * degree + 3.0) + 3.0))


def merged_edges(edges, extra, extent):
    """Union of two sets of panel edges on [0, extent], without slivers."""
    merged = np.unique(np.concatenate([edges, extra[extra < extent]]))
    keep = np.ones(merged.size, dtype=bool)
    last = merged[0]
    for i in range(1, merged.size - 1):
        if merged[i] - last < 0.05 * (merged[i + 1] - last):
            keep[i] = False
        else:
            last = merged[i]
    return merged[keep]


class LandauPair:
    """Test and field matrices of the Landau operator for species a on b."""

    def __init__(self, pmax, jmax, a, b, tolerance=1.0e-11):
        self.pmax, self.jmax, self.a, self.b = pmax, jmax, a, b
        self.mu, self.tau = mass_ratio(a, b), temperature_ratio(a, b)
        self.s = np.sqrt(self.mu / self.tau)        # v_tb/v_ta
        self.tolerance = tolerance
        self.degree = pmax + 2 * jmax
        T, labels = transform(pmax, jmax)
        test, field = landau_blocks(labels, self.degree, self.mu, self.tau, True)
        self.base = NU_NORM * T @ test @ T.T
        self.dk_field = NU_NORM * T @ field @ T.T
        self.flr = flr_matrix(pmax, jmax, self.mu, self.tau)
        self.info = {}

    def matrices(self, kperp):
        """(test, field) at k_perp in rho_s units, per unit nu_ab."""
        b_a, b_b = float(self.a.larmor(kperp)), float(self.b.larmor(kperp))
        test = self.base + b_a**2 * self.flr
        if kperp == 0.0:
            return test, self.dk_field
        return test, self.field(b_a, b_b)

    def grids(self, b_a, b_b):
        """Speed grid of a (thermal units of a) and panel grid of b (units of b)."""
        s, extent = self.s, np.sqrt(4.0 * self.degree + 120.0)
        scale_b = min(1.0, np.pi / max(abs(b_b), 1e-300))
        grid_b = PanelGrid(panel_edges(extent, scale_b, min(scale_b, 1.0 / s)))
        scale_a = min(1.0, np.pi / max(abs(b_a), 1e-300))
        edges_a = panel_edges(extent, scale_a, min(scale_a, s))
        # the potentials of f_b vary on the scales of f_b: resolve them on the grid of a
        grid_a = PanelGrid(merged_edges(edges_a, grid_b.edges * s, edges_a[-1]))
        return grid_a, grid_b

    def field(self, b_a, b_b, lmax=None, mmax=None):
        """Field matrix at the signed Larmor arguments b_a and b_b."""
        s, degree = self.s, self.degree
        grid_a, grid_b = self.grids(b_a, b_b)
        x, w = grid_a.nodes.ravel(), grid_a.weights.ravel()
        u = grid_b.nodes.ravel()
        if lmax is None:
            lmax = min(harmonic_cutoff(degree, b_a), harmonic_cutoff(degree, b_b))
        proj_a = Projector(self.pmax, self.jmax, x, xi_order(degree, lmax, b_a, x.max()))
        proj_b = Projector(self.pmax, self.jmax, u, xi_order(degree, lmax, b_b, u.max()))
        operator = FieldOperator(grid_b.scaled(s), x, self.mu)
        out_weight = 2.0 * np.pi * NU_NORM * w * x**2 * np.pi**-1.5 * np.exp(-0.5 * x**2)
        in_weight = np.pi**-1.5 / s**3 * np.exp(-0.5 * u**2)
        size = (self.pmax + 1) * (self.jmax + 1)
        field = np.zeros((size, size))
        m_limit = lmax if mmax is None else min(mmax, lmax)
        if b_a == 0.0 or b_b == 0.0:
            m_limit = 0
        small_m, last_m = 0, 0
        for m in range(m_limit + 1):
            a_m = 1.0 if m == 0 else 2.0
            part = np.zeros_like(field)
            tail = 0.0
            blocks_a = proj_a.components_by_parity(b_a, m, lmax)
            blocks_b = proj_b.components_by_parity(b_b, m, lmax)
            for rows, (ls, comp_a), (_, comp_b) in zip(proj_a.rows, blocks_a, blocks_b):
                shape_b = (rows.size, grid_b.n_panels, grid_b.order)
                block = np.zeros((rows.size, rows.size))
                for n, l in enumerate(ls):
                    g = (comp_b[n] * in_weight).reshape(shape_b)
                    term = (comp_a[n] * out_weight) @ operator.apply(int(l), g).T
                    block += term
                    if l >= lmax - 1:
                        tail = max(tail, a_m * np.abs(term).max())
                part[np.ix_(rows, rows)] = a_m * block
            field += part
            last_m = m
            scale = max(np.abs(field).max(), 1e-300)
            if tail > self.tolerance * scale and lmax < 4000:
                # the sum over l is not converged: start again with more harmonics
                return self.field(b_a, b_b, lmax=int(1.5 * lmax) + 8, mmax=mmax)
            small_m = small_m + 1 if np.abs(part).max() < self.tolerance * scale else 0
            if small_m >= 2:
                break
        self.info = dict(lmax=lmax, mmax=last_m, nodes_a=x.size, nodes_b=u.size)
        return field
