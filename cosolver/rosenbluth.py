"""Radial part of the field operator of the linearized Landau operator.

For a perturbation of species b with the angular dependence of a spherical
harmonic of degree l, f_b = g(v) Y_lm, the field part of the linearized Landau
operator of species a on b is C^F[f_b] = F_Ma(v) S_l[g](v) Y_lm with (velocities
in units of v_ta, per unit of the frequency vnewk of dk.py, mu = m_a/m_b)

    S_l[g](x) = 4 pi mu g(x) + c_l { -2 (t1 + t3) + 2 (mu - 1) (l t3 - (l + 1) t1)
                + 2 [e_l (t2 + x^2 t3) - l (l - 1) o_l (x^2 t1 + t4)] },

    t1 = int_0^x g (y/x)^(l+1) y dy,      t2 = int_0^x g (y/x)^(l+1) y^3 dy,
    t3 = int_x^oo g (x/y)^l y dy,         t4 = int_x^oo g (x/y)^l y^3 dy,

c_l = 4 pi/(2l + 1), o_l = 1/(2l - 1), e_l = (l + 1)(l + 2)/(2l + 3): the
multipole expansion of the Rosenbluth potentials of f_b (same expression as in
dk.landau_blocks).

g is given by its values on the Gauss nodes of a panelled grid (PanelGrid) and
S_l[g] is returned at arbitrary points x. The kernels (y/x)^(l+1) and (x/y)^l
are peaked at y = x, more sharply than the node spacing when l is large, so
every integral over a panel or part of a panel is done on the polynomial
interpolant of g with Gauss rules on sub-intervals graded towards the peak;
the kernels are evaluated exactly at the sub-nodes, as exp(l log ratio).
"""
import numpy as np
from scipy.special import roots_legendre

GRADING = 5        # number of graded sub-intervals
RATIO = 4.0        # their ratio


class PanelGrid:
    """Composite Gauss-Legendre grid on [0, edges[-1]]: nodes[n, q], weights[n, q]."""

    def __init__(self, edges, order=16):
        self.edges = np.asarray(edges, dtype=float)
        self.order = order
        self.t, self.wt = roots_legendre(order)
        self.half = 0.5 * np.diff(self.edges)
        self.center = 0.5 * (self.edges[1:] + self.edges[:-1])
        self.nodes = self.center[:, None] + self.half[:, None] * self.t[None, :]
        self.weights = self.half[:, None] * self.wt[None, :]
        # barycentric weights of the Gauss nodes
        diff = self.t[:, None] - self.t[None, :]
        np.fill_diagonal(diff, 1.0)
        self.bary = 1.0 / np.prod(diff, axis=1)

    @property
    def n_panels(self):
        return self.half.size

    def scaled(self, factor):
        return PanelGrid(self.edges * factor, self.order)

    def interpolation(self, tau):
        """Lagrange interpolation matrix from the panel nodes to reference points tau.

        tau: array (...,) in [-1, 1]; returns (..., order).
        """
        tau = np.asarray(tau, dtype=float)
        diff = tau[..., None] - self.t
        exact = diff == 0.0
        diff = np.where(exact, 1.0, diff)
        terms = self.bary / diff
        out = terms / np.sum(terms, axis=-1, keepdims=True)
        hit = np.any(exact, axis=-1)
        if np.any(hit):
            out[hit] = exact[hit].astype(float)
        return out


def panel_edges(extent, scale, fine):
    """Edges of gyro.speed_grid / quadrature.composite_gauss."""
    return np.concatenate([[0.0], np.geomspace(1e-3 * fine, scale, 20)[:-1],
                           scale * np.arange(1, int(np.ceil(extent / scale - 1e-12)) + 1)])


def graded_rule(lower, upper, towards_upper, order=16):
    """Gauss rule on [lower, upper] graded towards one end (reference coordinates).

    lower, upper: arrays (...,); returns nodes and weights (..., GRADING * order).
    """
    t, wt = roots_legendre(order)
    length = upper - lower
    fractions = RATIO ** -np.arange(GRADING, dtype=float)      # 1, 1/4, ...
    # distances from the peak of the sub-interval ends
    far = fractions
    near = np.append(fractions[1:], 0.0)
    mid = 0.5 * (far + near)
    half = 0.5 * (far - near)
    dist = mid[:, None] + half[:, None] * t[None, :]           # (GRADING, order)
    weight = half[:, None] * wt[None, :]
    dist = dist.reshape(-1)
    weight = weight.reshape(-1)
    if towards_upper:
        nodes = upper[..., None] - length[..., None] * dist
    else:
        nodes = lower[..., None] + length[..., None] * dist
    return nodes, length[..., None] * weight


def power_ratio(num, den, exponent):
    """(num/den)^exponent for 0 <= num <= den, with 0^0 = 1."""
    ratio = np.minimum(np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0), 1.0)
    if exponent == 0:
        return np.ones_like(ratio)
    with np.errstate(divide="ignore"):
        return np.where(ratio > 0, np.exp(exponent * np.log(np.where(ratio > 0, ratio, 1.0))), 0.0)


class FieldOperator:
    """S_l[g] at the points x for g given on the panel grid `grid` (same units)."""

    def __init__(self, grid, x, mu):
        self.grid, self.x, self.mu = grid, np.asarray(x, dtype=float), mu
        self._weights = {}
        edges = grid.edges
        n_p = grid.n_panels
        self.panel = np.searchsorted(edges, self.x, side="right") - 1   # panel of each x
        self.inside = self.panel < n_p
        n = np.where(self.inside, self.panel, n_p - 1)
        self.n = n
        tau = np.where(self.inside, (self.x - grid.center[n]) / grid.half[n], 1.0)
        tau = np.clip(tau, -1.0, 1.0)
        self.value = grid.interpolation(tau) * self.inside[:, None]        # g(x)
        minus, plus = -np.ones_like(tau), np.ones_like(tau)
        # partial panels: [e_n, x] graded towards x and [x, e_{n+1}] graded towards x
        sig, om = graded_rule(minus, tau, True, grid.order)
        self.in_y = grid.center[n][:, None] + grid.half[n][:, None] * sig
        self.in_w = grid.half[n][:, None] * om * self.inside[:, None]
        self.in_E = grid.interpolation(sig)
        sig, om = graded_rule(tau, plus, False, grid.order)
        self.out_y = grid.center[n][:, None] + grid.half[n][:, None] * sig
        self.out_w = grid.half[n][:, None] * om * self.inside[:, None]
        self.out_E = grid.interpolation(sig)
        # full panels: graded towards the upper edge (inner) or the lower edge (outer)
        one = np.ones(n_p)
        sig, om = graded_rule(-one, one, True, grid.order)
        self.full_in_y = grid.center[:, None] + grid.half[:, None] * sig
        self.full_in_w = grid.half[:, None] * om
        self.full_in_E = grid.interpolation(sig)
        sig, om = graded_rule(-one, one, False, grid.order)
        self.full_out_y = grid.center[:, None] + grid.half[:, None] * sig
        self.full_out_w = grid.half[:, None] * om
        self.full_out_E = grid.interpolation(sig)

    def weights(self, l):
        """Quadrature weights of the four integrals for the index l (cached)."""
        if l in self._weights:
            return self._weights[l]
        grid, x, n = self.grid, self.x, self.n
        edges = grid.edges
        upper, lower = edges[1:], edges[:-1]
        # full panels, normalized to the panel edge at the peak of the kernel
        k_in = power_ratio(self.full_in_y, upper[:, None], l + 1) * self.full_in_w
        k_out = power_ratio(lower[:, None], self.full_out_y, l) * self.full_out_w
        # partial panels, normalized to x
        k_in_x = power_ratio(self.in_y, x[:, None], l + 1) * self.in_w
        k_out_x = power_ratio(x[:, None], self.out_y, l) * self.out_w
        to_x_in = np.where(self.inside, power_ratio(lower[n], x, l + 1),
                           power_ratio(edges[-1], x, l + 1))
        w = dict(
            step_in=power_ratio(lower, upper, l + 1),    # carries J_in from e_n to e_{n+1}
            step_out=power_ratio(lower, upper, l),       # carries J_out from e_{n+1} to e_n
            to_x_in=to_x_in,
            to_x_out=power_ratio(x, upper[n], l) * self.inside,
        )
        for power in (1, 3):
            w["full_in", power] = np.einsum("ns,nsq->nq", k_in * self.full_in_y**power,
                                            self.full_in_E)
            w["full_out", power] = np.einsum("ns,nsq->nq", k_out * self.full_out_y**power,
                                             self.full_out_E)
            w["x_in", power] = np.einsum("is,isq->iq", k_in_x * self.in_y**power, self.in_E)
            w["x_out", power] = np.einsum("is,isq->iq", k_out_x * self.out_y**power, self.out_E)
        self._weights[l] = w
        return w

    def potentials(self, l, g):
        """t1, t2, t3, t4 at the points x; g: (..., n_panels, order)."""
        n, n_p = self.n, self.grid.n_panels
        w = self.weights(l)
        g_local = g[..., n, :]                          # nodal values in the panel of each x
        index_in = np.where(self.inside, n, n_p)
        index_out = np.minimum(n + 1, n_p)
        results = []
        for power in (1, 3):
            p_in = np.einsum("nq,...nq->...n", w["full_in", power], g)
            p_out = np.einsum("nq,...nq->...n", w["full_out", power], g)
            # J_in[n] = int_0^{e_n} g (y/e_n)^(l+1) y^power dy, n = 0..n_p
            j_in = np.zeros(p_in.shape[:-1] + (n_p + 1,))
            for k in range(n_p):
                j_in[..., k + 1] = w["step_in"][k] * j_in[..., k] + p_in[..., k]
            # J_out[n] = int_{e_n}^oo g (e_n/y)^l y^power dy
            j_out = np.zeros(p_out.shape[:-1] + (n_p + 1,))
            for k in range(n_p - 1, -1, -1):
                j_out[..., k] = p_out[..., k] + w["step_out"][k] * j_out[..., k + 1]
            inner = (w["to_x_in"] * j_in[..., index_in]
                     + np.einsum("iq,...iq->...i", w["x_in", power], g_local))
            outer = (w["to_x_out"] * j_out[..., index_out]
                     + np.einsum("iq,...iq->...i", w["x_out", power], g_local))
            results.append((inner, outer))
        (t1, t3), (t2, t4) = results
        return t1, t2, t3, t4

    def apply(self, l, g):
        """S_l[g](x); g: (..., n_panels, order)."""
        x, mu = self.x, self.mu
        t1, t2, t3, t4 = self.potentials(l, g)
        local = np.einsum("iq,...iq->...i", self.value, g[..., self.n, :])
        c = 4.0 * np.pi / (2 * l + 1)
        odd, even = 1.0 / (2 * l - 1), (l + 1) * (l + 2) / (2 * l + 3)
        return 4.0 * np.pi * mu * local + c * (
            -2.0 * (t1 + t3) + 2.0 * (mu - 1.0) * (l * t3 - (l + 1) * t1)
            + 2.0 * (even * (t2 + x**2 * t3) - l * (l - 1) * odd * (x**2 * t1 + t4)))
