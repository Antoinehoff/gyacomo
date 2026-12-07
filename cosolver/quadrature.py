"""Quadrature rules on the speed axis."""
import numpy as np
from scipy.special import roots_legendre


def composite_gauss(xmax, scale, fine, order=16):
    """Composite Gauss-Legendre rule on [0, xmax'].

    Panels: 20 geometric ones from 0 to `scale` (first edge 1e-3 `fine`), then
    panels of width `scale` up to the first multiple of `scale` >= xmax.
    Returns nodes and weights.
    """
    edges = np.concatenate([[0.0], np.geomspace(1e-3 * fine, scale, 20)[:-1],
                            scale * np.arange(1, int(np.ceil(xmax / scale - 1e-12)) + 1)])
    nodes, weights = roots_legendre(order)
    lo, hi = edges[:-1, None], edges[1:, None]
    return ((hi - lo) / 2 * nodes + (hi + lo) / 2).ravel(), ((hi - lo) / 2 * weights).ravel()
