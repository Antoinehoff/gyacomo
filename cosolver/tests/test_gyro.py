"""Projection engine, FLR term and the gyrokinetic Dougherty operator."""
import numpy as np
import pytest

from cosolver import dk, dougherty, flr, series
from cosolver.gyro import MomentVectors, speed_grid


@pytest.mark.parametrize("b", [0.0, 0.3, 1.0, 4.0, -2.0])
def test_bessel_moments_are_kernels(b):
    """int F_M L_j J0 = K_j and int F_M L_j sqrt(x) J1 = (b/2)(K_j - K_{j-1})."""
    pmax, jmax = 2, 6
    vec = MomentVectors(pmax, jmax, b)
    kern = dougherty.kernels(b, jmax)
    density = np.sqrt(2.0) * vec.vector(0, 0, lambda v: np.ones_like(v))
    perp = -2.0 / np.sqrt(3.0) * vec.vector(1, 1, lambda v: v)  # Pbar_1^1 = -sqrt(3)/2 sin
    for j in range(jmax + 1):
        assert abs(density[j] - kern[j + 1]) < 1e-13
        assert abs(perp[j] - 0.5 * b * (kern[j + 1] - kern[j])) < 1e-13
    assert np.abs(density[jmax + 1:]).max() < 1e-13  # p > 0 rows


@pytest.mark.parametrize("pmax,jmax", [(4, 2), (10, 5)])
@pytest.mark.parametrize("b", [0.0, 0.3, 1.0, 4.0])
def test_dougherty_engine_equals_closed_form(pmax, jmax, b):
    test_a, field_a = dougherty.analytic(pmax, jmax, b)
    test_e, field_e = dougherty.engine(pmax, jmax, b)
    assert np.abs(test_e - test_a).max() < 1e-13
    assert np.abs(field_e - field_a).max() < 1e-12


def test_dougherty_properties():
    pmax, jmax = 6, 3
    test, field = dougherty.analytic(pmax, jmax, 0.0)
    c = test + field
    energy = np.sqrt(2.0) * c[(jmax + 1) * 2] - 2.0 * c[1]
    assert max(np.abs(c[0]).max(), np.abs(c[jmax + 1]).max(), np.abs(energy).max()) < 1e-13
    test, field = dougherty.analytic(pmax, jmax, 1.3)
    c = test + field
    assert np.abs(c - c.T).max() < 1e-13
    assert np.linalg.eigvalsh(c).max() < 0.0  # no conserved quantity at finite k_perp


def test_weighted_gram_identity():
    pmax, jmax = 6, 3
    v, w = speed_grid(pmax + 2 * jmax)
    gram = flr.weighted_gram(pmax, jmax, v, w, np.ones_like(v), np.zeros_like(v))
    assert np.abs(gram - np.eye(gram.shape[0])).max() < 1e-12
    # xi^2 v^2 = s_par^2: <s_par^2> on the (0,0) function is 1/2
    gram = flr.weighted_gram(pmax, jmax, v, w, np.zeros_like(v), v**2)
    assert abs(gram[0, 0] - 0.5) < 1e-13


@pytest.mark.parametrize("mu,tau", [(1.0, 1.0), (0.5, 2.0), (1.0 / 1836.0, 1.0)])
def test_flr_term_against_series(mu, tau):
    """C_test(b) = C_test(0) + b^2 R2, checked with the Legendre-Sonine series."""
    pmax, jmax, b = 3, 2, 0.8
    dk_test = dk.pair_matrices(pmax, jmax, mu, tau, "LD")[0]
    expected = dk_test + b * b * flr.flr_matrix(pmax, jmax, mu, tau)
    got = series.series_matrices(pmax, jmax, mu, tau, b, b, 26, mmax=10)[0]
    assert np.abs(got - expected).max() < 1e-10


def test_series_reduces_to_drift_kinetic():
    pmax, jmax = 4, 2
    test, field = series.series_matrices(pmax, jmax, 0.5, 2.0, 0.0, 0.0, pmax + 2 * jmax)
    dk_test, dk_field = dk.pair_matrices(pmax, jmax, 0.5, 2.0, "LD")
    assert np.abs(test - dk_test).max() < 1e-12
    assert np.abs(field - dk_field).max() < 1e-12
