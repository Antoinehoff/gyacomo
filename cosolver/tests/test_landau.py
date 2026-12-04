"""Gyrokinetic Landau operator and the Rosenbluth radial integrals."""
import numpy as np
import pytest
from scipy.special import gammainc, gammaln

from cosolver import series
from cosolver.landau import LandauPair
from cosolver.rosenbluth import FieldOperator, PanelGrid, panel_edges
from cosolver.species import Species

ION = Species("ions", 1.0, 1.0, 1.0)


def pair(mu, tau, charge_b=-1.0):
    return Species("ions", np.sqrt(mu), tau, 1.0), Species("electrons", 1.0, 1.0, charge_b)


@pytest.mark.parametrize("scale", [1.0, 0.28])
@pytest.mark.parametrize("l", [0, 1, 2, 10, 40, 100, 200])
def test_multipole_integrals(scale, l):
    """t1..t4 of g = y^l e^{-y^2} against incomplete gamma functions."""
    grid = PanelGrid(panel_edges(17.0, scale, scale))
    x = np.concatenate([grid.nodes.ravel(), [0.37, 1.234, 5.5, 16.9, 20.0]])
    g = np.exp(l * np.log(grid.nodes) - grid.nodes**2)
    t1, t2, t3, t4 = FieldOperator(grid, x, 1.0).potentials(l, g)
    with np.errstate(all="ignore"):
        log_x = np.log(x)
        e1 = 0.5 * np.exp(gammaln(l + 1.5) - (l + 1) * log_x + np.log(gammainc(l + 1.5, x**2)))
        e2 = 0.5 * np.exp(gammaln(l + 2.5) - (l + 1) * log_x + np.log(gammainc(l + 2.5, x**2)))
    e3 = 0.5 * np.exp(l * np.log(x) - x**2)
    e4 = e3 * (1.0 + x**2)
    ok = np.isfinite(e1) & (e1 > 1e-200)
    for got, expected in ((t1[ok], e1[ok]), (t2[ok], e2[ok]), (t3, e3), (t4, e4)):
        assert np.abs(got - expected).max() < 5e-12 * np.abs(expected).max()


@pytest.mark.parametrize("mu,tau", [(1.0, 1.0), (1.0 / 1836.0, 1.0), (1836.0, 1.0), (0.5, 2.0)])
def test_field_engine_reduces_to_drift_kinetic(mu, tau):
    """The (l, m) engine at b = 0 against the Legendre-Sonine construction."""
    op = LandauPair(6, 3, *pair(mu, tau))
    assert np.abs(op.field(0.0, 0.0) - op.dk_field).max() < 1e-11


@pytest.mark.parametrize("mu,tau,charge_b", [(1.0, 1.0, 1.0), (0.5, 2.0, -1.0), (0.5, 2.0, 1.0)])
def test_against_series(mu, tau, charge_b):
    pmax, jmax, kperp = 3, 2, 0.5
    a, b = pair(mu, tau, charge_b)
    test, field = LandauPair(pmax, jmax, a, b).matrices(kperp)
    got_test, got_field = series.series_matrices(
        pmax, jmax, mu, tau, float(a.larmor(kperp)), float(b.larmor(kperp)), 28, mmax=12)
    assert np.abs(got_test - test).max() < 1e-10
    assert np.abs(got_field - field).max() < 1e-10


@pytest.mark.parametrize("kperp", [0.4, 1.5])
def test_like_species_properties(kperp):
    op = LandauPair(6, 3, ION, ION)
    test, field = op.matrices(kperp)
    c = test + field
    assert np.abs(field - field.T).max() < 1e-11
    assert np.linalg.eigvalsh(0.5 * (c + c.T)).max() < 0.0
    # more harmonics change nothing
    b = float(ION.larmor(kperp))
    more = op.field(b, b, lmax=int(1.4 * op.info["lmax"]) + 6)
    assert np.abs(more - field).max() < 1e-11


def test_nested_in_pj():
    small = LandauPair(3, 1, ION, ION).matrices(0.8)[1]
    big = LandauPair(5, 3, ION, ION).matrices(0.8)[1]
    rows = [(3 + 1) * p + j for p in range(4) for j in range(2)]
    assert np.abs(big[np.ix_(rows, rows)] - small).max() < 1e-11
