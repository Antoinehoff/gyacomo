"""Gyrokinetic Sugama operator."""
import numpy as np
import pytest

from cosolver import dk, series
from cosolver.species import Species, electron_ion
from cosolver.sugama import SugamaPair

ION = Species("ions", 1.0, 1.0, 1.0)


def pair(mu, tau, charge_b=-1.0):
    """Species a, b with m_a/m_b = mu and T_a/T_b = tau."""
    return Species("ions", np.sqrt(mu), tau, 1.0), Species("electrons", 1.0, 1.0, charge_b)


@pytest.mark.parametrize("mu,tau", [(1.0, 1.0), (1.0 / 1836.0, 1.0), (1836.0, 1.0),
                                    (0.5, 2.0), (2.0, 0.5), (1.0 / 1836.0, 3.0)])
def test_reduces_to_drift_kinetic(mu, tau):
    pmax, jmax = 6, 3
    test, field = SugamaPair(pmax, jmax, *pair(mu, tau)).matrices(0.0)
    dk_test, dk_field = dk.pair_matrices(pmax, jmax, mu, tau, "SG")
    assert np.abs(test - dk_test).max() < 1e-11
    assert np.abs(field - dk_field).max() < 1e-11


@pytest.mark.parametrize("kperp", [0.2, 1.0, 3.0])
def test_like_species_symmetric_and_damping(kperp):
    test, field = SugamaPair(8, 4, ION, ION).matrices(kperp)
    c = test + field
    assert np.abs(c - c.T).max() < 1e-11
    assert np.abs(test - test.T).max() < 1e-11 and np.abs(field - field.T).max() < 1e-11
    assert np.linalg.eigvalsh(0.5 * (c + c.T)).max() < 0.0


def test_quadratic_at_small_kperp():
    op = SugamaPair(4, 2, ION, ION)
    c0 = sum(op.matrices(0.0))
    d1 = sum(op.matrices(0.01)) - c0
    d2 = sum(op.matrices(0.02)) - c0
    # C(k) - C(0) = O(k^2), with a relative correction of order b^2 = 2 k^2
    assert np.abs(d2 - 4.0 * d1).max() < 1e-3 * np.abs(d2).max()


def test_nested_in_pj():
    """The matrix elements do not depend on the truncation: (4,2) is a block of (8,4)."""
    small = sum(SugamaPair(4, 2, ION, ION).matrices(0.9))
    big = sum(SugamaPair(8, 4, ION, ION).matrices(0.9))
    rows = [(4 + 1) * p + j for p in range(5) for j in range(3)]
    assert np.abs(big[np.ix_(rows, rows)] - small).max() < 1e-11


@pytest.mark.parametrize("charge_b", [-1.0, 1.0])
@pytest.mark.parametrize("mu,tau", [(1.0, 1.0), (0.5, 2.0)])
def test_against_series(mu, tau, charge_b):
    """Finite k_perp matrices against the Legendre-Sonine series (Frei 2021 structure)."""
    pmax, jmax, kperp = 3, 2, 0.5
    a, b = pair(mu, tau, charge_b)
    test, field = SugamaPair(pmax, jmax, a, b).matrices(kperp)
    got_test, got_field = series.series_matrices(
        pmax, jmax, mu, tau, float(a.larmor(kperp)), float(b.larmor(kperp)), 30, mmax=8,
        model="SG")
    assert np.abs(got_test - test).max() < 1e-9
    assert np.abs(got_field - field).max() < 1e-9


def test_charge_sign_matters_for_perpendicular_momentum():
    a, b = pair(0.5, 2.0, -1.0)
    opposite = SugamaPair(3, 2, a, b).matrices(0.8)[1]
    same = SugamaPair(3, 2, a, Species("ions", 1.0, 1.0, 1.0)).matrices(0.8)[1]
    assert np.abs(opposite - same).max() > 1e-3


def test_electron_ion_file_blocks():
    from cosolver.operators import FileOperators
    electrons, ions = electron_ion()
    blocks = FileOperators("SG", 4, 2, electrons, ions).blocks(1.0)
    assert set(blocks) == {"ee", "ii", "eiT", "eiF", "ieT", "ieF"}
    assert all(np.all(np.isfinite(m)) for m in blocks.values())
    # electron Larmor radius is tiny: ee is close to its drift-kinetic value
    ee0 = FileOperators("SG", 4, 2, electrons, ions).blocks(0.0)["ee"]
    assert np.abs(blocks["ee"] - ee0).max() < 1e-2


# ---- improved Sugama ----

@pytest.mark.parametrize("mu,tau", [(1.0, 1.0), (1.0 / 1836.0, 1.0), (1836.0, 1.0), (0.5, 2.0)])
@pytest.mark.parametrize("pmax,jmax", [(2, 0), (3, 0), (6, 3)])
def test_improved_reduces_to_drift_kinetic(pmax, jmax, mu, tau):
    from cosolver.sugama import ImprovedSugamaPair
    test, field = ImprovedSugamaPair(pmax, jmax, *pair(mu, tau)).matrices(0.0)
    dk_test, dk_field = dk.pair_matrices(pmax, jmax, mu, tau, "IS")
    assert np.abs(test - dk_test).max() < 1e-11
    assert np.abs(field - dk_field).max() < 1e-11


@pytest.mark.parametrize("mu,tau,charge_b", [(1.0, 1.0, 1.0), (0.5, 2.0, -1.0)])
def test_improved_against_series(mu, tau, charge_b):
    from cosolver.sugama import ImprovedSugamaPair
    pmax, jmax, kperp = 3, 2, 0.5
    a, b = pair(mu, tau, charge_b)
    test, field = ImprovedSugamaPair(pmax, jmax, a, b).matrices(kperp)
    got_test, got_field = series.series_matrices(
        pmax, jmax, mu, tau, float(a.larmor(kperp)), float(b.larmor(kperp)), 30, mmax=12,
        model="IS")
    assert np.abs(got_test - test).max() < 1e-10
    assert np.abs(got_field - field).max() < 1e-10


def test_improved_like_species():
    """Exact Landau friction and heat-flux elements, conservation, symmetry."""
    from cosolver.sugama import ImprovedSugamaPair
    pmax, jmax = 6, 3
    improved = sum(ImprovedSugamaPair(pmax, jmax, ION, ION).matrices(0.0))
    landau = sum(dk.pair_matrices(pmax, jmax, 1.0, 1.0, "LD"))
    sugama = sum(dk.pair_matrices(pmax, jmax, 1.0, 1.0, "SG"))
    T, labels = __import__("cosolver.basis", fromlist=["transform"]).transform(pmax, jmax)
    plane = dk.improved_plane(labels)
    to_ls = lambda c: (T.T @ c @ T)[np.ix_(plane, plane)]          # noqa: E731
    assert np.abs(to_ls(improved) - to_ls(landau)).max() < 1e-11
    assert np.abs(to_ls(sugama) - to_ls(landau)).max() > 1e-2      # the Sugama model differs
    energy = np.sqrt(2.0) * improved[(jmax + 1) * 2] - 2.0 * improved[1]
    for row in (improved[0], improved[jmax + 1], energy):
        assert np.abs(row).max() < 1e-11
    for kperp in (0.0, 0.7, 2.0):
        c = sum(ImprovedSugamaPair(pmax, jmax, ION, ION).matrices(kperp))
        assert np.abs(c - c.T).max() < 1e-11
        assert np.linalg.eigvalsh(0.5 * (c + c.T)).max() < 1e-11
