"""Gyrokinetic Lorentz operator."""
import numpy as np
import pytest

from cosolver import dk, series
from cosolver.lorentz import LorentzPair
from cosolver.species import Species

ION = Species("ions", 1.0, 1.0, 1.0)


def test_drift_kinetic_limit_conserves():
    pmax, jmax = 6, 3
    test, field = LorentzPair(pmax, jmax, ION, ION).matrices(0.0)
    assert np.abs(test - dk.pair_matrices(pmax, jmax, 1.0, 1.0, "LR")[0]).max() < 1e-12
    c = test + field
    energy = np.sqrt(2.0) * c[(jmax + 1) * 2] - 2.0 * c[1]
    assert np.abs(c[0]).max() < 1e-12           # density
    assert np.abs(c[jmax + 1]).max() < 1e-12    # parallel momentum
    assert np.abs(energy).max() < 1e-12
    assert np.abs(c - c.T).max() < 1e-12
    assert np.linalg.eigvalsh(c).max() < 1e-12
    # the test part alone does not conserve momentum
    assert np.abs(test[jmax + 1]).max() > 0.1


@pytest.mark.parametrize("kperp", [0.3, 1.5])
def test_finite_kperp(kperp):
    pmax, jmax = 6, 3
    test, field = LorentzPair(pmax, jmax, ION, ION).matrices(kperp)
    c = test + field
    assert np.abs(c - c.T).max() < 1e-12
    assert np.linalg.eigvalsh(c).max() < 0.0


def test_test_part_against_series():
    pmax, jmax, kperp = 3, 2, 0.5
    b = float(ION.larmor(kperp))
    test = LorentzPair(pmax, jmax, ION, ION).matrices(kperp)[0]
    got = series.series_matrices(pmax, jmax, 1.0, 1.0, b, b, 28, exact=False,
                                 pitch_angle_only=True, mmax=14)[0]
    assert np.abs(got - test).max() < 1e-10


def test_unlike_species_has_no_field():
    electron = Species("electrons", 0.023338, 1.0, -1.0)
    test, field = LorentzPair(4, 2, electron, ION).matrices(0.7)
    assert np.all(field == 0.0) and np.abs(test).max() > 0.1
