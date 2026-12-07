"""Drift-kinetic matrices against the fixture of GYACOMO's built-in operators."""
import os

import numpy as np
import pytest

from cosolver import dk

FIXTURE = os.path.join(os.path.dirname(__file__), "..", "..", "unit", "fixtures",
                       "coulomb_matrices_ref.txt")


def read_fixture():
    cases = []
    with open(FIXTURE) as f:
        for _ in range(int(f.readline())):
            model, pmax, jmax, mu, tau = f.readline().split()
            pmax, jmax = int(pmax), int(jmax)
            n = (pmax + 1) * (jmax + 1)
            test = np.array([f.readline().split() for _ in range(n)], dtype=float)
            field = np.array([f.readline().split() for _ in range(n)], dtype=float)
            cases.append((model, pmax, jmax, float(mu), float(tau), test, field))
    return cases


CASES = read_fixture()


@pytest.mark.parametrize("case", CASES, ids=[f"{c[0]}_{c[1]}_{c[2]}_{c[3]:.3g}_{c[4]:.3g}"
                                             for c in CASES])
def test_fixture(case):
    model, pmax, jmax, mu, tau, test, field = case
    got_test, got_field = dk.pair_matrices(pmax, jmax, mu, tau, model)
    scale = np.abs(test).max()
    assert np.abs(got_test - test).max() < 1e-12 * scale
    assert np.abs(got_field - field).max() < 1e-12 * scale


def bar(p, j, jmax):
    return (jmax + 1) * p + j


@pytest.mark.parametrize("model", ["LD", "SG", "IS"])
def test_like_species_conservation(model):
    pmax, jmax = 6, 3
    test, field = dk.pair_matrices(pmax, jmax, 1.0, 1.0, model)
    c = test + field
    density, momentum = c[bar(0, 0, jmax)], c[bar(1, 0, jmax)]
    energy = np.sqrt(2.0) * c[bar(2, 0, jmax)] - 2.0 * c[bar(0, 1, jmax)]
    for row in (density, momentum, energy):
        assert np.abs(row).max() < 1e-11
    assert np.abs(c - c.T).max() < 1e-11
    assert np.linalg.eigvalsh(0.5 * (c + c.T)).max() < 1e-11


def test_closed_form_like_species_entries():
    """Low-order entries of the like-species operators in closed form."""
    jmax = 2
    root = np.sqrt(2.0 / np.pi)
    for model, values in (("LD", (-16 / 15, -8 / 15, -8 / 5, -28 / 15)),
                          ("SG", (-64 / 45, -32 / 45, -361 / 175, -1187 / 525))):
        test, field = dk.pair_matrices(4, jmax, 1.0, 1.0, model)
        c = test + field
        got = (c[bar(2, 0, jmax), bar(2, 0, jmax)], c[bar(0, 1, jmax), bar(0, 1, jmax)],
               c[bar(3, 0, jmax), bar(3, 0, jmax)], c[bar(1, 1, jmax), bar(1, 1, jmax)])
        assert np.allclose(got, np.array(values) * root, rtol=0, atol=1e-11)


def test_lorentz_limit():
    """Electrons on heavy ions lose parallel momentum at 8/(3 sqrt(pi)) nu_ei."""
    test, _ = dk.pair_matrices(2, 1, 1e-10, 1.0, "LD")
    assert abs(test[bar(1, 0, 1), bar(1, 0, 1)] + 8 / (3 * np.sqrt(np.pi))) < 1e-8


@pytest.mark.parametrize("mu,tau", [(1.0, 1.0), (0.5, 2.0), (1.0 / 1836.0, 1.0), (1836.0, 3.0)])
def test_closed_form_momentum_exchange(mu, tau):
    """Momentum elements of the Landau operator for any mass and temperature ratio."""
    test, field = dk.pair_matrices(2, 1, mu, tau, "LD")
    row = bar(1, 0, 1)
    c_test = -8.0 * (mu + 1.0) / (3.0 * np.sqrt(np.pi)) * (tau / (mu + tau)) ** 1.5
    c_field = 8.0 * (mu + 1.0) * tau / (3.0 * np.sqrt(np.pi) * mu) * (mu / (mu + tau)) ** 1.5
    assert abs(test[row, row] - c_test) < 1e-10 * max(1.0, abs(c_test))
    assert abs(field[row, row] - c_field) < 1e-10 * max(1.0, abs(c_field))
