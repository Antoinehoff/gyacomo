"""ITG and Z-pinch eigenvalue solvers, file writer options."""
import numpy as np

from cosolver import cli, dk, dougherty, io, itg, zpinch
from cosolver.operators import FileOperators
from cosolver.species import electron_ion


def test_itg_collisionless_frequencies():
    """Values quoted in Frei, Hoffmann & Ricci (2022), sec. 7 (eta = 5, k_perp = 0.5)."""
    slab = itg.growth(60, 16, 0.5, 0.1, 5.0)
    toroidal = itg.growth(60, 16, 0.5, 0.0, 5.0, rb=0.5)
    assert abs(slab - (0.1754 + 0.1504j)) < 2e-4
    assert abs(toroidal - (0.7972 + 0.4364j)) < 2e-4


def test_itg_high_collisionality_fluid_coefficient():
    """C_20,20 of the Coulomb operator is the -(16/15) sqrt(2/pi) of the 6GM model."""
    c = sum(dk.pair_matrices(2, 1, 1.0, 1.0, "LD"))
    assert abs(c[4, 4] + 16.0 / 15.0 * np.sqrt(2.0 / np.pi)) < 1e-12


def test_zpinch_collisionless_entropy_mode():
    """(4,2) collisionless growth rates at kappa_N = 2, eta = 0.25 (GYACOMO values)."""
    species = zpinch.hydrogen(2.0, 0.5)
    for ky, gamma in ((0.2, 0.3400), (0.6, 0.5639), (1.0, 0.4739), (1.2, 0.3122)):
        assert abs(zpinch.growth_rate(4, 2, ky, species)[0] - gamma) < 2e-4


def test_zpinch_dougherty():
    """Analytic GK Dougherty, kappa_N = 2, nu = 0.1 (GYACOMO values)."""
    species = zpinch.hydrogen(2.0, 0.5)
    electrons, ions = electron_ion()
    for ky, gamma in ((0.3, 0.4656), (0.5, 0.5125), (0.9, 0.2521)):
        collisions = {(n, n): dougherty.analytic(4, 2, float(s.larmor(ky)))
                      for n, s in enumerate((ions, electrons))}
        assert abs(zpinch.growth_rate(4, 2, ky, species, 0.1, collisions)[0] - gamma) < 2e-4


def test_legacy_ee_changes_only_the_electron_block():
    electrons, ions = electron_ion()
    new = FileOperators("SG", 2, 1, electrons, ions).blocks(1.0)
    legacy = FileOperators("SG", 2, 1, electrons, ions, legacy_ee=True).blocks(1.0)
    for key in ("ii", "eiT", "eiF", "ieT", "ieF"):
        assert np.array_equal(new[key], legacy[key])
    # the electron block evaluated at the ion Larmor radius is the ion block (same tau)
    assert np.abs(legacy["ee"] - new["ii"]).max() < 1e-12
    assert np.abs(legacy["ee"] - new["ee"]).max() > 0.1


def test_parallel_and_resume(tmp_path):
    path = str(tmp_path / "sg.h5")
    options = ["--model", "SG", "--pmax", "2", "--jmax", "1", "--kmax", "2", "--nk", "5",
               "--out", path]
    cli.main(options + ["--nproc", "2"])
    _, _, kperp, blocks, _ = io.read_matrix_file(path)
    assert io.points_written(path) == [0, 1, 2, 3, 4]
    electrons, ions = electron_ion()
    reference = FileOperators("SG", 2, 1, electrons, ions).blocks(float(kperp[3]))
    for key in io.DATASETS:
        assert np.array_equal(blocks[3][key], reference[key])
    cli.main(options + ["--resume"])
    assert io.points_written(path) == [0, 1, 2, 3, 4]
