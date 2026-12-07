"""Layout of the matrix files."""
import h5py
import numpy as np
import pytest

from cosolver import cli, io


def random_blocks(rng, size):
    return {key: rng.standard_normal((size, size)) for key in io.DATASETS}


def test_round_trip_and_layout(tmp_path):
    path = tmp_path / "mat.h5"
    rng = np.random.default_rng(0)
    pmax, jmax, kperp = 2, 1, np.array([0.0, 0.5, 2.0])
    size = (pmax + 1) * (jmax + 1)
    blocks = [random_blocks(rng, size) for _ in kperp]
    io.create_matrix_file(path, pmax, jmax, kperp, {"model": "test"})
    for n in (2, 0, 1):
        io.write_point(path, n, blocks[n])
    assert io.points_written(path) == [0, 1, 2]
    got_pmax, got_jmax, got_k, got_blocks, attrs = io.read_matrix_file(path)
    assert (got_pmax, got_jmax) == (pmax, jmax)
    assert np.array_equal(got_k, kperp)
    assert attrs["model"] == "test"
    for n in range(kperp.size):
        for key in io.DATASETS:
            assert np.array_equal(got_blocks[n][key], blocks[n][key])
    with h5py.File(path, "r") as f:
        assert list(f["dims_i"][:]) == [pmax, jmax]
        assert list(f["dims_e"][:]) == [pmax, jmax]
        # stored transposed: a Fortran reader gets C(row = output, column = input)
        stored = f["00001/Ceipj/CeipjF"][:]
        assert np.array_equal(stored, blocks[1]["eiF"].T)
        assert set(f["00000"]) == {"Caapj", "Ceipj", "Ciepj"}


def test_grid_must_start_at_zero(tmp_path):
    with pytest.raises(ValueError):
        io.create_matrix_file(tmp_path / "bad.h5", 2, 1, [0.1, 0.2])
    with pytest.raises(ValueError):
        io.create_matrix_file(tmp_path / "bad.h5", 2, 1, [0.0, 0.2, 0.2])


def test_kperp_grids():
    for kind in ("quadratic", "uniform"):
        k = cli.kperp_grid(8.0, 150, kind)
        assert k[0] == 0.0 and abs(k[-1] - 8.0) < 1e-14 and np.all(np.diff(k) > 0)


def test_dk_file(tmp_path):
    path = tmp_path / "dk.h5"
    cli.main(["--model", "SG", "--pmax", "2", "--jmax", "1", "--dk", "--out", str(path)])
    pmax, jmax, kperp, blocks, attrs = io.read_matrix_file(path)
    assert (pmax, jmax) == (2, 1) and list(kperp) == [0.0]
    assert set(blocks[0]) == set(io.DATASETS)
    assert attrs["model"] == "SG"
