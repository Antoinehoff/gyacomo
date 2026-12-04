"""Matrix files in the layout read by GYACOMO (load_COSOlver_mat).

    /dims_i, /dims_e      [Pmax, Jmax]
    /coordkperp           k_perp grid in rho_s units, ascending, first entry 0
    /NNNNN/Caapj/Ceepj    like-species matrices (test + field), NNNNN = 00000,
    /NNNNN/Caapj/Ciipj      00001, ... the 0-based index in coordkperp
    /NNNNN/Ceipj/CeipjT   test and field parts of electrons on ions
    /NNNNN/Ceipj/CeipjF
    /NNNNN/Ciepj/CiepjT   test and field parts of ions on electrons
    /NNNNN/Ciepj/CiepjF

A matrix C has the row index of the output moment and the column index of the
input moment, both bar(p, j) = (Jmax+1) p + j. GYACOMO reads the datasets in
Fortran (column-major) order, so the datasets hold the transpose of C.
"""
import h5py
import numpy as np

DATASETS = {
    "ee": "Caapj/Ceepj",
    "ii": "Caapj/Ciipj",
    "eiT": "Ceipj/CeipjT",
    "eiF": "Ceipj/CeipjF",
    "ieT": "Ciepj/CiepjT",
    "ieF": "Ciepj/CiepjF",
}


def group_name(index):
    return f"{index:05d}"


def create_matrix_file(path, pmax, jmax, kperp, attrs=None):
    """Create the file with its header; the k_perp points are written afterwards."""
    kperp = np.asarray(kperp, dtype=float)
    if kperp.ndim != 1 or kperp[0] != 0.0 or np.any(np.diff(kperp) <= 0):
        raise ValueError("kperp must be 1-D, strictly ascending and start at 0")
    with h5py.File(path, "w") as f:
        f["dims_i"] = np.array([pmax, jmax], dtype=np.int32)
        f["dims_e"] = np.array([pmax, jmax], dtype=np.int32)
        f["coordkperp"] = kperp
        for key, value in (attrs or {}).items():
            f.attrs[key] = value


def write_point(path, index, blocks):
    """Write the six matrices of one k_perp point (keys of DATASETS)."""
    missing = set(DATASETS) - set(blocks)
    if missing:
        raise ValueError(f"missing matrices: {sorted(missing)}")
    with h5py.File(path, "a") as f:
        size = (int(f["dims_i"][0]) + 1) * (int(f["dims_i"][1]) + 1)
        name = group_name(index)
        if name in f:
            del f[name]
        for key, dataset in DATASETS.items():
            matrix = np.asarray(blocks[key], dtype=float)
            if matrix.shape != (size, size):
                raise ValueError(f"{key}: shape {matrix.shape}, expected {(size, size)}")
            f[f"{name}/{dataset}"] = np.ascontiguousarray(matrix.T)


def points_written(path):
    """Indices of the k_perp points already in the file."""
    with h5py.File(path, "r") as f:
        return sorted(int(name) for name in f if name.isdigit()
                      and all(d in f[name] for d in DATASETS.values()))


def read_matrix_file(path):
    """Return (pmax, jmax, kperp, blocks, attrs), blocks[n][key] = C (row = output)."""
    with h5py.File(path, "r") as f:
        pmax, jmax = (int(v) for v in f["dims_i"][:2])
        kperp = f["coordkperp"][:]
        blocks = []
        for n in range(kperp.size):
            name = group_name(n)
            blocks.append({key: f[f"{name}/{dataset}"][:].T
                           for key, dataset in DATASETS.items()
                           if name in f and dataset in f[name]})
        attrs = {key: value for key, value in f.attrs.items()}
    return pmax, jmax, kperp, blocks, attrs
