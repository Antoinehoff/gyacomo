"""Reader of the split GYACOMO output (output_style = 'split').

A split run writes, in its output directory (output_dir, default 'outputs'):

    <sim>-header_<jobnum>.h5      input parameters, grids, metric (one per restart)
    <sim>-<quantity>_<frame>.h5   one quantity of one 2d/3d frame (legacy Gkeyll
                                  HDF5 layout: /StructGridField, /StructGrid, /timeData)
    <sim>-moments_<frame>.h5      5d moments = restart checkpoint
    <sim>-<series>.h5             a time series (/DataStruct/timeMesh, /DataStruct/data)

The frame and series files can be read while the simulation runs: frames are
renamed into place once complete, and series files are closed between flushes.

This module returns the arrays in the layout of the old single outputs_XX.h5
(as h5py shows them), so that code written for that file works unchanged:

    run = SplitRun('outputs')
    t, q = run.series('hflux_x')          # q[nt, Na]
    t, phi = run.frame('phi', 3)          # phi[z, kx, ky], kx in FFT order as before
    t, p2d = run.frame('phi_obmp', 3)     # the 2d frames: file <sim>-obmp_phi_3.h5
    times = run.frame_times('phi')
"""
import glob
import os
import re
import time as _time

import h5py
import numpy as np

# 0d quantities written flat (Na values per sample) in the single file
FLAT_SERIES = ('gflux_x', 'pflux_x', 'hflux_x', 'parnl_W', 'parnl_dWdt')
# quantities of the frames without species index in the single file
FIELDS = ('phi', 'psi', 'dBpar', 'obmp_phi', 'obmp_psi', 'obmp_dBpar')


def split_quantity(name):
    """Split file quantity of a single-file name: the 2d (outboard midplane)
    quantities are prefixed, phi_obmp -> obmp_phi, so that a glob such as
    <sim>-phi_*.h5 matches the 3d phi frames only."""
    if name.endswith('_obmp'):
        return 'obmp_' + name[:-5]
    return name


def open_retry(path, tries=20, delay=0.25):
    """Open an HDF5 file for reading, retrying while the code is writing it."""
    for k in range(tries):
        try:
            return h5py.File(path, 'r')
        except OSError:
            if k == tries - 1:
                raise
            _time.sleep(delay)


def _natural_frame(path):
    m = re.search(r'_(\d+)\.h5$', path)
    return int(m.group(1)) if m else -1


def is_split(path):
    """True for a split output directory (or a file inside one)."""
    if os.path.isdir(path):
        return len(glob.glob(os.path.join(path, '*-header_*.h5'))) > 0
    if os.path.isfile(path):
        try:
            with open_retry(path) as f:
                return f.attrs.get('code', b'') in (b'gyacomo', 'gyacomo') and \
                       ('StructGridField' in f or 'DataStruct' in f or 'quantity' in f.attrs)
        except OSError:
            return False
    return False


class SplitRun:
    """The split output of a run (all restarts of one timeline)."""

    def __init__(self, path='outputs', sim=None):
        if os.path.isfile(path):
            path = os.path.dirname(os.path.abspath(path))
        self.dir = path
        if sim is None:
            headers = glob.glob(os.path.join(path, '*-header_*.h5'))
            if not headers:
                raise FileNotFoundError(f'no <sim>-header_<n>.h5 in {path}')
            sims = sorted({os.path.basename(h).rsplit('-header_', 1)[0] for h in headers})
            if len(sims) > 1:
                raise ValueError(f'several runs in {path}: {sims}; give sim=')
            sim = sims[0]
        self.sim = sim

    # ------------------------------------------------------------------ files
    def file(self, quantity, frame=None):
        quantity = split_quantity(quantity)
        name = f'{self.sim}-{quantity}' + ('' if frame is None else f'_{frame}') + '.h5'
        return os.path.join(self.dir, name)

    def headers(self):
        """Header files, by job number."""
        hs = glob.glob(os.path.join(self.dir, f'{self.sim}-header_*.h5'))
        return sorted(hs, key=_natural_frame)

    def header(self, jobnum=None):
        hs = self.headers()
        if jobnum is None:
            return hs[-1]
        return self.file('header', jobnum)

    def frames(self, quantity):
        """Frame numbers written for a quantity (contiguous from 0)."""
        n = 0
        while os.path.exists(self.file(quantity, n)):
            n += 1
        return list(range(n))

    def frame_times(self, quantity):
        t = []
        for n in self.frames(quantity):
            with open_retry(self.file(quantity, n)) as f:
                t.append(float(f.attrs['time']))
        return np.array(t)

    # ----------------------------------------------------------------- series
    def series(self, name, with_cstep=False):
        """time[nt], data[nt, ncomp] (and cstep[nt]) of a time series."""
        with open_retry(self.file(name)) as f:
            t = f['DataStruct/timeMesh'][:]
            d = f['DataStruct/data'][:]
            cs = f['DataStruct/cstep'][:]
        if with_cstep:
            return t, d, cs
        return t, d

    def series_names(self):
        out = []
        for p in glob.glob(os.path.join(self.dir, f'{self.sim}-*.h5')):
            q = os.path.basename(p)[len(self.sim) + 1:-3]
            if re.search(r'_\d+$', q) or q == 'geometry':
                continue
            out.append(q)
        return sorted(out)

    def components(self, name, frame=None):
        with open_retry(self.file(name, frame)) as f:
            c = f.attrs.get('components', b'')
        c = c.decode() if isinstance(c, bytes) else str(c)
        return c.split(',') if c else []

    # ----------------------------------------------------------------- frames
    def frame(self, quantity, n, raw=False):
        """(time, array) of frame n of a quantity.

        raw=True returns the file content as postgkyl sees it (real, kx
        increasing, components last). Otherwise the complex array in the layout
        of the old single file (as h5py shows it): (z,kx,ky) for phi/psi/dBpar,
        (z,kx,ky,a) for the species quantities, (z,j,p,a) for Napjz, and the 2d
        frames without z; kx in the FFT order of the code.
        """
        path = self.file(quantity, n)
        if quantity == 'moments':
            with open_retry(path) as f:
                d = f['data/var5d/moments'][:]
                t = float(f.attrs['time'])
            return t, d['real'] + 1j * d['imaginary']
        with open_retry(path) as f:
            w = f['StructGridField'][:]
            t = float(f.attrs['time'])
            axes = _attr_str(f.attrs['axes']).split(',')
            kx = f['grid/kx'][:] if 'kx' in axes else None
        if raw:
            return t, w
        c = w[..., 0::2] + 1j * w[..., 1::2]   # (A1, A2[, A3], na)
        if axes[0] == 'kx':
            # back to the FFT order: kx_fft = 0, dk, ..., N/2 dk, -(N/2-1) dk, ..., -dk
            c = c[_fft_order(kx)]
            # (kx, ky[, z], a) -> h5py layout of Fortran (a, ky, kx[, z])
            if c.ndim == 4:
                c = np.transpose(c, (2, 0, 1, 3))   # (z, kx, ky, a)
        else:
            # (p, j[, z], a) -> h5py layout of Fortran (a, p, j[, z])
            if c.ndim == 4:
                c = np.transpose(c, (2, 1, 0, 3))   # (z, j, p, a)
            else:
                c = np.transpose(c, (1, 0, 2))      # (j, p, a)
        if split_quantity(quantity) in FIELDS:
            c = c[..., 0]
        return t, c


def _attr_str(a):
    return a.decode() if isinstance(a, bytes) else str(a)


def _fft_order(kx_sorted):
    """Indices into the increasing kx that give GYACOMO's FFT order."""
    n = kx_sorted.size
    if n == 1:
        return np.array([0])
    dk = kx_sorted[1] - kx_sorted[0]
    i0 = int(np.argmin(np.abs(kx_sorted)))
    # FFT order: 0, 1, ..., N/2 (Nyquist, stored positive), then -(N/2-1), ..., -1
    m = np.rint(kx_sorted / dk).astype(int)
    order = []
    for k in range(n):
        target = k if k <= n // 2 else k - n
        order.append(int(np.where(m == target)[0][0]))
    return np.array(order)
