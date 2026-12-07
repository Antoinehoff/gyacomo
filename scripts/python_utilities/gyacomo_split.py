"""Reader of the GYACOMO output folder (Gkeyll-style files, one per species).

A run writes, in its output directory (output_dir, default 'outputs'):

    <sim>-header_<jobnum>.h5        input parameters, grids, metric (one per restart)
    <sim>-geometry.h5               z-dependent geometry
    <sim>-field_<frame>.h5          phi (also apar = psi, dbpar = delta B_par)
    <sim>-<sp>_<frame>.h5           phase-space state N_<sp>^pj = restart checkpoint
    <sim>-<sp>_<Mom>_<frame>.h5     a gk moment of species sp (M0, M1, M2par, ...,
                                    BiMaxwellianMoments, ...; &SPECIES diag_moments_)
    <sim>-<sp>_Napjz_<frame>.h5     |N^pj|^2 spectrum per z
    <sim>-obmp_field_<frame>.h5,    the 2d frames (outboard midplane, z = 0)
    <sim>-<sp>_obmp_<Mom>_<frame>.h5
    <sim>-<sp>_hflux_x.h5, ...      per-species time series
    <sim>-dt.h5, lin_gamma, ...     other time series

Frames are legacy Gkeyll HDF5 frames (/StructGridField, /StructGrid,
/timeData), series /DataStruct/timeMesh and /DataStruct/data. The files can be
read while the simulation runs: frames are renamed into place once complete
and series files are closed between flushes.

This module returns the arrays in the layout of the old single outputs_XX.h5
(as h5py shows them), the species stacked on the last axis, so that code
written for that file keeps working:

    run = SplitRun('outputs')
    t, q = run.series('hflux_x')          # q[nt, Na]: <sim>-<sp>_hflux_x.h5 of every species
    t, phi = run.frame('phi', 3)          # phi[z, kx, ky] (file <sim>-field_3.h5), kx in FFT order
    t, n0 = run.frame('M0', 3)            # n0[z, kx, ky, a]: <sim>-<sp>_M0_3.h5 of every species
    t, n0 = run.frame('ion_M0', 3)        # one species: n0[z, kx, ky]
    t, mom = run.frame('moments', 1)      # N[z, kx, ky, j, p, a] from <sim>-<sp>_1.h5
    times = run.frame_times('phi')

Old quantity names are translated (ALIASES): phi, psi, dBpar (and their 2d
obmp_ / _obmp versions), Na00 (= M0) and Napj. The former particle moments
dens, upar, uper, Tpar, Tper and temp have no exact counterpart: use the gk
moments M0, M1, ... or BiMaxwellianMoments.
"""
import glob
import os
import re
import time as _time

import h5py
import numpy as np

# time series written per species (<sim>-<sp>_<name>.h5), stacked as [nt, Na]
FLAT_SERIES = ('gflux_x', 'pflux_x', 'hflux_x', 'parnl_W', 'parnl_dWdt')
# frame quantities without species index
FIELDS = ('field', 'apar', 'dbpar', 'obmp_field', 'obmp_apar', 'obmp_dbpar')
# old names -> file quantity
ALIASES = {'phi': 'field', 'psi': 'apar', 'dBpar': 'dbpar',
           'obmp_phi': 'obmp_field', 'obmp_psi': 'obmp_apar', 'obmp_dBpar': 'obmp_dbpar',
           'phi_obmp': 'obmp_field', 'psi_obmp': 'obmp_apar', 'dBpar_obmp': 'obmp_dbpar',
           'Na00': 'M0', 'obmp_Na00': 'obmp_M0', 'Na00_obmp': 'obmp_M0',
           'Napj': 'obmp_Napj', 'Napj_obmp': 'obmp_Napj'}
GONE = ('dens', 'upar', 'uper', 'Tpar', 'Tper', 'temp')


def resolve(name):
    """File quantity of a name (old names are translated, see ALIASES)."""
    name = ALIASES.get(name, name)
    if name.endswith('_obmp'):
        name = 'obmp_' + name[:-5]
    if name.replace('obmp_', '') in GONE:
        raise KeyError(f"'{name}' is no longer written: the species moments are the gk moments "
                       "M0, M1, M2par, M2perp, M2, M3par, M3perp, M3 and the sets "
                       "MaxwellianMoments, BiMaxwellianMoments, HamiltonianMoments, ...")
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


def _attr_str(a):
    return a.decode() if isinstance(a, bytes) else str(a)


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
    """The output of a run (all restarts of one timeline)."""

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
        with open_retry(self.header()) as f:
            #: the species names, in the order of the input file
            self.species = [s for s in _attr_str(f.attrs.get('species', b'')).split(',') if s]

    # ------------------------------------------------------------------ files
    def file(self, quantity, frame=None):
        """Path of <sim>-<quantity>[_<frame>].h5 (quantity as in the file name)."""
        name = f'{self.sim}-{quantity}' + ('' if frame is None else f'_{frame}') + '.h5'
        return os.path.join(self.dir, name)

    def files(self, quantity, frame=None):
        """(paths, per_species): the file of a quantity, or its file for each
        species (per_species True) when the quantity is written per species
        and no species is named (M0, hflux_x, moments, ...)."""
        q = resolve(quantity)
        if q == 'moments':                     # the phase-space state
            return [self.file(sp, frame) for sp in self.species], True
        one = self.file(q, frame)
        if q in FIELDS or os.path.exists(one) or q.split('_')[0] in self.species:
            return [one], False
        return [self.file(f'{sp}_{q}', frame) for sp in self.species], True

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
        while os.path.exists(self.files(quantity, n)[0][0]):
            n += 1
        return list(range(n))

    def frame_times(self, quantity):
        t = []
        for n in self.frames(quantity):
            with open_retry(self.files(quantity, n)[0][0]) as f:
                t.append(float(f.attrs['time']))
        return np.array(t)

    # ----------------------------------------------------------------- series
    def series(self, name, with_cstep=False):
        """time[nt], data[nt, ncomp] (and cstep[nt]) of a time series. A
        per-species series (hflux_x, ...) gives data[nt, Na], species by
        species; '<sp>_hflux_x' the one of species sp."""
        paths, _ = self.files(name)
        cols = []
        for p in paths:
            with open_retry(p) as f:
                t = f['DataStruct/timeMesh'][:]
                cols.append(f['DataStruct/data'][:])
                cs = f['DataStruct/cstep'][:]
        n = min(c.shape[0] for c in cols)   # (a running series may be one flush ahead)
        d = np.concatenate([c[:n] for c in cols], axis=1)
        t, cs = t[:n], cs[:n]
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
        with open_retry(self.files(name, frame)[0][0]) as f:
            c = f.attrs.get('components', b'')
        c = _attr_str(c)
        return c.split(',') if c else []

    # ----------------------------------------------------------------- frames
    def frame(self, quantity, n, raw=False):
        """(time, array) of frame n of a quantity.

        raw=True returns the content of the file as postgkyl sees it (real, kx
        increasing, components last; the first species for a per-species
        quantity). Otherwise the complex array in the layout of the old single
        file (as h5py shows it), kx in the FFT order of the code:
          (z,kx,ky) for a field, (z,kx,ky,a) for a moment of every species
          ((z,kx,ky) for one species, e.g. 'ion_M0'), (z,j,p,a) for Napjz,
          (z,kx,ky,j,p,a) for 'moments' (the phase-space state); the 2d
          frames without z; a moment set has its components before a.
        """
        paths, per_species = self.files(quantity, n)
        if raw:
            with open_retry(paths[0]) as f:
                return float(f.attrs['time']), f['StructGridField'][:]
        out = []
        for p in paths:
            t, c = read_frame(p)
            out.append(c)
        return t, (np.stack(out, axis=-1) if per_species else out[0])


def read_frame(path):
    """(time, complex array in the layout of the old single file) of one frame
    file: the axes reversed (z first), kx in the FFT order of the code, the
    components (if more than one) last."""
    with open_retry(path) as f:
        w = f['StructGridField'][:]
        t = float(f.attrs['time'])
        axes = _attr_str(f.attrs['axes']).split(',')
        if 'kx_fft_index' in f.get('grid', {}):
            order = f['grid/kx_fft_index'][:] - 1
        elif 'kx' in axes:
            order = _fft_order(f['grid/kx'][:])
        else:
            order = None
    c = w[..., 0::2] + 1j * w[..., 1::2]   # (A1, A2[, ...], ncomp)
    if c.shape[-1] == 1:
        c = c[..., 0]
    nax = len(axes)
    if order is not None:
        c = c[order]                      # back to the FFT order of the code
    if axes == ['kx', 'ky', 'z', 'p', 'j']:
        perm = (2, 0, 1, 4, 3)            # (z, kx, ky, j, p)
    elif axes[0] == 'kx':
        perm = (2, 0, 1) if nax == 3 else (0, 1)   # (z, kx, ky) / (kx, ky)
    else:
        perm = (2, 1, 0) if nax == 3 else (1, 0)   # (z, j, p) / (j, p)
    perm = tuple(perm) + tuple(range(nax, c.ndim))
    return t, np.transpose(c, perm)


def _fft_order(kx_sorted):
    """Indices into the increasing kx that give GYACOMO's FFT order."""
    n = kx_sorted.size
    if n == 1:
        return np.array([0])
    dk = kx_sorted[1] - kx_sorted[0]
    # FFT order: 0, 1, ..., N/2 (Nyquist, stored positive), then -(N/2-1), ..., -1
    m = np.rint(kx_sorted / dk).astype(int)
    order = []
    for k in range(n):
        target = k if k <= n // 2 else k - n
        order.append(int(np.where(m == target)[0][0]))
    return np.array(order)
