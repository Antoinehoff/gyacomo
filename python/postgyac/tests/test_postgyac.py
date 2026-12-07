"""Tests of postgyac (run with the Python environment that has postgkyl):

    cd python/postgyac && PYTHONPATH=src python -m pytest tests

Set GYACOMO_OUTPUT to an output folder of a run to also test on real files.
"""
import glob
import os

import numpy as np
import pytest
import tables
from click.testing import CliRunner

import postgkyl as pg
import postgyac as pgy
from postgyac import cli, ops
from postgkyl.cli import app as pg_app


# ------------------------------------------------------------------ helpers
def frame_file(path, coeffs, kx, ky, z, comps=('',), quantity='ion_M0', species='ion', time=1.5):
    """A file in the layout GYACOMO writes for a 3d frame of one species
    (complex coeffs[kx,ky,z,c], c the components, e.g. of a moment set)."""
    nc = coeffs.shape[-1]
    w = np.zeros(coeffs.shape[:-1] + (2 * nc,))
    w[..., 0::2], w[..., 1::2] = coeffs.real, coeffs.imag
    comps = 're,im' if nc == 1 else ','.join(f'{p}_{c}' for c in comps for p in ('re', 'im'))

    def bounds(c):
        d = c[1] - c[0] if c.size > 1 else 1.0
        return c[0] - d / 2, c[-1] + d / 2
    with tables.open_file(path, 'w') as f:
        g = f.create_group('/', 'StructGrid')
        lo, up = zip(*(bounds(c) for c in (kx, ky, z)))
        g._v_attrs.vsLowerBounds = np.array(lo)
        g._v_attrs.vsUpperBounds = np.array(up)
        g._v_attrs.vsNumCells = np.array([kx.size, ky.size, z.size], dtype=np.int32)
        f.create_array('/', 'StructGridField', w)
        t = f.create_group('/', 'timeData')
        t._v_attrs.vsTime = time
        gr = f.create_group('/', 'grid')
        for n, c in (('kx', kx), ('ky', ky), ('z', z)):
            f.create_array(gr, n, c)
        a = f.root._v_attrs
        a.code, a.sim, a.quantity, a.axes, a.components = 'gyacomo', 'gyacomo', quantity, 'kx,ky,z', comps
        if species:
            a.species = species
        a.description, a.units, a.contents = 'test density', 'normalized code units', 'test layout'
        a.definition = 'M0 = int f'
        a.jobnum, a.cstep, a.dt, a.frame = 0, 7, 0.01, 3
        a.changeset, a.commit, a.branch = 'v3.0.3-72-gcd37af7-dirty', 'cd37af7' + 33 * '0', 'main'
        a.builddate = 'Mon Dec 7 2026'


def grids(nkx=8, nky=5, nz=3, dkx=0.25, dky=0.5):
    kx = dkx * np.arange(-(nkx // 2 - 1), nkx // 2 + 1)      # GYACOMO's kx, increasing
    ky = dky * np.arange(nky)
    z = np.linspace(-np.pi, np.pi, nz, endpoint=False)
    return kx, ky, z


# -------------------------------------------------------------- CLI surface
def test_every_pgkyl_command_is_in_pgyac():
    names = set(cli.pgyac.commands)
    for c in pg_app.COMMANDS:
        assert c.name in names
    for extra in ('ifft', 'part', 'torus'):
        assert extra in names
    assert cli.pgyac.commands['load'].callback is not pg_app.cli.commands['load'].callback


def test_help_lists_pgyac_commands_then_pgkyl_help():
    out = CliRunner().invoke(cli.pgyac, ['-h']).output
    i_pgyac = out.index('pgyac commands')
    i_pgkyl = out.index('Postprocessing and plotting tool for Gkeyll data')
    assert i_pgyac < i_pgkyl
    for name in ('ifft', 'part', 'torus', 'load'):
        assert name in out[i_pgyac:i_pgkyl]


@pytest.mark.parametrize('name', ['plot', 'animate', 'plotly', 'pyvista'])
def test_plots_are_diverging_by_default(name):
    mine, theirs = cli.pgyac.commands[name], pg_app.cli.commands[name]
    assert mine.make_context(name, []).params['diverging'] is True
    assert mine.make_context(name, ['-d', 'false']).params['diverging'] is False
    assert theirs.make_context(name, []).params['diverging'] is False   # pgkyl's untouched


# ------------------------------------------------------------------ metadata
def test_load_puts_the_metadata_in_info(tmp_path):
    kx, ky, z = grids()
    f = tmp_path / 'gyacomo-ion_M0_3.h5'
    frame_file(f, np.ones((kx.size, ky.size, z.size, 1), complex), kx, ky, z)
    d = pgy.load(str(f))
    assert isinstance(d, pgy.GData)
    assert d.ctx['description'] == 'test density' and d.ctx['cstep'] == 7
    info = d.info()
    for text in ('description: test density', 'units: normalized code units',
                 'layout: Fourier coefficients on (kx, ky >= 0, z), species ion; re/im',
                 'run: jobnum 0, cstep 7, dt 1.000e-02',
                 'code: GYACOMO v3.0.3-72-gcd37af7-dirty, built Mon Dec 7 2026',
                 'commit: cd37af7' + 33 * '0' + ' + uncommitted changes, branch main'):
        assert text in info
    for hidden in ('├─ axes:', '├─ components:', 'contents', '├─ cstep:', '├─ species:', 'Gkeyll'):
        assert hidden not in info
    assert 'file contents: test layout' in d.info(all=True)
    assert 'definition: M0 = int f' in d.info(all=True) and 'definition' not in info
    assert d.ctx['axes'] == 'kx,ky,z'          # the context itself is untouched
    out = CliRunner().invoke(cli.pgyac, [str(f), 'info']).output
    assert 'description: test density' in out and 'layout: ' in out


def test_glob_gives_a_group_with_the_verbs(tmp_path):
    kx, ky, z = grids()
    for n in range(3):
        frame_file(tmp_path / f'gyacomo-field_{n}.h5', np.ones((kx.size, ky.size, z.size, 1), complex),
                   kx, ky, z, quantity='field', species=None, time=float(n))
    g = pgy.load(str(tmp_path / 'gyacomo-field_*.h5'))
    out = g.ifft().collect()
    assert out.get_values().shape[:3] == (3, kx.size, 2 * (ky.size - 1))


# ---------------------------------------------------------------------- ifft
def test_ifft_gives_the_real_field_of_the_modes(tmp_path):
    kx, ky, z = grids()
    c = np.zeros((kx.size, ky.size, z.size, 2), complex)
    ikx, iky = 5, 2                       # one mode, kx = kx[5], ky = ky[2]
    c[ikx, iky, :, 0] = 0.5 * (1 - 2j)    # component 0: cos/sin wave
    c[ikx, iky, :, 1] = 0.25              # component 1
    f = tmp_path / 'gyacomo-ion_BiMaxwellianMoments_0.h5'
    frame_file(f, c, kx, ky, z, comps=('n', 'upar'), quantity='ion_BiMaxwellianMoments')
    d = pgy.load(str(f)).ifft()
    x = 0.5 * (d.grid[0][1:] + d.grid[0][:-1])
    y = 0.5 * (d.grid[1][1:] + d.grid[1][:-1])
    X, Y = np.meshgrid(x, y, indexing='ij')
    ph = kx[ikx] * X + ky[iky] * Y
    want0 = 2 * (0.5 * np.cos(ph) + 1.0 * np.sin(ph))      # c e^{i ph} + c.c.
    want1 = 2 * 0.25 * np.cos(ph)
    v = d.get_values()
    assert v.shape == (kx.size, 2 * (ky.size - 1), z.size, 2)
    assert np.allclose(v[..., 0, 0], want0) and np.allclose(v[..., 0, 1], want1)
    assert d.ctx['axes'] == 'x,y,z' and d.ctx['components'] == 'n,upar'
    assert 'contents' not in d.ctx
    assert np.isclose(d.grid[0][-1] - d.grid[0][0], 2 * np.pi / (kx[1] - kx[0]))


def test_ifft_refuses_other_data(tmp_path):
    d = pg.GData().push([np.linspace(0, 1, 5)], np.ones((4, 1)))
    with pytest.raises(ValueError):
        ops.ifft(d)


def test_version_without_commit_attribute():
    from postgyac import meta
    shown = meta.display({'axes': 'time', 'changeset': 'v3.0.3-61-gcc4da49'})
    assert shown['code'] == 'GYACOMO v3.0.3-61-gcc4da49' and shown['commit'] == 'cc4da49'


def test_complex_components_are_re_im_pairs():
    from postgyac import meta
    assert meta.complex_pairs('re_n,im_n,re_Tpar/m,im_Tpar/m') == ['n', 'Tpar/m']
    assert meta.complex_pairs('re,im') == ['']
    assert meta.complex_pairs('ion,impurity') is None      # names starting with re/im are not pairs
    assert meta.complex_pairs('re_a,im_b') is None


# ---------------------------------------------------------------------- part
def test_part_per_component(tmp_path):
    kx, ky, z = grids()
    c = (np.arange(kx.size * ky.size * z.size * 2) + 1j).reshape(kx.size, ky.size, z.size, 2)
    f = tmp_path / 'gyacomo-elc_BiMaxwellianMoments_1.h5'
    frame_file(f, c, kx, ky, z, comps=('Tpar/m', 'Tperp/m'), quantity='elc_BiMaxwellianMoments',
               species='elc')
    d = pgy.load(str(f))
    e = d.part(comp='Tperp/m', part='abs')
    assert np.allclose(e.get_values()[..., 0], np.abs(c[..., 1]))
    assert e.ctx['components'] == 'abs_Tperp/m'
    r = d.part(part='re')
    assert np.allclose(r.get_values(), c.real)


# ----------------------------------------------------------- real GYACOMO run
REAL = os.environ.get('GYACOMO_OUTPUT')


@pytest.mark.skipif(not REAL, reason='set GYACOMO_OUTPUT to an output folder')
def test_real_output():
    phi = sorted(glob.glob(os.path.join(REAL, '*-field_[0-9]*.h5')))[-1]
    d = pgy.load(phi)
    assert 'description' in d.info()
    r = d.ifft()
    assert r.ctx['axes'].startswith('x,y')
    series = glob.glob(os.path.join(REAL, '*_hflux_x.h5'))[0]
    assert pgy.load(series).get_values().ndim == 2
    geo = glob.glob(os.path.join(REAL, '*-geometry.h5'))[0]
    with tables.open_file(geo) as f:
        mapped = int(f.root._v_attrs.fieldline_map) == 1
    if mapped and r.ctx['axes'] == 'x,y,z':
        out = r.torus(rho_star=0.005)
        assert np.isfinite(out.get_values()).any()
    # the phase-space state of a species, (kx, ky, z, p, j)
    state = sorted(glob.glob(os.path.join(REAL, '*-*_[0-9]*.h5')))
    state = [s for s in state if os.path.basename(s).split('-', 1)[1].count('_') == 1
             and not os.path.basename(s).split('-', 1)[1].startswith(('field', 'apar', 'dbpar', 'header'))]
    s = pgy.load(state[0])
    assert s.ctx['axes'] == 'kx,ky,z,p,j' and s.get_values().ndim == 6
