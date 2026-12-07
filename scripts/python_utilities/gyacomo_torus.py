#!/usr/bin/env python3
"""Draw a GYACOMO flux tube on the torus with postgkyl (unmodified).

postgkyl's map_to_torus_rz / map_to_torus_3d / map_to_torus_phitheta take a
geometry (R, Z, toroidal angle on the field-aligned grid) and a real-space
modal field. This module builds both from a split GYACOMO output, through
postgkyl's public API only (pg.Geometry, pg.GData, pg.resolve_*_projection):

    import gyacomo_torus as gt
    field, geo = gt.load('outputs/gyacomo-phi_12.h5', rho_star=1/300)
    rz = field.map_to_torus_rz(projection=pg.resolve_rz_projection(field, geo), phi_tor=0.)
    rz.plot()

or from the command line:

    python gyacomo_torus.py outputs/gyacomo-phi_12.h5 --rz --rho_star 0.003 --saveas phi_rz.png

The geometry is read from <sim>-geometry.h5 (written by split runs). It maps
the tube to first order in its width, x and y being in rho_s:

    R   = R(z)   + x rho_star dRdx(z)          (same for Z)
    phi = phi(z) + x rho_star dphidx(z) + y rho_star dphidy

R and Z are in L_ref (the length unit of the geometry, e.g. the major radius
for Miller with major_R = 1). rho_star = rho_s/L_ref is written in the
geometry file when &UNITS gives the reference values; otherwise give it.
The map is available for 's-alpha' and 'miller' (attribute fieldline_map).
postgkyl repeats the y domain around the torus without twist-shift, so the
copies of the tube meet with a jump unless Ly rho_star |dphidy| divides 2 pi.
"""
import argparse
import os
import sys

import h5py
import numpy as np

from gyacomo_split import SplitRun


def _attr(f, k):
    v = f.attrs[k]
    return v.decode() if isinstance(v, bytes) else v


def realspace(frame_file, comp=0, upsample=1):
    """Real field f(x, y, z) of a 3d split frame (complex component comp, i.e.
    species index for the species quantities), and its grids x, y (rho_s), z.

    The (kx, ky >= 0) spectrum is completed by Hermitian symmetry and
    transformed back; upsample > 1 pads with zeros for a smoother picture.
    """
    with h5py.File(frame_file, 'r') as f:
        w = f['StructGridField'][:]
        if _attr(f, 'axes') != 'kx,ky,z':
            raise ValueError(f'{frame_file} is not a (kx, ky, z) frame')
        kx = f['grid/kx'][:]
        ky = f['grid/ky'][:]
        z = f['grid/z'][:]
    c = w[..., 2 * comp] + 1j * w[..., 2 * comp + 1]      # (kx increasing, ky, z)
    nkx, nky, nz = c.shape
    dkx = kx[1] - kx[0] if nkx > 1 else 1.0
    dky = ky[1] - ky[0] if nky > 1 else 1.0
    nx = upsample * nkx if nkx > 1 else 1
    ny = upsample * 2 * (nky - 1) if nky > 1 else 1
    # place the modes on the FFT grid of the padded transform
    spec = np.zeros((nx, ny // 2 + 1, nz), complex)
    mkx = np.rint(kx / dkx).astype(int)
    spec[mkx % nx, :nky, :] = c
    f3 = np.fft.irfft2(spec, s=(nx, ny), axes=(0, 1)) * nx * ny
    Lx, Ly = 2 * np.pi / dkx, 2 * np.pi / dky
    x = -Lx / 2 + Lx * np.arange(nx) / nx
    y = -Ly / 2 + Ly * np.arange(ny) / ny
    f3 = np.fft.fftshift(f3, axes=(0, 1))                # x, y from -L/2
    return x, y, z, f3


def geometry(outdir_or_run, x, y, rho_star=None, sim=None):
    """pg.Geometry of the tube on the points (x, y, z(geometry file))."""
    import postgkyl as pg
    run = outdir_or_run if isinstance(outdir_or_run, SplitRun) else SplitRun(outdir_or_run, sim=sim)
    with h5py.File(run.file('geometry'), 'r') as f:
        if int(f.attrs['fieldline_map']) != 1:
            raise ValueError(f"no field-line map for geometry '{_attr(f, 'geometry')}' "
                             "(available for s-alpha and miller)")
        g = {k: f['geometry/' + k][:] for k in ('R', 'Z', 'dRdx', 'dZdx', 'phi', 'dphidx')}
        z = f['grid/z'][:]
        dphidy = float(f.attrs['dphidy'])
        if rho_star is None:
            rho_star = float(f.attrs['rho_star'])
            if rho_star <= 0:
                raise ValueError('rho_star is not in the geometry file (no &UNITS references): give it')
    X, Y, Zg = np.meshgrid(x, y, z, indexing='ij')
    s = rho_star
    R = g['R'][None, None, :] + X * s * g['dRdx'][None, None, :]
    Zc = g['Z'][None, None, :] + X * s * g['dZdx'][None, None, :]
    phi = g['phi'][None, None, :] + X * s * g['dphidx'][None, None, :] + Y * s * dphidy
    phi = np.angle(np.exp(1j * phi))                      # wrapped, as Gkeyll writes it
    return pg.Geometry(coords=[np.asarray(x), np.asarray(y), np.asarray(z)],
                       major_r=R, vert_z=Zc, phi=phi, corner=None)


def to_gdata(x, y, z, f3, **ctx):
    """p = 0 modal pg.GData of point values f3 on the cell centres x, y, z."""
    import postgkyl as pg

    def edges(c):
        d = c[1] - c[0]
        return np.concatenate([c - d / 2, [c[-1] + d / 2]])

    field = pg.GData(ctx={'basis_type': 'serendipity', 'poly_order': 0,
                          'value_form': 'modal', **ctx})
    # the orthonormal p = 0 basis function of Gkeyll is 2^(-d/2) in d dimensions
    field.push([edges(x), edges(y), edges(z)], (f3 * 2.0 ** 1.5)[..., None])
    return field


def load(frame_file, rho_star=None, comp=0, upsample=2):
    """(field, geometry) of a 3d split frame, ready for postgkyl's map_to_torus_*."""
    run = SplitRun(frame_file)
    x, y, z, f3 = realspace(frame_file, comp=comp, upsample=upsample)
    with h5py.File(frame_file, 'r') as f:
        ctx = {'time': float(f.attrs['time']), 'frame': int(f.attrs['frame'])}
    return to_gdata(x, y, z, f3, **ctx), geometry(run, x, y, rho_star=rho_star)


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('frame', help='3d split frame, e.g. outputs/gyacomo-phi_12.h5')
    p.add_argument('--rho_star', type=float, default=None, help='rho_s/L_ref (default: from the geometry file)')
    p.add_argument('--comp', type=int, default=0, help='species index (species quantities)')
    p.add_argument('--upsample', type=int, default=2, help='zero padding factor in kx, ky')
    p.add_argument('--phi_tor', type=float, default=0.0, help='toroidal angle of the R-Z cut')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--rz', action='store_true', help='poloidal cross-section (default)')
    mode.add_argument('--3d', dest='three_d', action='store_true', help='toroidal wedge (pyvista)')
    mode.add_argument('--phitheta', action='store_true', help='one flux surface in (phi, theta)')
    p.add_argument('--saveas', default=None, help='image file (default: shown on screen)')
    a = p.parse_args()

    import postgkyl as pg
    field, geo = load(a.frame, rho_star=a.rho_star, comp=a.comp, upsample=a.upsample)
    show = dict(saveas=a.saveas, no_show=a.saveas is not None)
    if a.three_d:
        proj = pg.resolve_torus_projection(field, geo, phi_tor=(0.0, 1.5 * np.pi))
        field.map_to_torus_3d(projection=proj).pyvista(surface=True, no_normalize=True, **show)
    elif a.phitheta:
        proj = pg.resolve_phitheta_projection(field, geo)
        field.map_to_torus_phitheta(projection=proj).plot(**show)
    else:
        proj = pg.resolve_rz_projection(field, geo)
        field.map_to_torus_rz(projection=proj, phi_tor=a.phi_tor).plot(**show)


if __name__ == '__main__':
    sys.exit(main())
