"""The flux tube of a GYACOMO run on the torus, through postgkyl's map_to_torus.

<sim>-geometry.h5 holds the field-line map, to first order in the tube width
(x and y in rho_s, R and Z in L_ref):

    R   = R(z)   + x rho_star dRdx(z)          (same for Z)
    phi = phi(z) + x rho_star dphidx(z) + y rho_star dphidy

This module turns it into a postgkyl Geometry on given (x, y) points; postgkyl
does the mapping. Available for s-alpha and Miller (attribute fieldline_map).
"""
import os

import numpy as np
import tables

import postgkyl as pg

from .meta import _value


def geometry_file(data, path=None):
    """<sim>-geometry.h5 next to the file data was loaded from (or path)."""
    if path:
        return path
    source = getattr(data, '_file_name', '') or ''
    sim = data.ctx.get('sim', 'gyacomo')
    return os.path.join(os.path.dirname(source) or '.', f'{sim}-geometry.h5')


def geometry(file_name, x, y, rho_star=None):
    """pg.Geometry of the tube on the points (x, y, z of the geometry file)."""
    with tables.open_file(file_name, 'r') as f:
        attrs = f.root._v_attrs
        if int(_value(attrs['fieldline_map'])) != 1:
            raise ValueError(f"no field-line map for the geometry '{_value(attrs['geometry'])}' "
                             "(available for s-alpha and miller)")
        g = {k: f.get_node('/geometry/' + k).read() for k in ('R', 'Z', 'dRdx', 'dZdx', 'phi', 'dphidx')}
        z = f.get_node('/grid/z').read()
        dphidy = float(_value(attrs['dphidy']))
        if rho_star is None:
            rho_star = float(_value(attrs['rho_star']))
            if rho_star <= 0:
                raise ValueError('rho_star is not in the geometry file (no &UNITS references): '
                                 'give it (--rho_star)')
    X, Y, _ = np.meshgrid(x, y, z, indexing='ij')
    s = rho_star
    R = g['R'][None, None, :] + X * s * g['dRdx'][None, None, :]
    Z = g['Z'][None, None, :] + X * s * g['dZdx'][None, None, :]
    phi = g['phi'][None, None, :] + X * s * g['dphidx'][None, None, :] + Y * s * dphidy
    phi = np.angle(np.exp(1j * phi))                      # wrapped, as Gkeyll writes it
    return pg.Geometry(coords=[np.asarray(x), np.asarray(y), np.asarray(z)],
                       major_r=R, vert_z=Z, phi=phi, corner=None)


def modal_p0(grid, values, ctx=None):
    """p = 0 modal pg.GData of point values on the cells of grid (edges)."""
    field = pg.GData(ctx={**(ctx or {}), 'basis_type': 'serendipity', 'poly_order': 0,
                          'value_form': 'modal'})
    # Gkeyll's orthonormal p = 0 basis function is 2^(-d/2) in d dimensions
    field.push([np.asarray(g) for g in grid], values * 2.0 ** (0.5 * len(grid)))
    return field
