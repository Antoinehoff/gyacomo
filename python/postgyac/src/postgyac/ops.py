"""The GYACOMO verbs of pgyac: ifft, part, torus.

They are ordinary postgkyl verbs (the style of postgkyl's operations/magsq.py):
marked with postgkyl's command spec, compiled into commands by postgkyl's own
compiler, run by its executor, and returning their result through the dataset's
``_result`` like every postgkyl verb. The arrays are numpy.

GYACOMO frames hold complex Fourier coefficients on (kx, ky >= 0[, z]) (or
(p, j[, z]); (kx, ky, z, p, j) for the phase-space state), one species per
file, stored as real components re/im of each complex component (one, or the
moments of a moment set such as BiMaxwellianMoments), kx increasing; the
dataset context carries the file's metadata (axes, components, units, ...).
"""
from typing import Literal

import numpy as np

from postgkyl.cli_spec import CommandSpec, Execution, Section, command
from postgkyl.gdatastate import materialize_point_values
from postgkyl.gdatastate.gdatastate import GDataState
from postgkyl.gdatastate.guards import require_field_domain

from . import meta
from . import torus as _torus

_MAP = CommandSpec(Section.VERBS, Execution.MAP_REPLACE)


def _centres(g, n):
    """Cell centres of an axis whose grid holds edges (n+1) or points (n)."""
    g = np.asarray(g, dtype=float)
    return 0.5 * (g[1:] + g[:-1]) if g.size == n + 1 else g


def _edges(c):
    c = np.asarray(c, dtype=float)
    d = c[1] - c[0] if c.size > 1 else 1.0
    return np.concatenate([c - 0.5 * d, [c[-1] + 0.5 * d]])


def _complex_pairs(data, verb):
    """(values as complex components, names of the components) of a GYACOMO frame."""
    pairs = meta.complex_pairs(data.ctx.get('components', ''))
    if pairs is None:
        raise ValueError(f"{verb} needs a GYACOMO frame of complex values (components "
                         f"re/im pairs), got components '{data.ctx.get('components')}'")
    v = np.asarray(data.values)
    c = v[..., 0::2] + 1j * v[..., 1::2]
    names = [s if s else data.ctx.get('quantity', 'value') for s in pairs]
    return c, names


@command(_MAP)
def ifft(data: GDataState,
         *,
         inplace: bool = False,
         tag: str | None = None,
         label: str | None = None):
    """Fourier (kx, ky) coefficients of a GYACOMO frame to the real field on (x, y).

    The ky >= 0 half-spectrum is completed by Hermitian symmetry and
    transformed back on the real-space grid of the modes: Nx = Nkx points in
    x and Ny = 2 (Nky - 1) in y, over the box Lx = 2 pi/dkx, Ly = 2 pi/dky
    (x, y in rho_s, centred). The other axes (z) are unchanged. The result has
    one real component per complex component (one for a field or a single
    moment, several for a moment set). On this grid the
    Nyquist modes keep their real part only, as in any real transform.

    Args:
      data: a GYACOMO frame with axes (kx, ky[, ...]), e.g. field, ion_M0, obmp_field.
      inplace: mutate and return ``data`` instead of a new dataset.
      tag: optional tag for the returned dataset.
      label: optional label for the returned dataset.

    Returns:
      The real field on (x, y[, z]).
    """
    require_field_domain(data, 'ifft', 'raw coefficients are not field values')
    axes = str(data.ctx.get('axes', '')).split(',')
    if axes[:2] != ['kx', 'ky']:
        raise ValueError(f"ifft needs a GYACOMO frame with axes (kx, ky, ...), got '{data.ctx.get('axes')}'")
    data = materialize_point_values(data, inplace=inplace)
    c, names = _complex_pairs(data, 'ifft')             # (nkx, nky, ..., na)
    nkx, nky = c.shape[0], c.shape[1]
    kx = _centres(data.grid[0], nkx)
    ky = _centres(data.grid[1], nky)
    dkx = kx[1] - kx[0] if nkx > 1 else 1.0
    dky = ky[1] - ky[0] if nky > 1 else 1.0
    nx = nkx
    ny = max(2 * (nky - 1), 1)
    spec = np.zeros((nx, ny // 2 + 1) + c.shape[2:], complex)
    spec[np.rint(kx / dkx).astype(int) % nx, :nky] = c
    f = np.fft.irfft2(spec, s=(nx, ny), axes=(0, 1)) * (nx * ny)
    f = np.fft.fftshift(f, axes=(0, 1))                 # x and y from -L/2
    Lx, Ly = 2 * np.pi / dkx, 2 * np.pi / dky
    x = -Lx / 2 + Lx * np.arange(nx) / nx
    y = -Ly / 2 + Ly * np.arange(ny) / ny
    grid = [_edges(x), _edges(y)] + [np.asarray(g) for g in data.grid[2:]]
    out = data._result(grid, f, inplace=inplace, tag=tag, label=label,
                       axes=','.join(['x', 'y'] + axes[2:]),
                       components=','.join(names),
                       domain='configuration')
    out.ctx.pop('contents', None)   # it described the file's Fourier layout
    return out


@command(_MAP)
def part(data: GDataState,
         *,
         comp: str | None = None,
         part: Literal['re', 'im', 'abs', 'abs2', 'phase'] = 'abs',
         inplace: bool = False,
         tag: str | None = None,
         label: str | None = None):
    """Real, imaginary part, modulus or phase of a GYACOMO frame.

    A GYACOMO frame stores complex values as re/im components (one pair, or
    one per moment of a moment set); this keeps the axes and turns each re/im
    pair into one real component.

    Args:
      data: a GYACOMO frame of complex values (e.g. field, ion_M0, ion_BiMaxwellianMoments).
      comp: the component to keep, by name (e.g. Tpar/m) or index (default: all).
      part: re, im, abs (modulus), abs2 (modulus squared) or phase.
      inplace: mutate and return ``data`` instead of a new dataset.
      tag: optional tag for the returned dataset.
      label: optional label for the returned dataset.

    Returns:
      One real component per kept component.
    """
    require_field_domain(data, 'part', 'raw coefficients are not field values')
    data = materialize_point_values(data, inplace=inplace)
    c, names = _complex_pairs(data, 'part')
    if comp is not None:
        if comp in names:
            k = names.index(comp)
        else:
            try:
                k = int(comp)
            except ValueError:
                raise ValueError(f"component '{comp}' not in {names}") from None
        c, names = c[..., k:k + 1], [names[k]]
    v = {'re': np.real, 'im': np.imag, 'abs': np.abs,
         'abs2': lambda a: np.abs(a) ** 2, 'phase': np.angle}[part](c)
    out = data._result(data.grid, v, inplace=inplace, tag=tag, label=label,
                       components=','.join(f'{part}_{n}' for n in names))
    out.ctx.pop('contents', None)   # it described the file's re/im layout
    return out


@command(_MAP)
def torus(data: GDataState,
          *,
          view: Literal['rz', '3d', 'phitheta'] = 'rz',
          rho_star: float | None = None,
          phi_tor: float = 0.0,
          phi_span: float = 1.5 * np.pi,
          nphi: int = 128,
          comp: int = 0,
          geometry: str | None = None,
          tag: str | None = None,
          label: str | None = None):
    """Map a configuration-space GYACOMO field onto the torus (postgkyl's map_to_torus).

    The field-line map is read from <sim>-geometry.h5 next to the frame
    (s-alpha and Miller geometries); postgkyl's map_to_torus_rz, _3d or
    _phitheta does the mapping. postgkyl repeats the y domain around the torus
    without twist-shift: the copies meet with a jump unless Ly rho_star |dphidy|
    divides 2 pi.

    Args:
      data: a configuration-space frame with axes (x, y, z) (after ifft).
      view: rz (poloidal cross-section), 3d (toroidal wedge) or phitheta (one flux surface).
      rho_star: rho_s/L_ref (default: from the geometry file).
      phi_tor: toroidal angle of the R-Z cut, or start of the 3d wedge.
      phi_span: toroidal extent of the 3d wedge.
      nphi: number of toroidal samples (3d, phitheta).
      comp: component to map (index).
      geometry: geometry file (default: <sim>-geometry.h5 next to the frame).
      tag: optional tag for the returned dataset.
      label: optional label for the returned dataset.

    Returns:
      The postgkyl dataset of the mapped field.
    """
    import postgkyl as pg
    if str(data.ctx.get('axes', '')).split(',')[:3] != ['x', 'y', 'z']:
        raise ValueError("torus needs a configuration-space frame with axes (x, y, z): run ifft first")
    v = np.asarray(data.values)
    x = _centres(data.grid[0], v.shape[0])
    y = _centres(data.grid[1], v.shape[1])
    z = _centres(data.grid[2], v.shape[2])
    grid = [_edges(x), _edges(y), _edges(z)]
    field = _torus.modal_p0(grid, v, ctx={k: data.ctx[k] for k in ('time', 'frame') if k in data.ctx})
    geo = _torus.geometry(_torus.geometry_file(data, geometry), x, y, rho_star=rho_star)
    if view == 'rz':
        proj = pg.resolve_rz_projection(field, geo)
        out = pg.map_to_torus_rz(field, projection=proj, phi_tor=phi_tor, comp=comp)
    elif view == '3d':
        proj = pg.resolve_torus_projection(field, geo, phi_tor=(phi_tor, phi_tor + phi_span), nphi=nphi)
        out = pg.map_to_torus_3d(field, projection=proj, comp=comp)
    else:
        proj = pg.resolve_phitheta_projection(field, geo, nphi=nphi)
        out = pg.map_to_torus_phitheta(field, projection=proj, comp=comp)
    if tag is not None:
        out.set_tag(tag)
    if label is not None:
        out._custom_label = label
    return out
