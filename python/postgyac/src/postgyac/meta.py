"""The metadata of a GYACOMO output file, as postgkyl context entries.

GYACOMO writes its metadata as root attributes of every file. postgkyl's HDF5
reader does not read them, so postgyac reads them here (with PyTables, which
postgkyl already requires) and hands them to postgkyl as the initial context
of the dataset; ``info`` then lists them.
"""
import numpy as np
import tables

#: attribute -> type in the context (postgkyl already sets time and frame)
KEYS = {
    'description': str,
    'units': str,
    'components': str,
    'axes': str,
    'contents': str,
    'definition': str,
    'quantity': str,
    'species': str,
    'sim': str,
    'jobnum': int,
    'cstep': int,
    'dt': float,
    'changeset': str,
    'commit': str,
    'branch': str,
    'builddate': str,
}


def _value(v):
    if isinstance(v, (bytes, np.bytes_)):
        return v.decode()
    if isinstance(v, np.ndarray) and v.size == 1:
        return v.item()
    if isinstance(v, np.generic):
        return v.item()
    return v


def attributes(file_name):
    """All root attributes of a GYACOMO file ({} for any other file)."""
    try:
        with tables.open_file(str(file_name), 'r') as f:
            attrs = f.root._v_attrs
            names = attrs._v_attrnamesuser
            if 'code' not in names or _value(attrs['code']) != 'gyacomo':
                return {}
            return {k: _value(attrs[k]) for k in names}
    except (OSError, tables.exceptions.HDF5ExtError):
        return {}


def context(file_name):
    """The context entries postgyac adds to a dataset loaded from file_name."""
    attrs = attributes(file_name)
    ctx = {}
    for key, typ in KEYS.items():
        if key in attrs:
            try:
                ctx[key] = typ(attrs[key])
            except (TypeError, ValueError):
                pass
    return ctx


def complex_pairs(components):
    """Names of the complex components if components are re/im pairs
    (re_<c>, im_<c>, ...; [''] for a single pair re, im), else None."""
    comps = [c for c in str(components).split(',') if c]
    if not comps or len(comps) % 2:
        return None
    re_, im_ = comps[0::2], comps[1::2]
    if not all(r == 're' or r.startswith('re_') for r in re_):
        return None
    if not all(i == ('im' + r[2:]) for r, i in zip(re_, im_)):
        return None
    return [r[3:] for r in re_]


def is_gyacomo(data):
    """Whether a dataset carries GYACOMO metadata."""
    return 'axes' in data.ctx and 'components' in data.ctx


#: context keys that info shows through display() instead of one by one
_MACHINE = ('description', 'units', 'components', 'axes', 'contents', 'jobnum',
            'cstep', 'dt', 'domain', 'changeset', 'commit', 'branch', 'builddate', 'species',
            'definition')


def _layout(ctx):
    """'Fourier coefficients on (kx, ky >= 0, z), species ion; re/im of n, upar' etc."""
    axes = [a for a in str(ctx.get('axes', '')).split(',') if a]
    comps = [c for c in str(ctx.get('components', '')).split(',') if c]
    if axes[:2] == ['kx', 'ky']:
        where = 'Fourier coefficients on (' + ', '.join(['kx', 'ky >= 0'] + axes[2:]) + ')'
    elif axes[:2] == ['x', 'y']:
        where = 'configuration space (' + ', '.join(axes) + ')'
    elif axes == ['time']:
        where = 'time series'
    else:
        where = '(' + ', '.join(axes) + ')'
    if ctx.get('species'):
        where += f", species {ctx['species']}"
    pairs = complex_pairs(ctx.get('components', ''))
    if pairs is not None:
        named = [c for c in pairs if c]
        what = 're/im' + (' of ' + ', '.join(named) if named else '')
    else:
        what = ', '.join(comps)
    return f'{where}; {what}' if what else where


def _version(ctx):
    """'GYACOMO v3.0.3-72-gcd37af7-dirty, built ...' and 'cd37af7... (+ uncommitted
    changes), branch ...', from changeset (git describe), commit, branch, builddate."""
    changeset = str(ctx.get('changeset', ''))
    code = ' '.join(['GYACOMO'] + ([changeset] if changeset else []))
    if ctx.get('builddate'):
        code += f", built {ctx['builddate']}"
    commit = str(ctx.get('commit', ''))
    if not commit and '-g' in changeset:              # files without the commit attribute
        commit = changeset.rsplit('-g', 1)[1].removesuffix('-dirty')
    if commit and changeset.endswith('-dirty'):
        commit += ' + uncommitted changes'
    if commit and ctx.get('branch'):
        commit += f", branch {ctx['branch']}"
    return code, commit


def display(ctx, all=False):
    """The context as info shows it: the GYACOMO entries as a few readable lines.

    With all, the definition of the quantity (how it is computed) and the
    file contents are added. changeset and builddate are shown here, as
    GYACOMO's, rather than by
    postgkyl, which labels them 'Created with Gkeyll'.
    """
    if 'axes' not in ctx:
        return ctx
    shown = {k: v for k, v in ctx.items() if k not in _MACHINE}
    if ctx.get('description'):
        shown['description'] = ctx['description']
    if ctx.get('units'):
        shown['units'] = ctx['units']
    shown['layout'] = _layout(ctx)
    run = [f'{k} {ctx[k]}' for k in ('jobnum', 'cstep') if k in ctx]
    if 'dt' in ctx:
        run.append(f"dt {float(ctx['dt']):.3e}")
    if run:
        shown['run'] = ', '.join(run)
    if 'changeset' in ctx or 'commit' in ctx:
        shown['code'], commit = _version(ctx)
        if commit:
            shown['commit'] = commit
    if all and ctx.get('definition'):
        shown['definition'] = ctx['definition']
    if all and ctx.get('contents'):
        shown['file contents'] = ctx['contents']
    return shown
