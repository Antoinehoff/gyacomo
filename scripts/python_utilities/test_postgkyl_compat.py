#!/usr/bin/env python3
"""Check that postgkyl, unmodified, reads a split GYACOMO output.

    python test_postgkyl_compat.py <split output dir>      (e.g. outputs/)

For a frame of every quantity and for every time series, the data postgkyl
loads (pg.GData) is compared with the file content, and the grid and time
postgkyl reports with the GYACOMO grid and time. Skipped (status 0) when
postgkyl is not installed; status 1 on any mismatch.
"""
import glob
import os
import re
import sys

import h5py
import numpy as np

try:
    import postgkyl as pg
except ImportError:
    print('postgkyl is not installed: skipped')
    sys.exit(0)

from gyacomo_split import SplitRun


def centres(edges):
    return 0.5 * (edges[1:] + edges[:-1])


def main(path):
    run = SplitRun(path)
    nbad = 0

    def check(label, ok):
        nonlocal nbad
        if not ok:
            nbad += 1
        print(('ok   ' if ok else 'FAIL ') + label)

    # frames: the last one of every quantity found
    quantities = sorted({re.sub(r'_\d+\.h5$', '', os.path.basename(p))[len(run.sim) + 1:]
                         for p in glob.glob(os.path.join(run.dir, f'{run.sim}-*_[0-9]*.h5'))})
    for q in quantities:
        if q in ('header', 'moments'):
            continue
        n = run.frames(q)[-1]
        t, w = run.frame(q, n, raw=True)
        d = pg.GData(run.file(q, n))
        grid = d.get_grid()
        with h5py.File(run.file(q, n), 'r') as f:
            axes = f.attrs['axes']
            axes = axes.decode() if isinstance(axes, bytes) else str(axes)
            coords = [f['grid/' + a][:] for a in axes.split(',')]
        check(f'{q}_{n}: values', np.array_equal(d.get_values(), w))
        check(f'{q}_{n}: time {d.ctx.get("time")} == {t}', d.ctx.get('time') == t)
        # (a single precision run has its grids uniform to float32 only)
        check(f'{q}_{n}: cell centres are the GYACOMO grid',
              all(np.allclose(centres(g), c, rtol=1e-6, atol=1e-6 * np.max(np.abs(c)))
                  for g, c in zip(grid, coords)))

    # series
    for s in run.series_names():
        if s.startswith('header'):
            continue
        t, data = run.series(s)
        d = pg.GData(run.file(s))
        check(f'{s}: values', np.array_equal(d.get_values(), data))
        g = d.get_grid()[0]
        check(f'{s}: time axis spans [{t[0]}, {t[-1]}]', np.isclose(g[0], t[0]) and np.isclose(g[-1], t[-1]))

    print(f'{nbad} failure(s)')
    return nbad


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(1 if main(sys.argv[1]) else 0)
