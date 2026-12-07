#!/usr/bin/env python3
"""Check that a split output holds the same data as a single outputs_XX.h5.

Run the same deck twice, once with output_style = 'single' and once with
output_style = 'split', then:

    python compare_output_styles.py single_run/outputs_00.h5 split_run/outputs

Every time trace, frame and moments array of the single file is compared with
its split counterpart (rebuilt in the single layout by gyacomo_split.SplitRun),
and the header content (input attributes, grids, metric) with the header file.
The profiler timings, which differ between two runs, are only counted.
Exits with status 1 on any difference.
"""
import sys

import h5py
import numpy as np

from gyacomo_split import SplitRun, FLAT_SERIES

SKIP_ATTRS = {'execdate', 'cpu_time', 'version', 'branch', 'host', 'arnoldi_time',
              'output_style', 'output_dir', 'sim_name', 'flush_every', 'flush_seconds'}


def main(single, splitdir, rtol=0.0):
    run = SplitRun(splitdir)
    nbad = 0
    nchk = 0

    def bad(msg):
        nonlocal nbad
        nbad += 1
        print('DIFF', msg)

    def same(a, b):
        return np.array_equal(a, b) if rtol == 0 else np.allclose(a, b, rtol=rtol, atol=0)

    with h5py.File(single, 'r') as s, h5py.File(run.header(), 'r') as h:
        # ---------------------------------------------------- header content
        def visit(name, obj):
            nonlocal nchk
            if name.startswith(('data/var', 'profiler', 'files')):
                return
            if name not in h:
                bad(f'{name} missing from the header')
                return
            for k, v in obj.attrs.items():
                if k in SKIP_ATTRS:
                    continue
                if k not in h[name].attrs:
                    bad(f'{name}:{k} missing from the header')
                elif not np.array_equal(np.asarray(v), np.asarray(h[name].attrs[k])):
                    bad(f'{name}:{k} {v} != {h[name].attrs[k]}')
            if isinstance(obj, h5py.Dataset):
                nchk += 1
                if not np.array_equal(obj[()], h[name][()]):
                    bad(f'{name} differs')
        s.visititems(visit)

        # ------------------------------------------------------- 0d series
        if 'data/var0d' in s:
            t0 = s['data/var0d/time'][:]
            for name in s['data/var0d']:
                if name in ('time', 'cstep'):
                    continue
                t, d, cs = run.series(name, with_cstep=True)
                ref = s['data/var0d/' + name][:]
                nchk += 1
                if not same(t, t0):
                    bad(f'var0d time of {name}')
                if not np.array_equal(cs, s['data/var0d/cstep'][:]):
                    bad(f'var0d cstep of {name}')
                got = d.reshape(-1) if name in FLAT_SERIES else (d[:, 0] if ref.ndim == 1 else d)
                if got.shape != ref.shape or not same(got, ref):
                    bad(f'var0d/{name}: {got.shape} vs {ref.shape}')
        # profiler: same samples (the timings themselves differ between runs)
        if 'profiler' in s:
            t, d = run.series('profiler')
            nchk += 1
            if not same(t, s['profiler/time'][:]):
                bad('profiler time')
            comps = run.components('profiler')
            for c in s['profiler']:
                if c != 'time' and c not in comps:
                    bad(f'profiler component {c} missing')

        # ---------------------------------------------------------- frames
        for g in ('var2d', 'var3d'):
            if 'data/' + g not in s:
                continue
            times = s[f'data/{g}/time'][:]
            for q in s['data/' + g]:
                if q in ('time', 'cstep'):
                    continue
                keys = sorted(s[f'data/{g}/{q}'].keys())
                if len(keys) != len(run.frames(q)):
                    bad(f'{g}/{q}: {len(keys)} frames vs {len(run.frames(q))}')
                for k in keys:
                    n = int(k) - 1
                    ref = s[f'data/{g}/{q}/{k}'][()]
                    ref = ref['real'] + 1j * ref['imaginary']
                    t, got = run.frame(q, n)
                    nchk += 1
                    if t != times[n]:
                        bad(f'{g}/{q}/{k}: time {t} vs {times[n]}')
                    if got.shape != ref.shape or not same(got, ref):
                        bad(f'{g}/{q}/{k}: {got.shape} vs {ref.shape}')

        # --------------------------------------------------------- moments
        if 'data/var5d/moments' in s:
            keys = sorted(s['data/var5d/moments'].keys())
            if len(keys) != len(run.frames('moments')):
                bad(f'moments: {len(keys)} frames vs {len(run.frames("moments"))}')
            for k in keys:
                n = int(k) - 1
                ref = s[f'data/var5d/moments/{k}'][()]
                ref = ref['real'] + 1j * ref['imaginary']
                t, got = run.frame('moments', n)
                nchk += 1
                if t != s[f'data/var5d/moments/{k}'].attrs['time']:
                    bad(f'moments/{k}: time')
                if not same(got, ref):
                    bad(f'moments/{k} differs')

    print(f'{nchk} datasets compared, {nbad} difference(s)')
    return nbad


if __name__ == '__main__':
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    sys.exit(1 if main(sys.argv[1], sys.argv[2]) else 0)
