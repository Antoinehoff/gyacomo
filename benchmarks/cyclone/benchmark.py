#!/usr/bin/env python3
"""Matched local nonlinear CBC timings and full double-precision output comparison.
Requires numpy/h5py. Serial runs use wait4 peak RSS; MPI RSS is launcher-only.
"""
import argparse, json, os, platform, re, subprocess, time
from pathlib import Path
import h5py
import numpy as np


def compare(left, right):
    errors = []
    with h5py.File(left) as a, h5py.File(right) as b:
        names = []
        a.visititems(lambda n, x: names.append(n) if isinstance(x, h5py.Dataset) and n.startswith('data/var') else None)
        bnames = []
        b.visititems(lambda n, x: bnames.append(n) if isinstance(x, h5py.Dataset) and n.startswith('data/var') else None)
        if not any(n.startswith('data/var5d/moments/') for n in names):
            raise AssertionError('Full moment state missing from validation output')
        if names != bnames:
            raise AssertionError('Output dataset names differ')
        for name in names:
            x, y = a[name][...], b[name][...]
            if x.shape != y.shape:
                raise AssertionError(f'Shape mismatch: {name}')
            if x.dtype.names:
                x = x['real'] + 1j*x['imaginary']
                y = y['real'] + 1j*y['imaginary']
            if not (np.isfinite(x).all() and np.isfinite(y).all()):
                raise AssertionError(f'Nonfinite output: {name}')
            delta = np.abs(x-y)
            scale = float(np.max(np.abs(x), initial=0))
            abs_error = float(np.max(delta, initial=0))
            # Scale-aware absolute tolerance for near-zero moments and fluxes.
            passed = abs_error <= 2e-12 + 2e-10*scale
            errors.append(dict(dataset=name, max_abs=abs_error,
                               relative_max=abs_error/max(scale,1e-300), passed=passed))
    return dict(passed=all(e['passed'] for e in errors), datasets=errors)


def run(exe, deck, directory, ranks):
    directory.mkdir(parents=True)  # refuse to overwrite prior evidence
    (directory/'fort.90').write_text(deck)
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1', OMPI_MCA_btl='self,sm')
    cmd = [str(exe)] if ranks == [1,1,1] else ['mpirun','-np',str(np.prod(ranks)),str(exe),*map(str,ranks)]
    start = time.perf_counter()
    with (directory/'run.log').open('w') as log:
        proc = subprocess.Popen(cmd,cwd=directory,stdout=log,stderr=subprocess.STDOUT,env=env)
        _, status, usage = os.wait4(proc.pid,0)
        proc.returncode = os.waitstatus_to_exitcode(status)
    wall = time.perf_counter()-start
    log_text = (directory/'run.log').read_text()
    if proc.returncode or 'Normal exit' not in log_text or 'rhs is NaN/Inf' in log_text:
        raise RuntimeError(f'Run failed: {directory}/run.log')
    with h5py.File(directory/'outputs_00.h5') as f:
        profile = {k: float(v[-1]) for k,v in f['profiler'].items() if k != 'time'}
        steps = int(f['data/var0d/cstep'][-1])
        final_time = float(f['data/var0d/time'][-1])
    result = dict(wall_seconds=wall, user_seconds=usage.ru_utime, sys_seconds=usage.ru_stime,
                  peak_rss_bytes=usage.ru_maxrss*(1 if platform.system()=='Darwin' else 1024),
                  steps=steps, final_time=final_time, profile=profile)
    (directory/'metrics.json').write_text(json.dumps(result,indent=2))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline',type=Path,required=True)
    p.add_argument('--optimized',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--steps',type=int,default=200)
    p.add_argument('--repeats',type=int,default=3)
    p.add_argument('--cases',nargs='+',default=['adiabatic','kinetic'])
    p.add_argument('--ranks',type=int,nargs=3,default=[1,1,1])
    p.add_argument('--set',action='append',default=[],metavar='NAME=VALUE')
    a=p.parse_args(); a.out=a.out.resolve()
    results={}
    for case in a.cases:
        deck=(Path(__file__).parent/f'{case}.in').read_text()
        changes=[f'nrun={a.steps}','tmax=1000000','dtsave_5d=100','dtsave_3d=100',*a.set]
        for setting in changes:
            name,value=setting.split('=',1)
            deck,count=re.subn(rf'(?im)^(\s*{re.escape(name)}\s*=\s*)[^!\n]+',lambda m:m[1]+value,deck)
            if not count: raise ValueError(f'Unknown parameter {name}')
        dt=float(re.search(r'(?im)^\s*dt\s*=\s*([0-9.eE+-]+)',deck)[1])
        deck=re.sub(r'(?im)^(\s*dtsave_0d\s*=\s*)[^!\n]+',lambda m:m[1]+str(dt),deck)
        results[case]=[]
        for i in range(a.repeats):
            pair={}
            for label in (['baseline','optimized'] if i%2==0 else ['optimized','baseline']):
                directory=a.out/f'{case}-{i}-{label}'
                pair[label]=run(getattr(a,label).resolve(),deck,directory,a.ranks)
                if pair[label]['steps'] != a.steps: raise AssertionError('Incomplete run')
                print(case,i,label,json.dumps(pair[label]),flush=True)
            pair['comparison']=compare(a.out/f'{case}-{i}-baseline/outputs_00.h5',a.out/f'{case}-{i}-optimized/outputs_00.h5')
            results[case].append(pair)
            (a.out/'summary.json').write_text(json.dumps(results,indent=2))
            if not pair['comparison']['passed']: raise AssertionError('Numerical comparison failed')
    for case,pairs in results.items():
        times={label:float(np.median([x[label]['profile']['Tc_step'] for x in pairs])) for label in ['baseline','optimized']}
        print(case,times,'speedup',times['baseline']/times['optimized'])

if __name__=='__main__': main()
