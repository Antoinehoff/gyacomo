#!/usr/bin/env python3
"""Short CBC regressions for RK storage, geometry parity, fields and MPI.
Use a runtime-checking optimized build to catch shape/indexing errors as well.
"""
import argparse, json, re
from pathlib import Path
from benchmark import run, compare


def set_value(deck, name, value, group=None):
    pattern=rf'(?im)^(\s*{re.escape(name)}\s*=\s*)[^!\n]+'
    deck,count=re.subn(pattern,lambda m:m[1]+str(value),deck)
    if not count:
        if group is None: raise ValueError(name)
        deck=deck.replace('&'+group, '&'+group+'\n '+name+' = '+str(value),1)
    return deck


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline',type=Path,required=True)
    p.add_argument('--optimized',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--mpi',action='store_true')
    p.add_argument('--variants',nargs='+')
    a=p.parse_args(); a.out=a.out.resolve(); results={}
    variants=[]
    if a.mpi:
        for ranks in ([1,2,1],[1,1,2],[2,1,1]):
            variants.append(('mpi-'+''.join(map(str,ranks)),[],ranks))
    else:
        for scheme in ['EE','RK2','RK3','SSP_RK3','ODE23','RK4','DOPRI5']:
            variants.append((scheme,[('numerical_scheme',repr(scheme),None)],[1,1,1]))
        variants.extend([
            ('staggered-full', [('SG','.t.',None),('jmax',3,None),('nonlinear_closure',"'full_sum'",None)],[1,1,1]),
            ('electromagnetic', [('beta',0.01,None),('BPAR','.t.','MODEL'),('jmax',3,None),('nmax',1,None)],[1,1,1]),
            ('shear', [('ExBrate',0.1,'MODEL')],[1,1,1]),
            ('zonal-flow', [('ZFrate',0.03,'MODEL'),('ikxZF',1,'MODEL')],[1,1,1]),
            ('diffusion2-h', [('N_HDz',2,'MODEL'),('HDz_h','.t.','MODEL')],[1,1,1]),
            ('adaptive', [], [1,1,1]),
        ])
    for name,changes,ranks in variants:
        if a.variants and name not in a.variants: continue
        for case in ['adiabatic','kinetic']:
            if name=='electromagnetic' and case=='adiabatic': continue
            deck=(Path(__file__).parent/f'{case}.in').read_text()
            for k,v in [('Nx',16),('Ny',12),('Nz',8),('nrun',12),('dt',0.0002),('dtsave_0d',0.0002),('dtsave_3d',0.001),('dtsave_5d',0.001)]:
                deck=set_value(deck,k,v)
            for k,v,g in changes: deck=set_value(deck,k,v,g)
            if name=='adaptive':
                deck+='\n&ADAPTIVE_DT\n use_adaptive_dt=.true.\n dt_max=0.0002\n krylov_dim=8\n/\n'
            key=name+'-'+case
            pair={}
            for label in ['baseline','optimized']:
                pair[label]=run(getattr(a,label).resolve(),deck,a.out/(key+'-'+label),ranks)
                if pair[label]['steps']!=12: raise AssertionError('Incomplete validation')
            pair['comparison']=compare(a.out/(key+'-baseline')/'outputs_00.h5',a.out/(key+'-optimized')/'outputs_00.h5')
            results[key]=pair
            (a.out/'summary.json').write_text(json.dumps(results,indent=2))
            worst=max(e['max_abs'] for e in pair['comparison']['datasets'])
            print(key,'PASS' if pair['comparison']['passed'] else 'FAIL','max_abs',worst,flush=True)
            if not pair['comparison']['passed']: raise AssertionError(key)

if __name__=='__main__': main()
