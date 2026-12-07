"""Plot the transport time series of a run.

    python plot_transport.py outputs

Reads the per-species series <sim>-<species>_<flux>.h5 (gflux_x, pflux_x,
hflux_x) of the output folder and plots one figure per flux, one curve per
species. (pgkyl/pgyac can plot them as well: pgyac outputs/gyacomo-ion_hflux_x.h5 plot.)
"""
import glob
import os
import sys

import h5py
import matplotlib.pyplot as plt

FLUXES = ('gflux_x', 'pflux_x', 'hflux_x')

if len(sys.argv) != 2:
    print(__doc__)
    sys.exit(1)
outdir = sys.argv[1]
header = sorted(glob.glob(os.path.join(outdir, '*-header_*.h5')))[-1]
sim = os.path.basename(header).rsplit('-header_', 1)[0]
with h5py.File(header, 'r') as f:
    species = f.attrs['species']
    species = (species.decode() if isinstance(species, bytes) else str(species)).split(',')
    stdin = [k for k in f['files'].keys() if k.startswith('STDIN')][0]
    print(f['files/' + stdin][0].decode())

for flux in FLUXES:
    plt.figure()
    units = ''
    for sp in species:
        path = os.path.join(outdir, f'{sim}-{sp}_{flux}.h5')
        if not os.path.exists(path):
            continue
        with h5py.File(path, 'r') as f:
            t = f['DataStruct/timeMesh'][:]
            q = f['DataStruct/data'][:, 0]
            units = f.attrs['units']
        plt.plot(t, q, label=sp)
    plt.xlabel('time')
    plt.ylabel(f'{flux} [{units.decode() if isinstance(units, bytes) else units}]')
    plt.legend()
plt.show()
