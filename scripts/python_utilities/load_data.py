import h5py
import numpy as np
import tools
import copy as cp
import gyacomo_split as gs

# Every loader below takes an output folder (default 'outputs/'; a file inside
# it works too), whose data come back in the layout of the former single file
# (see gyacomo_split.py), or an old single output file outputs_XX.h5.

def load_h5path(filename, h5path):
    with h5py.File(filename, 'r') as file:
        return file[h5path][:]

def load_data_0D(filename,dname):
    if gs.is_split(filename):
        run = gs.SplitRun(filename)
        if dname in ('time', 'cstep'):
            t, _, cs = run.series('profiler', with_cstep=True)
            return t, (t if dname == 'time' else cs)
        t, d = run.series(dname)
        if dname in gs.FLAT_SERIES:
            d = d.reshape(-1)          # Na values per sample, as in the single file
        elif d.shape[1] == 1:
            d = d[:, 0]
        return t, d
    with h5py.File(filename, 'r') as file:
        # Load time data
        time  = file['data/var0d/time']
        time  = time[:]
        var0D = file['data/var0d/'+dname]
        var0D = var0D[:]
    return time, var0D

def load_data_3D_frame(filename,dname,tframe):
    if gs.is_split(filename):
        run   = gs.SplitRun(filename)
        time  = run.frame_times(dname)
        iframe = tools.closest_index(time,tframe)
        tf, data = run.frame(dname, iframe)
        # Select the first species for species dependent fields
        if data.ndim == 4:
            data = data[:,:,:,0]
        return time,data,tf
    with h5py.File(filename, 'r') as file:
        # load time
        time  = file['data/var3d/time']
        time  = time[:]
        # find frame. Datasets are numbered from 1 while time[] is 0-based,
        # so time[i] is stored in dataset {i+1:06d}.
        iframe = tools.closest_index(time,tframe)
        tf     = time[iframe]
        dset   = f'data/var3d/{dname}/{iframe+1:06d}'
        # Load data
        try:
            data = file[dset]
        except KeyError:
            g_ = file['data/var3d/']
            raise KeyError(
                f'Dataset {dset} not found. Available fields: '
                + ', '.join(g_.keys()))
        # Select the first species for species dependent fields
        if not (dname == 'phi' or dname == 'psi' or dname == 'dBpar'):
            data = data[:,:,:,0]
        else:
            data = data[:]
        data = data['real']+1j*data['imaginary'] 
        # Load the grids
        kxgrid = file[f'data/grid/coordkx']
        kygrid = file[f'data/grid/coordky']
        zgrid  = file[f'data/grid/coordz']
    return time,data,tf

def load_data_5D_frame(filename,dname,tframe):
    if gs.is_split(filename):
        run   = gs.SplitRun(filename)
        time  = run.frame_times(dname)
        iframe = tools.closest_index(time,tframe)
        tf, data = run.frame(dname, iframe)
        return time,data,tf
    with h5py.File(filename, 'r') as file:
        # load time
        time  = file['data/var5d/time']
        time  = time[:]
        # find frame. Datasets are numbered from 1 while time[] is 0-based,
        # so time[i] is stored in dataset {i+1:06d}.
        iframe = tools.closest_index(time,tframe)
        tf     = time[iframe]
        dset   = f'data/var5d/{dname}/{iframe+1:06d}'
        # Load data
        try:
            data = file[dset]
        except KeyError:
            g_ = file['data/var5d/']
            raise KeyError(
                f'Dataset {dset} not found. Available fields: '
                + ', '.join(g_.keys()))
        # Select the first species for species dependent fields
        data = data[:]
        data = data['real']+1j*data['imaginary'] 
        # Load the grids
        kxgrid = file[f'data/grid/coordkx']
        kygrid = file[f'data/grid/coordky']
        zgrid  = file[f'data/grid/coordz']
    return time,data,tf


def load_grids(filename):
    if gs.is_split(filename):
        filename = gs.SplitRun(filename).header()
    with h5py.File(filename, 'r') as file:
        # Load the grids
        kxgrid = file[f'data/grid/coordkx'][:]
        kygrid = file[f'data/grid/coordky'][:]
        zgrid  = file[f'data/grid/coordz'][:]
        pgrid  = file[f'data/grid/coordp'][:]
        jgrid  = file[f'data/grid/coordj'][:]
        Nx     = kxgrid.size
        Nky    = kygrid.size
        Ny     = 2*(Nky-1)
        Lx     = 2*np.pi/kxgrid[1]
        Ly     = 2*np.pi/kygrid[1]
        # The domain is periodic, so the last point is not repeated: the grid
        # spacing is Lx/Nx (as in grid_mod.f90::set_xgrid), not Lx/(Nx-1).
        xgrid  = np.linspace(-Lx/2,Lx/2,Nx,endpoint=False)
        ygrid  = np.linspace(-Ly/2,Ly/2,Ny,endpoint=False)

    return xgrid,kxgrid,ygrid,kygrid,zgrid,pgrid,jgrid

def load_group(filename,group):
    data = {}
    if gs.is_split(filename):
        run = gs.SplitRun(filename)
        if group != 'var0d':
            # grid, metric, input: in the header
            return load_group(run.header(), group)
        for name in run.series_names():
            if name == 'profiler':
                continue
            data['time'], data[name] = load_data_0D(filename, name)
        return data
    with h5py.File(filename, 'r') as file:
        g_  = file[f"data/"+group]
        for key in g_.keys():
            name='data/'+group+'/'+key
            data[key] = file.get(name)[:]
    return data

def load_3Dfield(filename,field):
    data = {}
    if gs.is_split(filename):
        run = gs.SplitRun(filename)
        # keyed like the single file: frame n is dataset {n+1:06d}
        for n in run.frames(field):
            data[f'{n+1:06d}'] = run.frame(field, n)[1]
        return data
    with h5py.File(filename, 'r') as file:
        g_  = file[f"data/var3d/"+field]
        for key in g_.keys():
            name='data/var3d/'+field+'/'+key
            data[key] = file.get(name)[:]
    return data

def load_params(filename):
    if gs.is_split(filename):
        filename = gs.SplitRun(filename).header()
        with h5py.File(filename, 'r') as file:
            stdin = [k for k in file['files'].keys() if k.startswith('STDIN')][0]
            nml_str = file['files/'+stdin][0].decode('utf-8')
        return read_namelist(nml_str)
    jobid = filename[-5:-3]
    with h5py.File(filename, 'r') as file:
        nml_str = file[f"files/STDIN."+jobid][0]
        nml_str = nml_str.decode('utf-8')
        params = read_namelist(nml_str)
    return params

# Function to read all namelists from a file
def read_namelist(nml_str):
    Nspecies = 1
    all_namelists = {}
    current_namelist = None
    nml_str = nml_str.split('\n')
    for line in nml_str:
        line = line.split('!')
        line = line[0]
        if line.startswith('&'):
            current_namelist = line[1:].strip()
            if current_namelist == 'SPECIES':
                current_namelist = current_namelist + "_" + str(Nspecies)
                Nspecies = Nspecies + 1
            all_namelists[current_namelist] = {}
        elif line.startswith('/'):
            current_namelist = None
        elif current_namelist:
            parts = line.split('=')
            if len(parts) == 2:
                key = parts[0].strip()
                value = parts[1].strip().rstrip(',').strip("'").strip()
                if tools.is_convertible_to_float(value):
                    all_namelists[current_namelist][key] = float(value)
                else:
                    all_namelists[current_namelist][key] = value
    return all_namelists

def read_data_std(filename):
    # Parses the progress lines of the standard output,
    #   |t =    1.25e+01 ( 12.5%)| Pxe =    3.02e-08    | Qxi = ... | Qxe = ... |
    # (older runs: '|t = ...| Pxi = ...| ...|'). Any '| key = value |' field is
    # accepted (an adaptive run also prints ' dt = ...|'), the value being the
    # first number after '=', so the keys are whatever the run printed; the
    # completion percentage goes to 'progress'.
    dict = {"t":[],"Pxi":[],"Pxe":[],"Qxi":[],"Qxe":[]}
    with open(filename, 'r') as file:
        for line in file:
            if not line.startswith('|t ='):
                continue
            a = line.split('|')
            for i in a[1:-1]:
                b = i.split('=')
                if len(b) != 2:
                    continue
                key = b[0].strip()
                words = b[1].split()
                try:
                    val = float(words[0])
                except (ValueError, IndexError):
                    continue
                dict.setdefault(key, []).append(val)
                if key == 't' and len(words) > 1 and words[-1].endswith('%)'):
                    try:
                        dict.setdefault('progress', []).append(float(words[-1].strip('(%)')))
                    except ValueError:
                        pass

    return dict