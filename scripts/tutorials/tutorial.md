## Running Gyacomo Tutorial
This tutorial provides guidance on running Gyacomo in a new installation. It is designed to be used in conjunction with the `new_prob.sh` script, providing a refresher on the basics of Gyacomo commands.
It is meant to be followed once `sh new_prob.sh` has been run in `/gyacomo` which creates an example problem directory `/gyacomo/simulations/problem_01`. The following commands are expected to be run from the example problem directory.

### How to Run the Code Locally After Executing `new_prob.sh` in `/gyacomo` Directory?
The executable takes options only (any order); `./gyacomo.exe -h` lists them:
```
gyacomo [-i FILE] [-r N|last] [--dp N] [--dy N] [--dz N] [-h] [--version]
```
- For a single-core run, execute:
    ```bash
    ./gyacomo.exe -i fort_00.90
    ```
    Without `-i`, the code reads `params.in` (or `fort.90`) in the current directory.
- For a multi-core run, use:
    ```bash
    mpirun -np N ./gyacomo.exe --dp np --dy nky --dz nz -i fort_00.90
    ```
    Here, `N` is the total number of processes, `np` is the number in the `p` direction (Hermite polynomials), `nky` the number in the poloidal wavenumbers, and `nz` the number in the parallel planes. The relation `N = np x nky x nz` must be satisfied; the options not given are 1 along p and z and the rest along ky.

#### Examples
- Multi-core run with 2 cores in Hermite, 4 in ky, 1 in z, reading the file `fort_00.90`:
    ```bash
    mpirun -np 8 ./gyacomo.exe --dp 2 --dy 4 -i fort_00.90
    ```
- Same as above but redirecting the standard terminal output to the file `out_00.txt` and running in the background:
    ```bash
    mpirun -np 8 ./gyacomo.exe --dp 2 --dy 4 -i fort_00.90 > out_00.txt &
    ```
    You can monitor the simulation progress with:
    ```bash
    tail -f out_00.txt
    ```

### How to Stop the Simulation?
Here are the stopping conditions of GYACOMO: 
- A nan (overflow) is detected in any field, this can be caused by a too high `dt` (CFL condition) or an unsufficient resolution (`Nkx`, `Nky`, `Nz`)
- The simulation run time exceeds the time defined in `max_runtime` (`&TIME_STEPPING`).
- The simulation reaches the final time `t_end` (`&TIME_STEPPING`).
- The adaptive time step failed `num_failures_max` times in a row (a step below `dt_failure_tol` times the first one).
- A file named `mystop`is present in the current directory.
Thus, you can smoothly stop your current simulation by creating an empty file named `mystop` in the directory where the code runs (here `gyacomo/simulations/problem_01`):
```bash
touch mystop
```
The code checks if such a file exists every 100 steps (this is set in the `gyacomo/src/tesend.F90` module). If it finds it, it will run the ending procedure and remove the file from the directory. 

### Checking the Output
The code writes its output in the folder `outputs/` (`output_dir` in `&DIAGNOSTICS`), one small HDF5 file per quantity, Gkeyll-style. How often is set in `&TIME_STEPPING`: `num_frames` frames over `t_end`, with `write_3d_frequency`, `write_2d_frequency` and `write_5d_frequency` frames of each kind per frame, and `int_diag_calc_num` time-series samples (the terminal prints `print_frequency` progress lines per frame):
- `gyacomo-header_0.h5`: input parameters, grids and metric of the run (one per restart);
- `gyacomo-ion_hflux_x.h5`, `gyacomo-elc_hflux_x.h5`, `gyacomo-lin_gamma.h5`, ...: time series (fluxes per species, growth rates, profiler, ...), appended every `flush_every` samples or `flush_seconds` of wall time;
- `gyacomo-field_3.h5` (phi), `gyacomo-ion_M0_3.h5` (gyrocenter density), `gyacomo-ion_obmp_M0_3.h5`, ...: one quantity of one 3d (or outboard-midplane 2d) frame; the moments of each species are Gkeyll's gk moments, chosen with `diag_moments_` in `&SPECIES`;
- `gyacomo-ion_2.h5`, `gyacomo-elc_2.h5`: the phase-space state of each species, which is also the restart checkpoint.

Every file can be read while the simulation runs. The Python helpers (`load_data.py`, `gyacomo_split.py`) read this folder (and old `outputs_XX.h5` files), and postgkyl reads the frame and series files as they are (e.g. `pgkyl outputs/gyacomo-ion_hflux_x.h5 plot`).

Once the simulation is finished, the Python script `minimal_analysis.py` provides a basic example of result analysis. If you followed the tutorial, you should be able to obtain plots by typing:
```bash
python minimal_analysis.py
```

### Restarting a Simulation
As in Gkeyll, a run is restarted from one of its phase-space frames with `-r`:
```bash
mpirun -np 8 ./gyacomo.exe --dp 2 --dy 4 -i fort_01.90 -r last > out_01.txt &
```
`-r last` takes the last frame `<N>` of `outputs/gyacomo-<species>_<N>.h5`, `-r N` frame `N` (one file per species). The restart continues the same timeline in `outputs/`: the time series go on in the same files and the frame numbers continue. Restarting from an earlier frame moves the later frames into `outputs/superseded_<jobnum>/`.

The input file of the restart (here `fort_01.90`, a copy of `fort_00.90` with e.g. a larger `t_end`) may change the parameters. Keep `t_end/num_frames` (and the frequencies) if the frames should stay evenly spaced: the output times are multiples of these periods.

### Running on Marconi

You can adapt and use the provided template `submit_marconi.cmd`.