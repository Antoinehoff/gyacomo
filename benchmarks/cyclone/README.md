# Cyclone nonlinear performance comparison

This benchmark compares the working implementation with the original `antoineverse` commit `44b6fbdd66d5dcface82f391c158332376cbad32`. Both executables use double precision, GNU Fortran 16.2.0, `-O3 -ffree-line-length-0 -cpp`, the same MPI and FFTW libraries, and identical input decks for each comparison. The implementation changes remain uncommitted.

## Run the comparison

The input decks retain the repository Cyclone example's 64 × 48 × 16 spatial grid, `pmax=4`, `jmax=1`, s-alpha geometry, Dougherty collisions, and nonlinear RK4 evolution. `kinetic.in` adds a kinetic electron species with `sigma=0.016502850884964` and uses `dt=0.0002`; the adiabatic case uses `dt=0.01`. Both have `beta=0`. These are performance and regression cases at the example's moment resolution, rather than a resolution study of saturated transport.

The runner enables double-precision diagnostics, writes the full initial and final moment states, and samples scalar diagnostics every step. It alternates executable order across repetitions. Output directories must be new, so reruns cannot silently overwrite evidence.

From the repository root, using a Python environment containing NumPy and h5py:

```sh
python benchmarks/cyclone/benchmark.py \
  --baseline /path/to/original/gyacomo23_dp \
  --optimized /path/to/optimized/gyacomo23_dp \
  --out benchmarks/cyclone/results/new-comparison \
  --steps 200 --repeats 3
```

Use `--cases adiabatic` or `--cases kinetic` to select one case. `--set NAME=VALUE` overrides an existing input parameter. `--ranks Np Nky Nz` enables an MPI decomposition; the three numbers multiply to the total process count. MPI peak RSS from the runner describes the launcher, so only single-process RSS is reported as solver memory usage.

For a longer trajectory comparison, use `--steps 1000 --repeats 1`. For the regression matrix:

```sh
python benchmarks/cyclone/validate.py \
  --baseline /path/to/original/gyacomo23_dp \
  --optimized /path/to/checked/gyacomo \
  --out benchmarks/cyclone/results/new-validation

python benchmarks/cyclone/validate.py \
  --baseline /path/to/original/gyacomo23_dp \
  --optimized /path/to/checked/gyacomo \
  --out benchmarks/cyclone/results/new-mpi-validation --mpi
```

The checked executable used in this evaluation was compiled with `-O1 -g -fcheck=all -fbacktrace -ffree-line-length-0`. `make check` runs the unit suite with those checks enabled. The standalone validation matrix compares all seven RK schemes, staggered grids with the full nonlinear Laguerre sum, electromagnetic fields including BPAR, imposed shear, an imposed zonal flow, second-order parallel diffusion on nonadiabatic moments, and adaptive stepping. MPI validation splits Hermite, binormal, and parallel coordinates separately across two ranks.

## Local build setup

On this machine the existing libraries are in `/Users/ahoffman/gyacomo/lib`. The release build command is:

```sh
make dp LIBDIR=/Users/ahoffman/gyacomo/lib LAPACKDIR=/opt/homebrew/opt/lapack/lib
```

The original source was exported with `git archive antoineverse` into a separate directory and built with the same command and library overrides. This leaves the current branch untouched. The ignored `src/srcinfo/Makefile` was restored from the other local checkout for both builds; it only generates version metadata. The ignored VMEC fixture was likewise restored from `/Users/ahoffman/gyacomo/unit/fixtures/wout_w7x_kjm.h5` for the unit suite.

The `results/` directory contains the local executables, raw HDF5 outputs, logs, metrics, and analysis environment and is ignored by Git. Compact measurement summaries and the performance report are retained alongside this README.
