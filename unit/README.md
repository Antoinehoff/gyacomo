# Unit tests

Run them with

```sh
make check          # from the repository root
```

Each `test_*.f90` here is a standalone program that exercises one module and
exits non-zero if any assertion fails. `make check` builds them all and reports
a summary; the exit status is non-zero if any suite failed.

If your MPI needs a launcher even for a single rank:

```sh
make check TESTRUNNER="mpirun -np 1"
```

## What is covered

| suite | module | what it pins down |
|---|---|---|
| `test_prec_const` | `prec_const_mod` | the hand-typed constants against recomputed values |
| `test_utility` | `utility_mod` | `decomp1D` partitions exhaustively; `is_nan` / `is_inf` |
| `test_lag_interp` | `lag_interp_mod` | cubic exactness of the interpolator and its derivative, on ascending and descending grids, real, complex and 2D |
| `test_calculus` | `calculus_mod` | polynomial exactness and order of accuracy of every z stencil, the staggered half-cell offsets, and the too-few-ghosts guard |
| `test_numerics` | `numerics_mod` | `taylor_kernel_n` against the closed form `y^n exp(-y)/n!` |
| `test_coulomb_matrices` | `coulomb_matrices` | the drift-kinetic Landau, Sugama, improved Sugama and pitch-angle pair matrices built in the code against reference matrices (`fixtures/coulomb_matrices_ref.txt`, written by the standalone NumPy/SciPy script `coulomb_matrices_reference.py`) for like-species, electron-ion, ion-electron and unequal-temperature pairs up to (P,J) = (10,5), to 1e-10; for the like-species LD, SG, IS and LR operators the vanishing density, momentum (not LR) and energy rows, symmetry and a non-positive diagonal; the Lorentz limit `C_10,10 = -8/(3 sqrt(pi))` of the electron-ion test part |
| `test_coeff` | `coeff_mod` | Laguerre triple products `d_nks` against exact rational values, plus the symmetry that `build_dnjs_table` assumes |
| `test_grid` | `grid_mod` | spacings, Fourier mode ordering, ghost cell layout, index shortcuts, Simpson weights and `simpson_rule_z` |
| `test_time_integration` | `time_integration_mod` | every Butcher tableau against the Runge-Kutta order conditions for the order its name claims |
| `test_ExB_shear_flow` | `ExB_shear_flow_mod` | the shear setup, the kx remap of the fields against a reference built from the wavenumbers, and the shift that `Restore_ExB_shear_flow` rebuilds on a restart |
| `test_linear_growth` | `linear_growth_mod` | gamma and omega recovered from a field with a known eigenvalue, their invariance across a rescale, `lin_lnscale` undoing the rescaling, and a convergence test that ignores slow drifts in either gamma or omega |
| `test_bpar` | `numerics_mod`, `solve_EM_fields`, `processing_mod`, `moments_eq_rhs_mod` | the delta B_par kernels `K_j - K_{j-1}` against the closed form and against `x 2J1/l` from the Bessel intrinsics, the coupled Poisson/pressure balance operator against a hand built 2x2 inverse and the `Gamma_0 - Gamma_1` couplings, the field equation residuals of a solve from random moments, the untouched A_par-only path with BPAR off, and the hierarchy drive of dBpar alone against its closed form (run once per mode: on, off, nobeta) |
| `test_staggered_z` | `processing_mod` | with `SG = .true.`, the direction `compute_interp_z` carries every p (ghosts included) to the other z grid: half a cell down for p even, half a cell up for p odd, and the same points `compute_gradients_z` differentiates at |
| `test_adaptive_dt` | `adaptive_dt_mod` | the stability polynomial of the RK4 tableau and its extents on the real and imaginary axes, the largest stable step per eigenvalue (with unstable eigenvalues projected on the imaginary axis), the in-house Hessenberg QR on a companion and a triangular matrix, the Hermite ladder radius, the block Arnoldi kernel on an injected diagonal operator (full and truncated Krylov spaces, residuals), the step controller; then on the real RHS, per mode, the exact eigenvalue of a pure hyperdiffusion deck and the restored state (`hyperdiff`), and the ExB CFL frequency of single-mode potentials including the anti-aliasing cutoff (`cfl`) |
| `test_vmec` | `vmec_mod`, `geometry_mod`, `grid_mod` | the VMEC HDF5 reader and surface selection against the scalars stella prints for the W7-X kjm file, every Fourier derivative against a finite difference, the identities `hatB^2 = gxx gyy - gxy^2`, `J (grad x X grad y . grad z) = 1`, `J > 0`, `b.grad z > 0`, `dBdz`/`dBdy`/`dBdx` against finite differences along the tube, across field lines and across surfaces, the metric and grad-B drift coefficients against stella's `EXPECTED_OUTPUT.vmec_geometry.geometry` table (in stella's units, `Lref_opt = 'a'`), and through `readinputs`/`auxval` the twist-and-shift factor, `Lx = Ly/|Gamma|` and the parallel kx map |
| `test_adiab_e` | `numerics_mod`, `solve_EM_fields` | the adiabatic electron closure of quasineutrality on an s-alpha tube with `eps = 0.3`: the stored `<1/(P+1)>` against a rebuild from the kernels, Simpson weights and Jacobian, and for a solve from random moments that `rho - (P+1) phi` is constant along the field line for the `ky = 0` modes, that the constant is `-<phi>` and the closed form `<rho/(P+1)>/<P/(P+1)>`, that the electrons carry no flux surface averaged density, that the former `<rho/P>` shortcut would be off, and that the `ky /= 0` modes are the plain `phi = rho/(P+1)` |
| `test_landau_fluid_closure` | `closure_mod`, `moments_eq_rhs_mod` | the Faddeeva, `E_1` and `Ei` functions and the exact causal moments of the three phase-mixing ladders against scipy, the fitted closure coefficients against the same least squares done with numpy, and on a sheared s-alpha tube the `sgn(k_par)` operator on a ballooning-chain mode built from the parallel boundary map (both signs and a z-constant mode), the curvature and grad-B ghosts (sign of `omega_d`, the odd-ladder closure of the `p = P-1` curvature term, the removal of the field part of the `p = 0` ghost, truncation of the grad-B ghost on the zonal row), that the closure leaves the RHS of every `p <= P-2`, `j <= J-1` moment identical to truncation, high-order curvature responses and fits against 90-digit references (`landau_fluid_reference.py`), isolated spectra through P=128/J=64, and exact restoration of the curvature ghost and first RHS after adaptive-step initialization |
| `test_nonlinear_closure` | `closure_mod`, `nonlinear_mod` | which Laguerre couplings `(n,j,s)` of the nonlinear term each `nonlinear_closure` retains (against the documented rule for each one), and whether the ExB and flutter brackets on random fields conserve `sum_pj |N_pj|^2` of each species: to round off for `full_sum`, `anti_laguerre_aliasing_sym` and `truncation` with `nmax >= 0`, and demonstrably not for `anti_laguerre_aliasing` (`truncation` with `nmax = -1`), whose unpaired couplings leak an O(1) fraction of `sum |N||S|` (run once per closure) |
| `test_gather` | `parallel_mod` | the `gather_xyz`, `gather_xyz_real`, `gather_pjz` and `gather_pjxyz` collectives on 8 ranks for six `p x ky x z` decompositions with uneven and empty local blocks: every element gathered on rank 0 equals an encoding of its global indices (run through `MPIRUN`, see `GATHER_DIMS`) |
| `test_restart_load` | `restarts_mod` | `load_moments` on 1 to 8 ranks for seven `p x ky x z` decompositions: a (4,2) checkpoint (one phase-space file per species, written by `out_put_moments`) whose elements encode their global indices is read back by a (4,2), a (6,3) and a (2,1) run; every local element must equal the encoded value of the file (zero for moments the file does not hold) and the frame's `time`/`cstep` must be restored (mode 01 writes the file, modes 02-04 read it; see `RESTART_DIMS`, `RESTART_MODES`) |

## How the build works

`make check` re-invokes make with `OBJDIR` and `MODDIR` pointing at
`obj/unit` and `mod/unit`, so the test build never shares state with whatever
`make dp` or `make debug` last left in `obj/` and `mod/`. Runtime checks
(`-fcheck=all`) are on, so an out of bounds access in the code under test fails
the test instead of going unnoticed.

Each test links against every object of the solver except `main.o`. That means
a test may `USE` any module without the Makefile needing a per-test dependency
list.

## Adding a test

1. Write `unit/test_<something>.f90` as a `PROGRAM` that uses `test_harness`:

   ```fortran
   PROGRAM test_something
     USE prec_const, ONLY: xp
     USE test_harness
     IMPLICIT NONE
     CALL start_suite('something')
     CALL section('what this group checks')
     CALL check_real('a value', got, expected)
     CALL finish_suite
   END PROGRAM test_something
   ```

2. Add `test_<something>` to `UNIT_PROGS` in the Makefile.

The harness offers `check`, `check_int`, `check_real`, `check_real_arr`,
`check_cmpx`, `check_cmpx_arr`, and `tol_of(factor)` which returns
`factor*EPSILON(1._xp)` so tolerances stay meaningful in the single precision
build too. Tolerances default to `tol_of(1.0e3_xp)` and are relative, measured
against `max(1, |expected|)`.

If your test needs the Gyacomo communicators (`my_id`, `num_procs_z`, ...),
call `ppinit` *before* `start_suite`; the harness only initializes MPI if
nobody else has.

To feed a namelist to a `*_readinputs` routine, open `lu_in` as a scratch file
and write the namelist into it rather than leaving a file on disk — see
`test_grid.f90`.

## A caveat worth knowing

`allocate_array` in `basic_mod` allocates without deallocating first, so a
`*_readinputs` routine that allocates can only be called once per process.
That is why `test_time_integration` takes the scheme on the command line and
`make check` runs it once per scheme instead of looping inside the program.
`test_ExB_shear_flow` takes its linearity the same way, for the same reason
plus `Setup_ExB_shear_flow` allocating its own arrays unconditionally; the
modes it is run with are in `EXB_MODES` in the Makefile.
`test_bpar` likewise takes its BPAR/beta combination on the command line
(`BPAR_MODES` in the Makefile).
`test_nonlinear_closure` takes the closure the same way (`NLC_MODES`).
`test_gather` and `test_restart_load` are the multi-rank suites: `make check`
launches them with `$(MPIRUN) <nranks>` (default `mpirun -np`) once per
decomposition in `GATHER_DIMS` / `RESTART_DIMS`. The restart suite runs in the
test object directory, where it writes and removes its own `params_0N.in` and
`outputs/` (the checkpoint `gyacomo-ion_0.h5` and `gyacomo-elc_0.h5`, written by
the writer of the code, `out_put_moments`).

That test also stands up a whole run, `readinputs` then `auxval`, because the
shear touches the grids and the operators. It does *not* call `basic_data`:
that goes looking for an input file on disk and would read the command line
argument as a file index. `dt` therefore keeps the default of `basic_mod`, and
the test picks its shearing rate against whatever that default is.
