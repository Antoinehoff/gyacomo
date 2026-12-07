# PR: a Landau-fluid closure of the Hermite–Laguerre hierarchy (`hierarchy_closure = 'landau_fluid'`)

Reviewer's guide to the changes in the working tree. The physics and the
benchmarks are in `doc/landau_fluid_closure.md` (write-up); the JPP-letter draft
lives outside the repository (writing project `gyac_landau_fluid_closure`); this file explains *what the code does, where, and why it
is written the way it is*, and reports the runtime cost.

Unrelated changes that are also in the tree and are **not** part of this PR
(separate fixes, see the end): `src/parallel_mod.f90`, `src/restarts_mod.f90`,
`unit/test_gather.f90`, `unit/test_restart_load.f90` and the matching
`Makefile`/`unit/README.md` lines.

## 1. Summary

- The gyro-moment hierarchy is closed by truncation by default: `N_pj = 0` for
  `p > P` or `j > J`. That conserves the free energy but reflects the
  velocity-space phase mixing at the last moment (no asymptotically damped collisionless eigenmodes, recurrence, slow and non-monotonic convergence of growth rates).
- This PR adds `hierarchy_closure = 'landau_fluid'`: the first non-evolved
  moment of each of the three phase-mixing ladders of the linear operator
  (parallel streaming `p -> p+1`, curvature drift `p -> p+2`, grad-B drift
  `j -> j+1`) is set to a linear combination of the last retained moments whose
  coefficients are fitted once, at start-up, to the exact causal kinetic
  response of the infinite ladder. It is the Hammett–Perkins / Smith idea
  extended to an arbitrary `(P,J)` set and to the two drift ladders of toroidal
  geometry.
- Only the rows `p >= P-1` and the column `j = J` are touched, so density,
  parallel momentum and both temperatures obey the same equations as with
  truncation for `P >= 4`, `J >= 2`. This preserves their balance equations,
  not the resolved quadratic free energy.
- Results (details in §7): slab recurrence suppression and transient damping; CBC ITG
  growth rates within 5 % with `(8,4)` where truncation is 22 % off; the ITG
  threshold of the CBC converged from `(8,4)` with about ten times fewer
  velocity-space degrees of freedom than the velocity-grid code stella;
  spurious Z-pinch branches removed; larger Rosenbluth–Hinton residual;
  collisionless electromagnetic CBC with kinetic electrons runnable (truncation
  needs `nu >= 0.02`); nonlinear CBC heat flux unchanged at `(4,2)`.
- Cost (details in §8): 3–10 % of the step time, linear and nonlinear,
  `(4,2)`–`(16,8)`; the closure's own share decreases slowly with resolution.

The October 30 review corrected high-order curvature response evaluation and
restoration of `lf_gdrift` after adaptive-step Arnoldi trials. It also distinguishes
real-axis response fitting from Smith's asymptotic matching, spectral stability
from free-energy dissipation, and transient damping fits from eigenvalues.
Historical benchmark tables and timing measurements have not all been rerun;
the old 1% slab-eigenvalue claim is withdrawn. See the write-up for the direct
P=4 and P=8 pole comparison. New startup checks do not guarantee coupled stability.

## 2. How to use it

```fortran
&CLOSURE
  hierarchy_closure = 'landau_fluid'
  nonlinear_closure = 'truncation'   ! unchanged, independent of the above
  nmax = 0
  lf_qpar   = 3        ! terms of the parallel closure  (capped at pmax)
  lf_qdrift = 2        ! terms of the curvature closure (capped at pmax/2+1)
  lf_qperp  = 2        ! terms of the grad-B closure    (capped at jmax+1)
  lf_par    = .true.   ! parallel streaming ladder
  lf_drift  = .true.   ! curvature (v_par^2) ladder
  lf_perp   = .false.  ! grad-B (mu) ladder: off by default in tokamaks (over-damps at J <= 4), on for 2D Z-pinch
  lf_mirror = .false.  ! .true.: the mirror terms of the p = P row also use the parallel ghost
  lf_zonal  = .false.  ! .true.: apply the grad-B closure on the ky = 0 row too
/
```

- Defaults are the recommended setting for `(P,J) >= (4,2)` in tokamak geometry.
  For `(2,1)`/`(3,1)` use `lf_qpar = lf_qdrift = lf_qperp = 1` (one-term closures
  are dissipative for their isolated homogeneous ladders; multi-term ones reach the density row there).
- Restrictions, enforced by `ERROR STOP` at start-up: `num_procs_z = 1` when the
  parallel closure is on (Hilbert transform along the field line), `kx` not
  distributed (always true in GYACOMO), `SG = .false.`, and the last `p` rank must
  hold at least `lf_qpar` moments. Automatic switch-offs with a message at
  `VERBOSE_LVL >= 1`: parallel closure off when `Nz <= 4` or `deltap /= 1`,
  curvature closure off when `k_cB = 0`, grad-B closure off when `k_gB = 0` or
  `jmax = 0`.
- The fitted coefficients are printed at start-up (`VERBOSE_LVL >= 1`) and the
  `lf_*` inputs are written to `/data/input/closure` of the output file.

## 3. The closure in one page

Notation: `N_pj` evolved moments, `n_pj` non-adiabatic moments (`N_pj` plus the
field terms at `p = 0,1`), `P = pmax`, `J = jmax`, `zeta = omega/(k_par v_t)` or
`omega/omega_d`.

Three ghosts are filled after every field solve (interior `z` points, then one
`update_ghosts_moments`):

```
parallel  : N_{P+1,j} = sum_{m<q_par}   c^par_m   n_{P-m,j}     c^par_m = i sgn(k_par) a_m (m even),  b_m (m odd),  a_m, b_m real
curvature : N_{P+2,j} = sum_{m<q_drift} c^kap_m   n_{P-2m,j}    c^kap_m(w_d<0) = conj c^kap_m(w_d>0)
grad-B    : N_{p,J+1} = sum_{m<q_perp}  c^gB_m    n_{p,J-m}     c^gB_m(w_d<0)  = conj c^gB_m(w_d>0)     [minus the field part at p = 0, 1]
```

- The `sgn(k_par)` structure follows from the `v_par -> -v_par` symmetry of the
  streaming ladder (`N_p -> (-1)^p N_p`, `k_par -> -k_par`) plus reality; the
  `sgn(w_d)` structure from the real coefficients of the drift ladders
  (`zeta -> conj zeta` conjugates the causal solution).
- Coefficients: weighted least squares of `h_{P+1}(zeta) ~ sum_m c_m h_{P-m}(zeta)`
  on the real `zeta` axis, where `h_p` are the Hermite moments of the causal
  response `F_M/(zeta - v)` (plasma dispersion function `Z` for `h_0`, then the
  three-term recurrence); same with the even/odd Hermite moments `m_p` of the
  `v_par^2` resonance and the Laguerre moments `l_j` of the `mu` resonance
  (`E_1`, `Ei`). Curvature responses use checked Fourier-Laplace quadrature,
  avoiding the unstable high-order forward recurrence. Fit windows: `|zeta| <= 6` with a Gaussian weight of width 2.5 (streaming),
  `[-4, 2(P+2)]` (curvature), `[-4, min(20, 2.5(J+1)+2)]` (grad-B). Weighted design matrices are solved by rank-revealing QR (`DGELSY`) in double
  precision whatever the build precision, and each isolated fitted spectrum is
  checked with `ZGEEV`. Growing spectra or rank-deficient fits stop initialization.
- `q = 1` reduces to the Hammett–Perkins closure in Hermite form,
  `N_{P+1} = -i sgn(k_par) |a_0| N_P` with `|a_0| = 0.79–0.85`.
- Two things are deliberately *not* done with the parallel ghost: it does not
  enter the curvature term of the `p = P-1` row (that term gets the curvature
  closure of the odd ladder, stored in `lf_gdrift`), and it does not enter the
  mirror terms of the `p = P` row unless `lf_mirror` (Beer's Maxwellian
  closure `N_{P+1} = 0` there). The grad-B closure is not applied on the
  `ky = 0` row unless `lf_zonal`. The reasons are in §6.

## 4. Where it sits in the time step

Per Runge–Kutta stage (`src/stepon.f90`):

1. `assemble_RHS`: `compute_nadiab_moments` → gradients/interpolation along `z` →
   `compute_moments_eq_rhs` (uses the ghost rows `P+1`, `P+2`, `J+1` of
   `moments`, plus `lf_gdrift` in one place, see §5).
2. `advance_time_level`.
3. `close_and_solve_fields` (`stepon.f90:224-259`):
   - `apply_closure_model`: zero the non-evolved moments (ghost rows included),
     unchanged behaviour; for `'landau_fluid'` this is all it does.
   - `update_ghosts_moments`, `solve_EM_fields`, `update_ghosts_EM` — unchanged.
   - **new**: `apply_landau_fluid_closure` (timed in `chrono_clos`), then a
     second `update_ghosts_moments` (timed in `chrono_ghst`) so that the `z`
     ghosts of the three closed rows are consistent before the next RHS.

The closure is applied *after* the field solve because it acts on the
non-adiabatic moments `n_pj` of the new state, which need `phi` (and `psi`,
`dBpar`). The ghost that is stored is `N`, i.e. the closed `n` minus the field
part the RHS will add back; that field part is non-zero only for the `J+1`
ghost at `p = 0` (and `p = 1` at finite `beta`), see the `fieldpart` lines of
`apply_landau_fluid_closure`. The same call is made once at the end of
`initialize` (`src/initial_mod.f90`) so that the first RHS sees closed ghosts. Adaptive-step initialization also
saves and restores the separate `lf_gdrift` array around its trial states.

## 5. File-by-file

### `src/closure_mod.f90` (+891 lines, the module grows from 282 to 1143 lines)

| Lines (new file) | What | Notes for review |
|---|---|---|
| 12–21 | new namelist inputs `lf_*` | read in `closure_readinputs`, written to the h5 by `closure_outputinputs` |
| 26–52 | module state: coefficient arrays `lf_cpar`, `lf_cdrift`, `lf_cdrift1`, `lf_cperp`; `lf_gdrift(ia,ij,iky,ikx,iz)`; chain tables `lf_nchain/lf_order/lf_cstart/lf_closed`; FFTW plans and work arrays; ghost indices `lf_ipg1/lf_ipg2/lf_ijg1` | `lf_gdrift` is the only new field-sized array (one `(a,j,ky,kx,z)` block, no `p` index) |
| 69–100 | `set_closure_model`: `'landau_fluid'` shares the `evolve_mom` mask of `'truncation'` and then calls `set_landau_fluid_closure` | the error message now lists the new option |
| 384–536 | `set_landau_fluid_closure`: consistency checks and automatic switch-offs, caps of `lf_q*`, the four fits (parallel, curvature of parity `P`, curvature of parity `P-1`, grad-B), printing, then the ballooning chains: for every `ky` row, walk `ikx_zBC_L` to the head of each connected set of `kx` modes and `ikx_zBC_R` to collect its members, detecting closed cycles (`Nexc`-periodic chains), and allocate FFTW plans per chain length | the chain walk is checked for consistency (`ERROR STOP` on a malformed boundary map, or if the chains do not cover the `kx` grid) |
| 538–694 | `apply_landau_fluid_closure`: recompute `nadiab_moments` for the current state, then the four blocks (parallel ghost, curvature ghost, `lf_gdrift`, grad-B ghost) | the parallel block applies `lf_sign_kpar` only to the even-`m` terms (the `i sgn(k_par)` ones); the odd-`m` terms are local. Only the rank holding `pmax` (`lf_holds_pmax`) fills the Hermite ghosts; the grad-B ghost is filled on every `p` rank |
| 696–759 | `lf_sign_kpar`: lay the modes of a chain end to end along `z` with the twist-and-shift phases `pb_phase_R`, FFT, multiply by `sgn(k)`, inverse FFT, undo the phases. A chain that closes on itself with a total phase `exp(i theta)` is treated as a Bloch function (wavenumbers shifted by `theta/L`); the Nyquist mode gets 0 | this is the only non-local operation of the closure |
| 761–795 | `lf_fft`: FFTW 1D plans per chain length, lazily created with `FFTW_ESTIMATE`, single/double precision by `#ifdef` | plans are never destroyed (one per distinct chain length, a handful) |
| 797–963 | the fits: `lf_fit_parallel` (real unknowns `a_m`, `b_m`), `lf_fit_drift_hermite`, `lf_fit_drift_laguerre` (complex unknowns packed as `(Re c, Im c)` through `lf_fit_complex_*`), `lf_least_squares` (rank-revealing QR), `lf_check_spectrum` (isolated-ladder eigenvalues) | 1201/1601 sample points, double precision `fp` regardless of `xp` |
| 965–1034 | exact causal moments: `lf_hermite_stream_moments` (source at `p = 0`), `lf_hermite_drift_moments` (parity 0: source at `p = 0`; parity 1: source `H_1` at `p = 1`), `lf_laguerre_drift_moments` | the recurrences are the ladders of `moments_eq_rhs` with a unit source |
| 1036–1143 | special functions: `lf_zfun`, `lf_faddeeva_w` (Weideman's 40-term rational approximation, valid for `Im z >= 0`, which is all the fits need), `lf_expint_e1`, `lf_expint_ei` (series / continued fraction / asymptotic) | pinned against scipy in the unit test to 1e-12 |

The remaining diff in this file is cosmetic (trailing blanks in
`asymptotic_tau_closure`, `apply_closure_model`).

### `src/stepon.f90` (+12)

`close_and_solve_fields`: the hook described in §4, guarded by
`hierarchy_closure .EQ. 'landau_fluid'`, timed with the existing
`chrono_clos`/`chrono_ghst`.

### `src/moments_eq_rhs_mod.f90` (+8)

Two one-line interventions in the linear operator, both switched by module
flags that are `.false.` unless the closure is active:

- `line 68`: in the curvature term `xnapp2j * n_{p+2,j}`, when `p+2` is the
  `P+1` ghost (i.e. the `p = P-1` row), use `lf_gdrift` instead of the ghost.
  The ghost carries the *streaming* closure; the curvature term of the odd
  ladder needs its own closure (fitted on the odd-parity `m_p`). Using the
  streaming ghost there produced a spurious mode with `gamma ~ 2 c_s/R` in the
  CBC (§6).
- `line 91`: the mirror terms `ynapp1j`, `ynapp1jm1` of the `p = P` row see
  `N_{P+1} = 0` unless `lf_mirror`. The mirror ladder is not fitted, and the
  streaming ghost there changed nothing measurable while adding an unfitted
  coupling.

Everything else in the RHS is untouched: with truncation the ghosts are zero
and both lines are inactive.

### `src/initial_mod.f90` (+36)

- `initialize`: call `apply_landau_fluid_closure` + `update_ghosts_moments`
  once the fields of the initial state are known.
- `&MODE` namelist: two optional entries, `kz_` (seed `exp(i kz_ z)` along the
  field line instead of a flat profile) and `only_00_` (seed the gyrocentre
  density `N_00` only). Used by the slab Landau damping test case to excite a
  single `k_par R = 1` mode in the density; defaults reproduce the old
  behaviour.

### `Makefile` (+9 for this PR)

- `closure_mod.o` now depends on `geometry_mod`, `species_mod`, `parallel_mod`,
  `time_integration_mod`, `processing_mod` (it calls `compute_nadiab_moments`
  and reads `Ckxky`, `pb_phase_R`, `ikx_zBC_*`); `processing_mod.o` gets the
  dependency list it was missing (`geometry`, `species`, `calculus`,
  `time_integration`, `model`, `parallel`), so that the build order is right
  now that `closure_mod` depends on it.
- `test_landau_fluid_closure` added to `UNIT_PROGS`.
- (The `MPIRUN`, `GATHER_DIMS`, `RESTART_*` blocks belong to the unrelated
  gather/restart work.)

### `README.md` (+46), `unit/README.md` (+1 row)

User documentation of the option and of the unit test.

### `unit/test_landau_fluid_closure.f90` (100 checks)

1. Special functions (`w`, `E_1`, `Ei`) and the exact causal moments of the
   three ladders against scipy values (1e-12).
2. The fitted coefficients against the same least squares done with numpy on
   the same sample sets (1e-6), for all three ladders including the odd-`P`
   curvature ladder.
3. On a sheared s-alpha tube `(4,2)`, `8 x 4 x 8`: the `sgn(k_par)` operator on
   a single mode of a ballooning chain rebuilt in the test from the parallel
   boundary map (both signs of `k_par`, and a `z`-constant mode which must give
   zero), the curvature and grad-B ghosts against the closure formulas with
   the sign of `omega_d` taken from `Ckxky`, the subtraction of the field part
   of the `p = 0` ghost, truncation of the grad-B ghost on the zonal row, and
   the structural conservation property: `assemble_RHS` gives identical RHS
   for every moment with `p <= P-2`, `j <= J-1` with the closed ghosts and with
   truncation, while the `p = P` and `j = J` rows differ.

Last full `make check` (Oct 27, before the unrelated gather/restart tests were
added): the original 73 closure checks passed. Additional regressions now cover high-order
curvature response, spectra through P=128/J=64, and adaptive-state restoration.

### `doc/` (new)

- `landau_fluid_closure.md`: derivation, literature, properties verified
  offline, implementation notes, benchmarks §4.1–4.7, recommendations.
- `letter/`: `main.tex` (bullet version), `main_full.tex` (prose version),
  `figures/fig1-4`, `references.bib`, class files; `main.pdf` builds with
  `pdflatex; bibtex; pdflatex; pdflatex`.

### `testcases/landau_fluid_closure/` (new; `testcases/` is gitignored, use `git add -f`)

Decks and scripts of every benchmark: `slab_landau_damping`, `linear_CBC_scan`,
`zpinch_entropy_mode`, `rosenbluth_hinton`, `nonlinear_CBC`, `electromagnetic`,
`near_marginal` (incl. the stella drivers and the Perlmutter drivers). Each has
a README; the python scripts need the repository `.venv`.

## 6. Design decisions and the pitfalls behind them

These were all found by running the code; each one is now either enforced or
defaulted in the implementation and pinned by a test or a benchmark.

1. **The `P+1` ghost must not enter the curvature term of the `p = P-1` row.**
   The curvature operator couples `p` to `p ± 2`, so the `p = P-1` equation
   reads `N_{P+1}` through `xnapp2j`. Filling that slot with the streaming
   closure (which has an `i sgn(k_par)` structure, not an `omega_d` one)
   produced a spurious `gamma ~ 2 c_s/R` mode in the CBC. Fix: a separate
   closure of the odd-parity curvature ladder (`lf_cdrift1`, `lf_gdrift`),
   used only in that term (`moments_eq_rhs_mod.f90:68`).
2. **The grad-B closure must not act on the zonal row.** On `ky = 0`,
   `omega_d ∝ kx sin z` averages to zero along the orbit, the phase mixing the
   closure models is not secular, and the closure reaches the density row and
   its potential: the Rosenbluth–Hinton problem at `(16,8)` grew exponentially.
   Default `lf_zonal = .false.` keeps Laguerre truncation there; the parallel
   and curvature closures are applied on that row (they never reach `p = 0`).
3. **Multi-term closures are not sign-definite.** Only the `m = 0` term of the
   parallel closure is a dissipative perturbation of the anti-Hermitian
   operator; `q >= 2` closures pass an isolated spectral check at startup,
   but need not dissipate free energy for every state and are not guaranteed in combination
   with the rest of the hierarchy. Over a hundred linear and nonlinear runs
   found only the zonal-row case above.
4. **Below `(4,2)` only one-term closures work.** The two- and three-term
   closures reach `p = 0,1` where the field terms live and shift the ITG
   frequency by a factor two; `lf_q* = 1` gives `(2,1)` growth rates within
   10 %. The caps `MIN(lf_qpar, pmax)` etc. only prevent out-of-range reads;
   the recommendation is in the README.
5. **The grad-B closure over-damps the tokamak ITG at `J <= 4`** (`-47 %` at
   `(4,2)`, `ky rho_s = 0.4`): the `v_par^2` and `mu` resonances are fitted
   separately while the toroidal response couples them. Default
   `lf_perp = .false.` in toroidal runs; it is needed and beneficial in the 2D
   Z-pinch (no parallel dynamics).
6. **Fit windows** are restricted to where the forward recurrences of the exact
   moments are accurate (`|zeta| <= 6` streaming; `[-4, 2(P+2)]` and
   `[-4, 20]` drifts): outside them the recurrences lose digits and the fit
   picks up garbage. The unit test compares the coefficients with an
   independent numpy fit on the same windows.
7. **`num_procs_z = 1`** for the parallel closure: the Hilbert transform needs
   the whole chain on one rank. An MPI gather along `z` would lift this; not
   done here. `p` and `ky` parallelisation are supported (the `P+1`, `P+2`
   ghosts are filled on the last `p` rank, the `J+1` ghost on every rank).

## 7. Validation (what the benchmarks show)

| Case (`testcases/landau_fluid_closure/`) | Truncation | Closure |
|---|---|---|
| Slab Landau damping, `k_par R = 1`, `tau = 1` | no damping at any `P` | historical transient fits only; direct poles at P=4 and P=8 do not substantiate a 1% eigenvalue claim |
| Linear CBC `ky rho_s = 0.1–0.4`, error vs `(16,8)` | `(4,2)`: +22…+49 %; `(8,4)`: up to −22 % | `(4,2)`: −4…+23 %; `(6,3)`, `(8,4)`: within 5 % |
| ITG threshold, Miller CBC `ky = 0.3`, `nu = 0.05` (ref 3.33) | `(4,2)` 2.81, `(8,4)` 3.13, `(12,6)` 3.36 | `(4,2)` 3.13, `(8,4)` 3.22, `(12,6)` 3.35; `(8,4)` matches a 576-point stella grid |
| Z-pinch entropy mode (drift closures) | spurious branches beyond `ky rho_s ~ 0.5` up to `(6,3)` | `(4,2)` qualitatively right, `(8,4)` within 10 % of `(64,32)` |
| Rosenbluth–Hinton residual (`R_RH` units) | recurrence; 0.27/0.40 with hyper-collisions at `(16,8)`/`(32,8)` | 0.35/0.47/0.62 at `(8,4)`/`(16,8)`/`(32,8)` |
| Nonlinear CBC `64x48x16`, `(4,2)`, `Q_x` | 60 ± 8 | 59 ± 8 (48 ± 13 with grad-B on); `(8,4)` truncated 53 ± 13 |
| EM CBC, kinetic electrons, collisionless (Pueschel) | spurious electron mode, needs `nu >= 0.02` | ITG at `(8,4)` within 6 % of GENE, `(12,6)` within 1 % |
| EM electron-driven mode `beta = 1.55 %` | 0.232/0.118/0.088/0.072 at `(4,2)`…`(16,8)` | 0.074/0.066/0.064 at `(8,4)`…`(16,8)` |

Known limits: no improvement of the `(4,2)` nonlinear flux at this box; no
convergence near marginality without collisions (neither in stella); the
mirror ladder is still truncated (limits the RH residual); `(4,2)` too stable
for the electron-driven EM mode.

## 8. Performance impact

### Method

Identical runs with truncation and with the closure: same deck, same seed,
fixed time step, same number of steps, double-precision binary
`bin/gyacomo23_dp`, on the laptop (Apple M-series, 11 cores, one run at a
time). Per-step times are the differences of the cumulative profiler
chronometers (`/profiler/Tc_*` in `outputs_00.h5`) between the first and the
last 0d save, divided by the number of steps, so the start-up (fits, FFTW
plans) is excluded. `Tc_step` is the whole step (4 RK stages), `Tc_clos` the
`apply_landau_fluid_closure` calls (plus the zeroing of `apply_closure_model`,
which both closures do), `Tc_ghost` all ghost exchanges, `Tc_nadiab` the
`compute_nadiab_moments` of the RHS, `Tc_Sapj` the nonlinear term. Decks and
scripts: `testcases/landau_fluid_closure/perf/` (`run_perf.py <exe>` writes
the decks from `testcases/linear_ITG_CBC/ky_scan/fort_00.90` and
`testcases/landau_fluid_closure/nonlinear_CBC/P4J2_lf/fort_00.90` and runs
them one after the other; `collect_perf.py` prints the table).

### Linear CBC, s-alpha, `8 x 5 x 24` (`kx x ky x z`), `nu = 0.05`, 1000 steps, 1 rank

| `(P,J)` | truncation ms/step | closure ms/step | overhead | closure ms | extra ghost ms | nadiab ms |
|---|---|---|---|---|---|---|
| `(4,2)` | 4.09 | 4.45 | +8.8 % | 0.42 | 0.04 | 0.15 |
| `(8,4)` | 11.07 | 11.51 | +3.9 % | 0.80 | 0.08 | 0.31 |
| `(16,8)` | 33.54 | 36.77 | +9.6 % | 1.70 | 0.23 | 0.72 |

### Nonlinear CBC, `64 x 48 x 16`, `nu = 0.05`, `full_sum`, `dt = 0.01`, 200 steps

| case | truncation ms/step | closure ms/step | overhead | closure ms | extra ghost ms | nonlinear term ms |
|---|---|---|---|---|---|---|
| `(4,2)`, 1 rank, defaults | 273.6 | 295.5 | +8.0 % | 23.56 | 1.77 | 136.6 |
| `(4,2)`, 1 rank, grad-B on too | 273.6 | 300.4 | +9.8 % | 26.61 | 1.93 | 135.6 |
| `(4,2)`, 4 ranks in `ky`, defaults | 126.6 | 130.2 | +2.9 % | 7.11 | 0.65 | 81.2 |
| `(4,2)`, 4 ranks in `ky`, grad-B on too | 126.6 | 130.8 | +3.4 % | 7.69 | 0.66 | 81.3 |
| `(8,4)`, 4 ranks in `ky`, defaults | 507.0 | 544.6 | +7.4 % | 15.84 | 1.62 | 423.9 |

### Reading

- The closure adds 3–10 % to a step, single runs with a few per cent of
  run-to-run noise (compare the truncation `rhs` columns, which should be
  identical): 9/4/10 % in the linear runs, 8 % (serial) and 3 % (4 ranks) in
  the nonlinear `(4,2)` run, 7 % in the nonlinear `(8,4)` run; closing the
  grad-B ladder as well adds about 1 %. The closure's own share of the step
  decreases slowly with resolution (linear: 9, 7, 5 % at `(4,2)`, `(8,4)`,
  `(16,8)`; nonlinear: 8 % at `(4,2)`, 3 % at `(8,4)`), because its two main
  items scale with `J+1` and with the whole moment array while the nonlinear
  term grows faster.
- Where the closure time goes, in decreasing order:
  1. The Hilbert transforms: per species, per `j` (`J+1`) and per `ky` row,
     `ceil(q_par/2) = 2` forward/backward FFT pairs of length
     (chain length) `x Nz`, through FFTW with pre-built plans; about two
     thirds of the closure time.
  2. `compute_nadiab_moments` on the new state (the whole `(a,p,j,ky,kx,z)`
     array), recomputed once more per stage because the closure needs the
     non-adiabatic moments after the field solve and the RHS recomputes them
     at the start of the next stage; the same work as the `nadiab` column,
     i.e. about a third of the closure time.
  3. The local drift ghosts (`q_drift` and `q_perp` complex multiply-adds per
     point), negligible.
  4. The second `update_ghosts_moments` per stage (the three closed rows need
     their `z` ghosts): a full moments ghost exchange, visible as "extra
     ghost" above; with `ky` parallelisation only it is a local copy, with
     `p` parallelisation it is an MPI exchange.
- Memory: one `(a,j,ky,kx,z)` complex array (`lf_gdrift`, i.e. `1/(P+1)` of the
  moments array per time level), two `(kx,z)` work arrays and the FFTW
  buffers; negligible.
- The near-marginal Miller benchmark runs (`Nz = 48`, adaptive `dt`, several
  jobs sharing the machine, so noisier) show the same fractions: the closure
  is 20 % of the RHS time at `(4,2)`, 15 % at `(8,4)`, 9 % at `(16,8)`, i.e.
  8–9 % of the step at `(4,2)`–`(8,4)` and 5 % at `(16,8)`.
- If the few per cent ever matter: (i) mark the non-adiabatic moments as
  current after the closure and let `assemble_RHS` only refresh the three
  closed rows (removes item 2), (ii) exchange only the closed rows in the
  second ghost update (removes item 4), (iii) batch the FFTs over `j` with
  FFTW's advanced interface (item 1). None of this is needed for the present
  use.

## 9. Not in this PR

- `src/parallel_mod.f90`, `unit/test_gather.f90`: one `MPI_Gatherv` per stage
  instead of per slice (Perlmutter request-pool exhaustion on large grids).
- `src/restarts_mod.f90`, `unit/test_restart_load.f90`: rank-0 read and
  scatter in `load_moments` (out-of-memory at `(6,3)` restarts).
- The corresponding `Makefile` (`MPIRUN`, `GATHER_DIMS`, `RESTART_*`) and
  `unit/README.md` rows.

They can be committed separately; nothing in the closure depends on them.

## 10. Suggested reading order for the review

1. `README.md` (Landau-fluid closure section) and §3 above.
2. `src/stepon.f90:224-259` and `src/initial_mod.f90` (`initialize`): the hook.
3. `src/closure_mod.f90:538-694` (`apply_landau_fluid_closure`) with
   `src/moments_eq_rhs_mod.f90:66-69, 89-93`.
4. `src/closure_mod.f90:696-759` (`lf_sign_kpar`) with the chain construction
   in `set_landau_fluid_closure` (`:475-520`).
5. The fits and exact moments (`:797-1034`), together with
   `unit/test_landau_fluid_closure.f90` sections 1–2.
6. `doc/landau_fluid_closure.md` §3–4 for the physics and the numbers.
