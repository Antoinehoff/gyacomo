# A Landau-fluid closure of the Hermite–Laguerre gyro-moment hierarchy in GYACOMO

A. Hoffmann with Claude, October 2026. Code: `src/closure_mod.f90` (`hierarchy_closure = 'landau_fluid'`),
`unit/test_landau_fluid_closure.f90`, benchmarks in `testcases/landau_fluid_closure`.

## 1. The closure problem in the gyro-moment approach

GYACOMO evolves the Hermite–Laguerre–Fourier moments `N_a^{pj}` of the perturbed
gyrocentre distribution, `0 <= p <= P`, `0 <= j <= J`. Projected on this basis the
linear δf gyrokinetic equation (Hoffmann, Frei & Ricci 2023a,b; Frei et al. 2023;
thesis Ch. 2) couples each moment to its neighbours through three distinct
velocity-space operators:

| operator | coupling | ladder (GYACOMO normalisation, `exp(-i w t)` modes) |
|---|---|---|
| parallel streaming `v_par grad_par` | `(p, j) <-> (p +- 1, j)` | `zeta N_p = sqrt(p+1) N_{p+1} + sqrt(p) N_{p-1}`, `zeta = w/(k_par v_t)` |
| curvature drift, `2 s_par^2` part | `(p, j) <-> (p +- 2, j)` | `zeta N_p = sqrt((p+1)(p+2)) N_{p+2} + (2p+1) N_p + sqrt(p(p-1)) N_{p-2}`, `zeta = w/w_d` |
| grad-B drift, `w_perp` part | `(p, j) <-> (p, j +- 1)` | `zeta N_j = (2j+1) N_j - (j+1) N_{j+1} - j N_{j-1}`, `zeta = w/w_d` |

with `v_t = sqrt(tau_a)/sigma_a` and `w_d = (tau_a/q_a) C_{kx ky}` (plus the β pressure
drift). The mirror force `grad_par ln B` couples `(p +- 1, j)` and `(p +- 1, j - 1)`, the
FLR drives enter only at `p = 0, 1, 2`. Each ladder is a discretised advection in moment
space: an initial perturbation of the low moments phase mixes towards large `p` or `j`
(`N_p ~ t^p exp(-k^2 v_t^2 t^2 / 2)` for free streaming, Mandell et al. 2024 App. B; the
algebraic `(1 + 2 i w_d t)^{-1/2} (1 + i w_d t)^{-1}` density decay for the drifts, Beer &
Hammett 1996), which is how Landau damping and the toroidal drift resonance appear in a
fluid-moment representation.

The equations for `p = P` and `j = J` contain `N_{P+1}`, `N_{P+2}` and `N_{p, J+1}`
(curvature term of the `p = P-1` row, Landau and mirror terms of the `p = P` row,
curvature term of the `p = P` row, grad-B term of the `j = J` row) and a closure is
needed. The papers and thesis use **closure by truncation**, `N_{pj} = 0` beyond `(P, J)`,
which

- conserves the free energy `sum |N_pj|^2` exactly (the coupling matrices of the three
  ladders are real symmetric, so with truncation the collisionless operator is
  anti-Hermitian; thesis Ch. 3.2, Mandell et al. 2018 Sec. 4);
- reflects the phase-mixing wave at the last moment: **recurrence** (Rosenbluth–Hinton
  test of thesis Fig. 3.1, GM energy bouncing between `p ~ 0` and `p ~ P`), no Landau
  root at any resolution, undamped poles of the response function on the real axis;
- converges, non-monotonically, like a spectral method as `(P, J)` grows, needing
  `(P, J) >~ (16, 8)` for the linear CBC growth rates, `(4,2)` overestimating them by
  30–50 %, with the nonlinear heat flux following the peak linear growth rate (Dimits
  shift paper Sec. 3, thesis Ch. 5); the `(2,1)`/`(4,1)` sets "pile up" energy at low
  `p`, and the triangularity paper leaves "an improved closure scheme" as future work;
- is regularised in practice by the Dougherty-like velocity diffusion `D_v` with
  `eta_v` (papers) or the GX-like Hermite/Laguerre hyper-collisions `HYP_V = 'hypcoll'`,
  `mu_p p^6`, `mu_j j^6` acting on `p > 2`, `j > 1`, which absorb the wave before it
  reflects (Parker & Dellar 2015; Mandell et al. 2024 Eqs. 4.27–4.28 with
  `nu_hyp ~ |k_par| v_t (p+1/2)/m_max^{p+1/2}`).

Two other closures exist in GYACOMO: `max_degree` (evolve `p + 2j <= d`, gyrofluid-like)
and the hot-electron asymptotic closure (`hierarchy_closure = 'hot_electrons'`,
bridging-fluid-GK paper), which closes `(2,1)` exactly in the `tau -> 0` limit and
reproduces Ivanov's Z-pinch model, but which loses the Dimits shift in tokamak geometry
and the triangularity dependence because the heat fluxes and pressure tensor are
asymptotically decoupled, not modelled.

**Design aims and limits.** Preserve the low-moment balance equations (structurally
unchanged for `P >= 4`, `J >= 2`) and absorb outgoing phase mixing. The present
multi-term fit does not ensure a nonpositive free-energy contribution for every
state, or stability after coupling the three ladders and fields. Its fitting
windows, weights and term counts are modelling choices. `P` and `J` are highest
retained degrees, so the rectangular system contains `(P+1)(J+1)` moments.

## 2. Literature

- **Hammett & Perkins (1990), Hammett, Dorland & Perkins (1992), Dorland & Hammett
  (1993)**: Landau-fluid closures. The heat flux `q = -n_0 chi_1 sqrt(2) v_t i (k/|k|) T`
  gives a 3-moment system whose density response matches `R(zeta) = 1 + zeta Z(zeta)`
  at small and large `zeta`; the 4-moment version adds `beta_par`, `D_par`
  (`(32-9pi)/(3pi-8)`, `2 sqrt(pi)/(3pi-8)`) and `D_perp = sqrt(pi)/2`. The `|k_par|`
  makes the closure non-local (Hilbert transform) and dissipative.
- **Beer & Hammett (1996), Snyder & Hammett (2001)**: toroidal gyrofluid 4+2 model. The
  drift-resonance terms `i w_d (r_par,par + r_par,perp)` etc. are closed with
  "Maxwellian" parts plus `|w_d| nu_i (...)` with complex `nu_1..nu_10` fitted numerically
  (Powell) to the kinetic toroidal response on the real frequency axis, for all `k_par`
  simultaneously, with the branch cut at `w/w_d = -k_par^2 v_t^2/(4 w_d^2)` only
  approximated; mirror terms get Maxwellian (truncation) closures. All roots checked
  damped in the drive-free limit. The model fails on the Rosenbluth–Hinton residual.
- **Smith (1997)**: extension of the Hammett–Perkins procedure to an arbitrary number of
  Hermite moments in the slab limit; the closed moment is a linear combination of the
  last `q` retained ones with `i sgn(k)` factors.
- **Mandell, Dorland & Landreman (2018)**, GX **(Mandell et al. 2024)**: Laguerre–Hermite
  pseudo-spectral gyrokinetics with closure by truncation plus Hermite hyper-collisions
  `nu_hyp m^p`, `p = N_m/2`, applied for `m > 2`; "Smith's scheme could be used in the
  slab limit", "extending it to toroidal geometry is complicated by branch cuts and by
  phase mixing arising from both Landau damping and the curvature drift resonance" and is
  left for later work; they reproduce Beer's 4+2 equations as the lowest-resolution limit
  (App. F) and note the non-orthogonality of Beer's higher moments (App. G).
- **Zocco & Schekochihin (2011), Loureiro et al. (2016, Viriato), Jorge et al. (2017), Frei
  et al. (2022)**: semi-collisional/collisional asymptotic closures, `N_{P+1}` from the
  balance of the collision operator at order `P+1`, exact when `nu (P+1) >> k v_t`.
- **Parker & Dellar (2015), Parker (2016)**, and the 2024 comparison **"Effects of
  artificial collisions, filtering and nonlocal closure approaches on Hermite-based
  Vlasov–Poisson simulations"** (arXiv:2412.07073): hyper-collisions of order `alpha = 2`
  recover the Landau damping rate best across wavenumbers at fixed resolution, the
  one-term non-local closure `C_N = i mu (k/|k|) C_{N-1}` underdamps, filtering too; the
  hyper-collisional plateau; forward/backward Hermite fluxes.
- **Shukla et al. (2022)**: learned closures from kinetic data (not generalisable
  without a training set).
- **Hoffmann et al. 2025 (hot-electron closure)**: the `tau -> 0` asymptotic closure of
  the GM hierarchy, equivalent to Ivanov's model; exact in its limit, not a closure for
  arbitrary `(P, J)`.

The gap: no closure for an arbitrary `(P, J)` set in toroidal geometry that is derived
from the kinetic response (GX closes by hyper-collisions, the gyrofluid closures are fitted
by hand for six moments).

## 3. The closure implemented here

### 3.1 Principle

Each of the three ladders above is a three-term recurrence whose causal solution
(`Im zeta -> 0+`, i.e. the response of the plasma to a source applied at `t = 0`) is
the set of Hermite/Laguerre moments of `F_M /(zeta - v)`:

- streaming: `h_p(zeta) = (2 pi)^{-1/2} int he_p(v) e^{-v^2/2} /(v - zeta) dv`,
  `h_0 = Z(zeta/sqrt 2)/sqrt 2`, `zeta h_p = sqrt(p+1) h_{p+1} + sqrt(p) h_{p-1} - delta_{p0}`;
- curvature: `m_p(zeta) = pi^{-1/2} int H_p(s) e^{-s^2} /(zeta - 2 s^2) ds`,
  `m_0 = -Z(a)/(2a)`, `a = sqrt(zeta/2)` on the causal branch, the displayed integral is for even p; the odd ladder requires an additional
  normalized `H_1(s)` factor in the numerator (source at `p = 1`);
- grad-B: `l_j(zeta) = int_0^inf L_j(w) e^{-w} /(zeta - w) dw`,
  `l_0 = e^{-zeta} Ei(zeta) - i pi e^{-zeta}` for `zeta > 0`, `-e^{-zeta} E_1(-zeta)` for `zeta < 0`.

Streaming and Laguerre responses use their sourced forward recurrences. Curvature
responses instead use the convergent Fourier-Laplace representation
`h_p(a) = i (-i)^p / sqrt(p!) int_0^inf t^p exp(-t^2/2 + i a t) dt`, with
`a = sqrt(zeta)` on the upper causal branch: `m_p = -h_p(a)/a` for even p and
`m_p = -h_p(a)` for the H_1-driven odd ladder. Gauss-Legendre quadrature on
`[0, sqrt(pmax_response)+12]` compares n and 2n nodes at every frequency,
`n = max(128, 2(pmax_response+1))`, rejecting disagreement above `5e-12`
times `max(1, max|m_p|)`. Cached basis values use logarithmic normalization.
This avoids the former curvature forward recurrence's round-off amplification:
at P=80 it produced a growing isolated eigenvalue (+1.58 omega_d), while a
90-digit reference and the corrected coefficients give a stable spectrum.

The closure of each ladder is the linear combination of the last `q`
retained moments that best reproduces the first non-evolved one over the real `zeta`
axis, in a weighted least-squares sense (Gaussian weight of width 2.5 for streaming,
`1.2 (P+2)` and `0.6 zeta_max` for the drifts, absolute error of the moment). Symmetry
fixes the structure of the coefficients:

```
N_{P+1,j} = sum_{m<q} c_m N_{P-m,j}      c_m = i sgn(k_par) a_m  (m even),  b_m  (m odd),  a_m, b_m real
N_{P+2,j} = sum_{m<q} c_m N_{P-2m,j}     c_m(w_d < 0) = conj c_m(w_d > 0)
N_{p,J+1} = sum_{m<q} c_m N_{p,J-m}      c_m(w_d < 0) = conj c_m(w_d > 0)
```

(the `v_par -> -v_par` symmetry of the streaming ladder maps `k -> -k` and `N_p -> (-1)^p
N_p`; the drift ladders have real coefficients so `zeta -> conj zeta` conjugates the
causal solution). The closures act on the non-adiabatic moments `n_pj = N_pj + (q/tau)
K_j phi delta_{p0} + ...`, so they are applied after the field solve of each Runge–Kutta
stage and the field part of a `p = 0, 1` ghost is subtracted. With `q = 1` the streaming
closure is the Hermite form of the Hammett–Perkins closure (`N_{P+1} = -i sgn(k) |a_0| N_P`,
`|a_0| = 0.79 .. 0.85` against `4/sqrt(6 pi) = 0.92` of the three-moment original); the
large-`P` limit of the causal ratios is `-i`, `-1 - i sqrt(zeta/P)` and `+1 + i sqrt(zeta/J)` (positive real zeta).

Coefficients (`lf_qpar = 3`, `lf_qdrift = lf_qperp = 2`, capped at `P`, `P/2+1`, `J+1`),
as printed at start-up; the grad-B closure is off by default (`lf_perp = .false.`, Sec. 4.2):

| P | parallel `c_0, c_1, c_2` (`k_par > 0`) | curvature `c_0, c_1` (`w_d > 0`) |
|---|---|---|
| 2 | `-1.492i, +0.572` | `-1.194-0.340i, -0.230-0.213i` |
| 4 | `-2.309i, +1.807, +0.484i` | `-1.462-0.387i, -0.466-0.323i` |
| 8 | `-2.626i, +2.340, +0.710i` | `-1.662-0.394i, -0.652-0.356i` |
| 16 | `-2.806i, +2.654, +0.847i` | `-1.826-0.294i, -0.823-0.283i` |
| 32 | `-2.901i, +2.823, +0.922i` | `-1.905-0.247i, -0.900-0.242i` |

| J | grad-B `c_0, c_1` (`w_d > 0`) |
|---|---|
| 1 | `+1.089+0.549i, -0.132-0.310i` |
| 2 | `+1.370+0.591i, -0.341-0.456i` |
| 4 | `+1.609+0.563i, -0.565-0.495i` |
| 8 | `+1.777+0.475i, -0.741-0.445i` |

### 3.2 Properties and scope of verification

- Response function of the closed streaming ladder on `zeta in [0, 5]`: relative error
  3.4 % (`P = 2`), 1.8 % (4), 0.9 % (8), 0.5 % (16), 0.2 % (32) with `q = 2`; 1.4 %, 0.5 %,
  0.15 %, 0.09 %, 0.07 % with `q = 3`; infinite (poles) for truncation. The field-free isolated spectrum is checked at startup; this is distinct from
  the field-coupled ion acoustic spectrum and from an energy-dissipation test.
- Landau root of the ion acoustic wave with adiabatic electrons, `tau = 0.1` (exact
  `zeta = 3.729 - 0.058i`): `q = 3` gives `3.722 - 0.043i` (P = 4), `3.727 - 0.064i` (8),
  `3.729 - 0.058i` (32); truncation gives `Im = 0` and a frequency jumping between branches
  with `P` (the behaviour seen in the linear CBC `(P, J)` scans).
- Toroidal phase mixing (2D `(p, j)` drift problem, `n(t)/n(0) = (1+2it)^{-1/2}(1+it)^{-1}`):
  RMS error over `t <= 20/w_d` of 0.039 (`(4,2)`), 0.020 (`(8,4)`), 0.014 (`(16,8)`) against
  0.61, 0.44, 0.34 for truncation, which recurs forever; both drift closures are needed.
- Energy: a `q >= 2` closure acting on one row is an energy-indefinite perturbation of
  the anti-Hermitian operator (only the `m = 0`, `i sgn` term is sign-definite), so
  the startup spectral check applies only to each isolated ladder, not to every coupling with
  the rest of the hierarchy; see the Rosenbluth–Hinton test below. `q = 1` closures with the damping sign are
  dissipative for the corresponding isolated homogeneous ladder.

### 3.3 Implementation (`closure_mod.f90`)

- Coefficients fitted at start-up in double precision whatever the build (Weideman's
  40-term rational Faddeeva function, series/continued-fraction `E_1`, `Ei`,
  and checked curvature quadrature). Weighted design matrices are solved by
  rank-revealing pivoted QR (`DGELSY`), rejecting rank-deficient fits. Each
  field-free isolated ladder is checked with `ZGEEV` and growing spectra are
  rejected; this does not certify the coupled physical system.
- `apply_landau_fluid_closure`, called after the field solve of each stage (and after
  initialisation), fills the ghost moments `N_{P+1,j}` (parallel), `N_{P+2,j}`
  (curvature), `N_{p,J+1}` (grad-B) and the array `lf_gdrift` = curvature closure of the
  ladder of parity `P-1`, which `moments_eq_rhs` uses in place of the `P+1` ghost in the
  curvature term of the `p = P-1` row (the parallel closure must not enter that term: it
  produces a spurious `gamma ~ 2 c_s/R` mode). The mirror terms of the `p = P` row see
  `N_{P+1} = 0` (Beer's Maxwellian closure) unless `lf_mirror`.
- `sgn(k_par)`: FFTW along each ballooning chain of connected `kx` modes (built from
  `ikx_zBC_R` with the twist-and-shift phases, closed chains as Bloch functions); needs
  `num_procs_z = 1`, `SG = .false.`; `kx` is never distributed. `sgn(w_d)` is the sign
  of `(tau/q) k_cB (C_kxky - beta P ky)` (resp. `k_gB`) per species and point.
- Zonal row: the grad-B closure reaches the density row and its potential; on the
  `ky = 0` row it destabilises the zonal flow/GAM problem (Rosenbluth–Hinton test at
  `(16,8)`, exponential growth), so the `ky = 0` row keeps truncation for the Laguerre
  ladder unless `lf_zonal`; the parallel and curvature closures are applied there.
- Cost: one forward/backward FFT per chain and transformed moment (`N_P`, `N_{P-2}` for
  `q = 3`), i.e. negligible against the nonlinear term; the drift closures are local.
- Adaptive-step Arnoldi trials save and restore `lf_gdrift` alongside moments
  and fields, so the first physical RHS sees the restored state's curvature ghost.
- `make check` runs `test_landau_fluid_closure`, including high-order reference
  coefficients at P=73 and P=80, isolated spectra through P=128 / J=64, and
  restoration of the closure and first RHS after adaptive initialization.
  `unit/landau_fluid_reference.py` regenerates the 90-digit reference values.
- Real-axis least squares uses the Hammett-Perkins/Smith closure form, but is
  not Smith's asymptotic matching procedure. Matching a moment response on the
  real axis does not guarantee accurate poles in the lower half-plane.

## 4. Benchmarks

![benchmarks](landau_fluid_closure_benchmarks.png)

Left: growth-rate error of the linear CBC against the `(16,8)` reference at `ky rho_s = 0.3`
(solid) and its maximum over `ky rho_s = 0.1 .. 0.4` (dotted; the `(2,1)` closed point uses the
one-term closures). Middle: measured over exact Landau damping of a slab mode. Right: Z-pinch
entropy mode spectra.

All runs: double precision, adaptive time step (`cfl_frac = 0.8`), `make dp` of this
tree. `trunc` = closure by truncation, `hypcoll` = truncation with `mu_p = 1/P`,
`mu_j = 1/J` (unit damping of the top moment, GX-like), `lf` = Landau-fluid closure
with the defaults.

### 4.1 Slab ion Landau damping (`testcases/landau_fluid_closure/slab_landau_damping`)

Z-pinch geometry with `Nz = 16`, all drift and mirror tuners off (a periodic slab),
`k_par = 1/R`, adiabatic electrons, no gradients, `N_00 = exp(i z)` seeded, `J = 0`.
Exact root of `1 + (1 + zeta Z(zeta/sqrt 2)/sqrt 2)/tau = 0`. Measured by a two-term
Prony fit of `phi(k_z = 1, t)` (the seed excites the `+-omega` pair equally).

`tau = 1` (exact `omega = 2.046`, `gamma = -0.851`), ratio measured/exact:

| P | 2 | 3 | 4 | 6 | 8 | 12 | 16 |
|---|---|---|---|---|---|---|---|
| trunc `gamma` | 0.08 | 0.05 | 0.01 | 0.01 | 0.07 | 0.03 | 0.06 |
| hypcoll `gamma` | 0.08 | 0.10 | 0.08 | 0.13 | 0.17 | 0.17 | 0.23 |
| lf `gamma` | 0.82 | 0.95 | 0.99 | 0.99 | 1.00 | 0.99 | 0.99 |
| trunc `omega` | 0.56 | 0.55 | 0.60 | 0.58 | 0.58 | 0.62 | 0.58 |
| lf `omega` | 0.95 | 1.00 | 1.00 | 0.99 | 0.99 | 0.99 | 0.99 |

`tau = 0.1` (exact `omega = 1.179`, `gamma = -0.0184`):

| P | 2 | 3 | 4 | 6 | 8 | 12 | 16 |
|---|---|---|---|---|---|---|---|
| trunc `gamma` | 0.33 | 0.31 | 0.39 | 0.64 | 0.16 | 0.29 | 0.13 |
| hypcoll `gamma` | 0.33 | 0.24 | 0.34 | 1.51 | 0.65 | 0.96 | 1.09 |
| lf `gamma` | 3.98 | 1.87 | 1.11 | 0.86 | 1.09 | 0.98 | 0.98 |
| lf `omega` | 0.98 | 1.00 | 0.99 | 1.00 | 1.00 | 1.00 | 1.00 |

The tables above retain **historical finite-window two-term fits**, not
closed-system eigenvalues. Truncation can exhibit transient decay before
recurrence, and multimode signals make fitted rates depend on the time window.
The previous claim of a Landau root accurate to 1% from P=4 is withdrawn.
For tau=1, direct diagonalization with a continuum parallel derivative gives
closest positive-frequency poles `2.38245-0.80208i` (P=4) and
`1.97643-0.71583i` (P=8), versus the kinetic `2.04590-0.85133i`.
Reruns agree with independent matrix time evolution to about `7e-7` in
normalized absolute density when the code's finite-difference derivative is
included. For tau=0.1, P=8 gives `1.17784-0.02009i`, about 9% damping error.
The analysis script accepts `--window START END` to expose fit sensitivity;
transient accuracy, eigenvalue accuracy and recurrence suppression must be
reported separately.

The remaining benchmark tables retain their historical data. They have not
all been rerun after the response-calculation and adaptive-state fixes.

### 4.2 Linear ITG, cyclone base case (`testcases/linear_ITG_CBC/ky_scan`, `nu = 0.05` Dougherty)

Reference: `(16,8)` truncation, `gamma = 0.0810, 0.2167, 0.2727, 0.2431` and
`omega = -0.233, -0.480, -0.741, -0.983` at `ky rho_s = 0.1, 0.2, 0.3, 0.4`; `(12,6)` agrees
to 2 %. Relative error of `gamma` in per cent at the four `ky`:

| (P,J) | trunc | hypcoll | lf (defaults) | lf parallel only | lf drifts only |
|---|---|---|---|---|---|
| (2,1) | +67 +33 +32 +38 | idem | +10 +29 +40 +60 (`omega` 2x off) | spurious mode | +88 +61 +70 +98 |
| (2,1), `q = 1` | | | **-4 +7 +4 -7** (`omega` 25 % low) | | |
| (3,1) | +35 +30 +32 +30 | | `q = 1`: +24 +19 +16 +11 | | |
| (4,2) | +32 +22 +30 +49 | +24 +18 +25 +43 | **+4 -3 -14 -47** | +11 +13 +21 +37 | +28 +2 -11 -40 |
| (4,2), `lf_qpar = 2` | | | +10 +1 -8 -34 | | |
| (6,3) | +5 0 +1 +9 | +6 +1 +2 +8 | -2 +4 +8 +12 | +3 0 0 +5 | **+4 +1 +2 +1** |
| (8,4) | +2 -2 -7 -22 | +2 -1 -5 -16 | **-2 0 +1 +3** | +3 0 -4 -17 | 0 -3 -3 -3 |
| (12,6) | 0 0 0 -2 | | 0 0 0 -3 | | |

Switching the closures off one at a time (`lf` columns: all three on):

| (P,J) | parallel + curvature (grad-B off) | parallel + grad-B (curvature off) |
|---|---|---|
| (4,2) | **-4 +5 +12 +23** | +17 +5 -3 -14 |
| (6,3) | **-5 0 +2 +5** | +5 +4 +5 +4 |
| (8,4) | **0 0 -1 -5** | +2 0 -2 -5 |
| (12,6) | **0 +1 0 -1** | +1 0 -1 -3 |

The frequencies of the closed runs are within 1–4 % of the reference from `(4,2)` on.
The grad-B (Laguerre) closure is the component that over-damps the ITG at `ky rho_s >= 0.3`
for `J <= 2` (with `J = 2` it reaches `n_{p,1}`), so it is **off by default**: with the
parallel and curvature closures the `(4,2)` set is within 5 % of the converged growth rates
for `ky rho_s <= 0.2` and within 25 % at `0.4` (truncation: 20–50 % everywhere), `(6,3)` is
within 5 % and `(8,4)` within 5 % where truncation is still 22 % off at `ky rho_s = 0.4`.
Below `(4,2)` only the one-term closures are usable (the two- and three-term ones reach the
density/potential and shift the frequency).

### 4.3 Entropy mode in a 2D Z-pinch (`Nz = 1`, kinetic electrons, collisionless)

`kappa_N = 1.6`, `kappa_T = 0.4` for both species, `sigma_e = 0.0234`; only the two drift
closures act (no parallel direction). Growth rates at `ky rho_s = 0.1, 0.3, 0.5, 0.7, 0.9,
1.1`; the reference `(64,32)` truncation run, `0.0597, 0.1506, 0.1881, 0.1902, 0.1775, 0.1622`,
is still decreasing by 3 % per doubling at the two highest `ky` (`(32,16)`: `0.1797`,
`(48,24)`: `0.1670`).

| (P,J) | trunc | hypcoll | lf |
|---|---|---|---|
| (4,2) | .083 .202 .219 .021 -1.57 -3.17 | .070 .188 .205 .000 .636 .909 | .071 .184 .245 .269 .272 .261 |
| (6,3) | .076 .195 .244 .224 .096 1.56 | .070 .186 .234 .214 .085 -.13 | .060 .153 .196 .209 .209 .204 |
| (8,4) | .070 .182 .237 .241 .200 .051 | .068 .177 .230 .233 .191 .041 | .057 .143 .178 .181 .171 .159 |
| (16,8) | .061 .156 .203 .219 .216 .200 | .062 .157 .202 .216 .212 .194 | .059 .147 .181 .180 .164 .146 |
| (32,16) | .060 .150 .188 .193 .188 .180 | | .060 .151 .188 .189 .174 .154 |
| (4,2), curvature closure only (defaults) | | | .085 .222 .296 .322 .310 .261 |
| (8,4), curvature closure only (defaults) | | | .062 .162 .216 .237 .238 .225 |
| (32,16), curvature closure only (defaults) | | | .060 .150 .187 .187 .174 .160 |

Truncation and hyper-collisions give spurious branches (negative or doubled growth
rates) beyond `ky rho_s ~ 0.5` up to `(6,3)`; the closed `(4,2)` set is qualitatively
right over the whole spectrum and `(8,4)` is within 10 % of the `(64,32)` values, which it
approaches from below while truncation approaches from above. Here both drift closures
matter: with the curvature closure alone (the defaults) the spurious branches are gone but
`(4,2)` and `(8,4)` overestimate the growth rates by 40–70 % and 25–40 %, about as much as
truncation does at `(8,4)`; `lf_perp = .true.` is the setting for drift-dominated 2D problems.

### 4.4 Rosenbluth–Hinton zonal flow residual (`testcases/Rosenbluth_Hinton_test/fort_01.90`)

Collisionless, `q0 = 1.4`, `eps = 0.1`, `R_RH = 0.0916`; the code's own best value is
`0.037` (`0.40 R_RH`) at `(32,8)` with `mu_p = 0.1` hyper-collisions (README of the test).
Findings at `(16,8)`:

| closure of the zonal row | plateau `<phi>(t>=50)/<phi>(0)` | spread |
|---|---|---|
| truncation, no dissipation | 0.069 | 1.37 (recurrence) |
| hyper-collisions `mu_p = 0.1` | 0.025 | 0.04 |
| parallel closure only | -0.068 | 0.37 (recurrence of the mirror/drift ladders) |
| parallel + hyper-collisions `mu_p = 0.1` | 0.028 | 0.07 |
| parallel + curvature closure | 0.043 | 0.07 |
| parallel + curvature + grad-B closure | unstable (exponential growth) | |

The grad-B closure on the `ky = 0` row is the one unstable combination found (also
alone), hence the default rule of Sec. 3.3. The parallel closure alone does not absorb
the zonal recurrence, which lives in the mirror-force (trapped particle) ladder that is
still truncated. With the defaults (parallel and curvature closures on the zonal row,
no grad-B closure there):

| (P,J) | hyper-collisions `mu_p = 0.1` (README of the test) | lf | lf + hyper-collisions |
|---|---|---|---|
| (8,4) | | 0.032 (0.35 `R_RH`) | 0.022 |
| (16,4) | | 0.042 (0.45) | 0.030 |
| (16,8) | 0.025 (0.27) | 0.043 (0.47) | 0.028 |
| (32,8) | 0.037 (0.40) | 0.057 (0.62) | 0.040 |

(mean over `t >= 50`, oscillation spread 0.04–0.08). The closed hierarchy is stable at
every resolution and gives the largest residual the code has produced so far, `0.62 R_RH`
at `(32,8)` against `0.40` with hyper-collisions; adding hyper-collisions on top erodes
it again, as they erode the truncated one.

### 4.5 Nonlinear cyclone base case

`64 x 48 x 16`, `(4,2)`, `nu = 0.05`, `full_sum` nonlinear closure, 4 MPI ranks each
(`testcases/landau_fluid_closure/nonlinear_CBC`). Ion heat flux `Q_x` averaged over
`t >= 100` (c_s/R), fluctuation std in parentheses; the converged value of the thesis at
`128 x 64 x 24`, `(16,8)` is `Q_x ~ 35`, and the `(4,2)` truncated run overestimates it there:

| closure | `<Q_x>`, `t >= 100` | `t >= 150` | run length |
|---|---|---|---|
| (4,2) truncation | 59.6 (8.2) | 62.2 (8.0) | t = 250 |
| (4,2) Landau-fluid, defaults (grad-B off) | 58.8 (8.4) | 61.0 (8.1) | t = 250 |
| (4,2) Landau-fluid, all three ladders | 48.4 (12.7) | 43.5 (10.1) | t = 250 |
| (8,4) truncation, same spatial resolution | 53.4 (13.0) | 49.2 (9.4) | t = 250 |

With the default closures the `(4,2)` heat flux is the truncated one within the
fluctuations, although the linear growth rates moved from +30/+49 % to +12/+23 % at
`ky rho_s = 0.3/0.4`; with the grad-B closure on it drops by 20 %, the direction of the
converged value but also the closure that under-predicts the linear growth at
`ky rho_s = 0.4`. The `(8,4)` truncated run at the same spatial resolution gives 53 (13),
i.e. all four runs agree within their fluctuations: at this resolution the closure neither
improves nor degrades the nonlinear flux. The transport is not controlled by the peak
linear growth rate alone (the zonal flow dynamics of the `ky = 0` row, where the grad-B
closure is off in both runs, and the saturation at `ky rho_s >~ 0.4` matter), and the
converged value of the thesis (~35 at `128 x 64 x 24`, `(16,8)`) is not reached by any
set at `64 x 48 x 16`. The nonlinear verdict on the closure at `(4,2)` is "no change";
the linear one is a clear improvement.

### 4.6 Electromagnetic instabilities with kinetic electrons (`testcases/landau_fluid_closure/electromagnetic`)

Decks of `testcases/linear_KBM_CBC` and `testcases/linear_MTM` run with `HYP_V = 'none'`,
adaptive time step, `A_par` only (`BPAR = .f.`), the closure with its defaults (parallel and
curvature ladders, grad-B off) and the on-the-fly eigenvalue (`LIN_GROWTH`; `gamma`, `omega`
in `c_s/R`, `omega < 0` in the ion direction). Nothing changes in the closure at finite
`beta` (`A_par` enters the `p = 1, 3` rows through the non-adiabatic moments, on which the
closure acts); what changes is that the electron streaming ladder phase mixes
`sqrt(m_i/m_e)` times faster than the ion one.

**Collisionless CBC of Pueschel's thesis (2009), Fig. 5.6** (`fort_template_pueschel.90`
with `nu = 0`, `ky rho_s = 0.2`, `m_i/m_e = 1764`, `Nx = 16`, `Nz = 24`, `MHD_PD = .t.`;
GENE values in GYACOMO's sign convention):

| beta (%) | GENE gamma, omega | LF (8,4) | LF (12,6) | trunc (8,4) | trunc (12,6) | LF (8,4), MHD_PD off |
|---|---|---|---|---|---|---|
| 0 | 0.40, -0.55 | 0.377, -0.563 | 0.401, -0.525 | no convergence (gamma 1.6-3.1, omega -1 to -2.5) | no convergence (gamma 2-4.8; ~7 in the README of the deck) | |
| 0.5 | 0.33, -0.62 | 0.337, -0.661 | | | | 0.323, -0.639 |
| 0.9 | 0.22, -0.68 | not converged in 200 R/c_s (gamma wanders -1.6..0.3, omega sweeps both directions) | | | | 0.224, -0.698 (still rising slowly at tmax = 70) |
| 1.1 | 0.17, +0.35 (TEM) | 0.180, -2.256 (KBM branch; settled, flagged unconverged at tmax = 70) | | | | 0.209, +0.901 (TEM, settled) |
| 1.35 | 0.5, -2.4 | 1.133, -2.097 | 1.121, -2.085 | | | 0.209, +0.951 (TEM, settled) |
| 1.6 | 0.87, -2.1 | 1.646, -1.849 | | | | 0.679, -2.066 |

The truncated collisionless kinetic-electron hierarchy never converges to the ITG (the
spurious electron mode documented in `testcases/linear_KBM_CBC/README`, which so far
required `nu >= 0.02`, i.e. `nu_e ~ 0.8 c_s/R`, and weakens the ITG by 25 %); the closed
(8,4) set converges in 30 R/c_s to the ITG within 6 % (gamma) and 2 % (omega) of GENE, the
closed (12,6) set within 0.3 % and 5 %, and the `beta = 0.5 %` point within 2 % and 7 %. The
closed electron ladder supplies the electron Landau damping the truncation lacks. On the KBM
branch (`beta >= 1.35 %`) the growth rate is insensitive to the closure and to (P,J) ((8,4)
and (12,6) within 1 %) but twice GENE's with a 15 % lower frequency, i.e. the same
discrepancy as the truncated `nu = 0.02` scan of the README; it belongs to the model (the
MHD pressure-gradient drift on the full magnetic drift, `alpha_MHD != 0` in the s-alpha
metric), not to the closure. `MHD_PD` ties the pressure-gradient drift and `alpha_MHD` to
one switch: with both on the KBM takes over below 0.9 % (nothing converges at 0.9 % even in
200 R/c_s; at 1.1 % the closed set is on the KBM branch), as in the README's truncated scan;
with both off (last column) the closed (8,4) set follows GENE on the ITG branch (0.22, -0.70
at 0.9 % vs 0.22, 0.68), finds the TEM at 1.1-1.35 % (0.21, +0.90 vs 0.17, +0.35) and the
KBM between 1.35 and 1.6 % (0.68, -2.07 at 1.6 % vs 0.87, 2.1). The thesis geometry
(`alpha_MHD = 0`, pressure drift kept) lies between the two settings; the KBM onset is a
model/geometry question, not a closure one.

**Collisional CBC with kinetic electrons** (`fort_template.90`, `nu = 0.02`, `ky rho_s =
0.3`, `Nx = 8`, `Nz = 24`; the trunc (12,6) column is the README scan):

| beta (%) | trunc (6,3) | LF (6,3) | trunc (12,6) | LF (12,6) | trunc (16,8) | LF (16,8) | trunc (24,12) | LF (24,12) |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.383, -0.891 | 0.353, -0.940 | 0.407, -0.956 | 0.384, -0.932 | 0.402, -0.956 | 0.384, -0.942 | 0.394, -0.945 | 0.387, -0.938 |
| 0.5 | not converged (wanders between abs(omega) ~ 5-6 modes) | 0.311, -1.232 | 0.363, -1.152 | 0.313, -1.119 | 0.373, -1.157 | 0.342, -1.148 | 0.349, -1.144 | 0.336, -1.135 |
| 1 | 0.457, -1.715 | 0.469, -1.814 | 0.397, -1.806 | 0.331, -1.885 | 0.218, -1.759 | not converged (gamma ~ 0, omega -1.59) | | |
| 1.3 | 0.978, -2.188 | 1.031, -2.206 | 1.028, -2.225 | 1.045, -2.269 | 1.036, -2.247 | | | |
| 2 | 2.041, -1.902 | 2.055, -1.908 | 2.050, -1.913 | 2.054, -1.923 | | | | |

At `beta = 0` truncation converges from above (0.407, 0.402, 0.394 at (12,6), (16,8), (24,12))
and the closure gives 0.384, 0.384, 0.387: both tend to ~0.39 from either side. The truncated (6,3) set fails at
`beta = 0.5 %`; the closed (6,3) set converges at every `beta`, within 10 % of the (24,12)
value at `beta = 0`, within 2 % of (16,8) on the KBM branch, frequencies within 7 %. At
`beta = 0.5 %` the truncated growth rate oscillates with (P,J) (0.363, 0.373, 0.349 at (12,6),
(16,8), (24,12)) while the closed one settles at 0.34 from (16,8) on (0.313, 0.342, 0.336); at `beta = 1 %` (ITG nearly
stabilised, KBM about to take over) nothing is converged: trunc drops from 0.40 to 0.22
between (12,6) and (16,8) and LF from 0.33 to ~0. This sensitivity of the transition region
is physical (GENE has an almost stabilised ITG and a TEM window there) and the closure does
not remove it.

**MTM deck of Frei et al. 2023 / Hamed 2019** (`testcases/linear_MTM/fort_template.90`,
`beta = 1.55 %`, `nu = 0.05`, `R/L_Te = 8`, `m_i/m_e = 370`, `ky rho_s = 0.3`, `Nx = 24`,
`Nz = 64`). Parity under `(kx,z) -> (-kx,-z)` from `check_mtm.py`: every run below has
`phi` even and `psi` odd (ballooning), so the dominant mode is an electron-direction
ballooning mode, not a tearing mode, with either closure:

| (P,J) | trunc gamma, omega | LF gamma, omega |
|---|---|---|
| (4,2) | 0.232, +1.714 | 0.012, +1.523 (flat from t = 30, flagged not converged at tmax = 60) |
| (8,4) | 0.118, +1.555 | 0.074, +1.520 |
| (12,6) | 0.088, +1.531 | 0.066, +1.520 |
| (16,8) | 0.072, +1.526 | 0.064, +1.524 |

Truncation converges from above (0.232, 0.118, 0.088, 0.072) and the closed (8,4) set (0.074)
already matches the truncated (16,8) one; the closed sequence is settled to 3 % from (12,6) on
(0.066, 0.064) while truncation still moves by 18 % between (12,6) and (16,8). The frequency is
+1.52-1.53 in every case from (8,4) on. The closed (4,2) set is too stable. For electron-driven electromagnetic modes the closure removes the spurious
collisionless electron mode and gains about two resolution levels, but four Hermite moments
are not enough for the electron response of these modes with either closure.

### 4.7 Near-marginal ITG modes and the threshold (`testcases/landau_fluid_closure/near_marginal`)

Modes close to marginal stability are the hard case for any velocity-space discretisation: the
growth rate is a small difference between the drive and the damping, both of which depend on
the fine structure of the response near the resonances, and the ITG threshold of the CBC is
known to converge slowly with the number of gyro-moments. The scan here is the linear CBC at
`ky rho_s = 0.3` of 4.2 (single-`ky` deck, 8 connected `kx` modes, `nu = 0.05` Dougherty, adiabatic
electrons) with `R/L_T` lowered from 6.96 to 2.5 at fixed `R/L_n = 2.22`, for `(P,J) = (4,2)`,
`(6,3)`, `(8,4)`, `(12,6)`, `(16,8)` with truncation (T) and the closure (LF, default setting), and a
`(24,12)` truncated reference at every gradient (`run_marg.py`, `run_marg2.py`, `analyse_marg.py`;
the Miller series: `run_miller.py`, `analyse_miller.py`). Every eigenvalue is converged to `1e-3`
by `LIN_GROWTH`; the threshold `R/L_T,crit` is the zero crossing of `gamma(R/L_T)` by linear
interpolation between the last stable and the first unstable point. Two geometries: the
`s-alpha` deck of 4.2 (`Nz = 24`) and the circular Miller deck of the stella benchmark
(`testcases/linear_ITG_W7X/convergence`, `Nz = 48`), which is the one compared with stella below.

**s-alpha, `nu = 0.05`.** The `(24,12)` reference gives `gamma = -0.107, -0.050, +0.004, 0.055,
0.104, 0.150, 0.194, 0.273` at `R/L_T = 3.0 ... 6.96`, i.e. the mode is marginal at `R/L_T = 3.96`
(`(16,8)`: 3.98 with truncation, 3.96 with the closure, growth rates within 1 % of `(24,12)`
everywhere). Threshold and relative error of `gamma` (per cent, against `(24,12)`):

| (P,J) | `R/L_T,crit` T | LF | error at 4.5, T / LF | at 5.0 | at 6.96 |
|---|---|---|---|---|---|
| (4,2) | 3.18 | 3.60 | +194 / +103 | +99 / +53 | +29 / +13 |
| (6,3) | 3.34 | 3.53 | +90 / +62 | +37 / +24 | +1 / +2 |
| (8,4) | 3.80 | 3.82 | -4 / +5 | -13 / -3 | -7.5 / -1 |
| (12,6) | 4.08 | 4.00 | -17 / -3 | -6 / -0.2 | -0.5 / 0 |
| (16,8) | 3.98 | 3.96 | -2 / +0.6 | -1 / -0.2 | -0.1 / -0.2 |

Truncation puts the threshold 0.8 and 0.6 below the converged value at `(4,2)` and `(6,3)` (the
low sets are too unstable), then overshoots it at `(12,6)` (+0.12, with the growth rate 17 % low at
`R/L_T = 4.5`) before settling at `(16,8)`; its error is non-monotonic in `(P,J)` and in `R/L_T`.
The closure halves the threshold error of the two lowest sets (-0.36 and -0.43), keeps the `(8,4)`
set within 5 % of the reference down to `R/L_T = 4.5` where truncation is 13 % off at 5.0, and
removes the `(12,6)` overshoot (threshold 4.00, growth rates within 3 %). In absolute terms the
closed sets carry one quarter to one half of the truncated error near the threshold
(`(4,2)`: 0.057 against 0.108 at `R/L_T = 4.5`; `(12,6)`: 0.002 against 0.009).

**s-alpha, collisionless.** Without collisions no set below `(24,12)` is converged near the
threshold: the `(24,12)` hyper-collision run is marginal at `R/L_T = 4.24` (truncation does not settle
at `(24,12)`), the `(16,8)` sets give 3.0 (T), 3.8 (HC) and 3.4 (LF), the `(12,6)` sets 3.9, 4.3 and
4.0 with unconverged eigenvalues at `R/L_T <= 3.5`, and the `(8,4)` sets lie on another branch at
every gradient (`gamma = 0.156` (T), 0.206 (HC), 0.224 (LF) at `R/L_T = 6.96` against 0.273). The
closure is not a substitute for collisions here: the near-marginal collisionless response has
velocity-space structure that neither a closed nor a truncated low-order hierarchy represents,
and the problem is not the reflection at the last moment that the closure removes. The
finite-collisionality case above is the physically relevant one for the threshold.

**Circular Miller, `nu = 0.05`, `Nz = 48`.** The geometry is more unstable: the `(24,12)` reference
gives `gamma = -0.102, -0.040, +0.021, 0.078, 0.131, 0.180, 0.227, 0.272, 0.351` at
`R/L_T = 2.5 ... 6.96`, a threshold of 3.33 (`(16,8)`: 3.33 and 3.32, growth rates within 0.3 %; a
4-mode `kx` chain gives the same `(16,8)` values to four digits). Errors against `(24,12)`:

| (P,J) | `R/L_T,crit` T | LF | error at 3.5, T / LF | at 4.0 | at 6.96 |
|---|---|---|---|---|---|
| (4,2) | 2.81 | 3.13 | +459 / +177 | +125 / +55 | +19 / +5 |
| (6,3) | 2.86 | 3.03 | +260 / +164 | +57 / +34 | +0.2 / -0.8 |
| (8,4) | 3.13 | 3.22 | +70 / +37 | +4 / -2 | -2 / -0.4 |
| (12,6) | 3.36 | 3.35 | -20 / -14 | -3 / -0.7 | +0.1 / +0.3 |
| (16,8) | 3.33 | 3.32 | +2 / +5 | +0.2 / +0.9 | -0.2 / -0.2 |

Same picture: truncation is 0.5 below the threshold at `(4,2)` and `(6,3)`, the closure 0.2 and 0.3;
at `(8,4)` the closed set is within 2 % at `R/L_T = 4.0` and both are within 0.1 of the threshold.
The closure gains less here than in `s-alpha` because truncation itself does better in this
geometry (no `(12,6)` overshoot, `(8,4)` within 4 %); the ordering is unchanged.

**Comparison with a velocity-grid code: stella.** The Miller case is the circular-Miller deck of
`testcases/linear_ITG_W7X/convergence`, which the stella code (Barnes et al. 2019, `master`
2b8e269 of Oct 2026, built with CMake) runs on the same equilibrium: `aky = 0.42426`
(`ky rho_s = 0.3`), `nx = 32`, `nzed = 48`, linked boundary, `vpa_max = vperp_max = 3`, Gauss-Laguerre
`mu` grid, streaming and mirror implicit, drifts explicit (RK3), `delt = 0.05` reduced to the CFL step
0.0228 `a/v_th`, `tend = 80`, and a ladder of velocity grids `(nvgrid, nmu) = (4,2) ... (32,16)` plus
rectangular `(24,6)`, `(12,12)`, `(48,12)`, `(24,24)`, `(48,24)` grids at `R/L_T = 4.0` and 6.96
(`run_stella.py`, `perlmutter/run_stella_pm*.py`, `analyse_stella.py`). The number of velocity-space
degrees of freedom is `2 nvgrid nmu` grid points against `(P+1)(J+1)` moments. Units: stella time
is `a/v_th` with `v_th = sqrt(2T/m)`, so `1 c_s/R = sqrt2 (R/a) v_th/a = 3.928 v_th/a` for `a/R = 0.36`,
`omega` has the opposite sign, and the Dougherty frequency is `vnew_ref = nu (a/R)/sqrt2 = 0.012728`
(both operators have the eigenvalues `-nu (p + 2j + k_perp^2 rho_s^2)` on the Hermite-Laguerre
basis). The growth rate is read from the `kx = 0` row of the `theta0 = 0` chain of the `.omega`
file (the global `|phi|^2` fit mixes the five `theta0` chains of the box).

Two things had to be sorted out first. (i) The collision frequency converted the wrong way
(`vnew_ref = 0.098`, 7.7 times too collisional) makes the mode stable at the CBC gradient on every
converged grid. (ii) stella's implicit Dougherty scheme (`collisions_implicit = .true.`) carries a
first-order time-step error that is large at the CFL step: at `(12,6)`, `R/L_T = 6.96`, `nu = 0.05`
it gives `gamma = 0.317` (`omega = -0.612`) at `dt = 0.0228` and 0.355 (`-0.620`) at both `dt = 0.01`
and 0.0025, against 0.362 (`-0.625`) with the explicit scheme and 0.287 with the conserving terms
switched off, i.e. the split step loses part of the momentum/energy conservation at the CFL step
and still sits 2 % below the explicit scheme when converged in `dt`. GYACOMO `(12,6)` gives
`0.352 / -0.626` with its gyrokinetic Dougherty operator and `0.362 / -0.634` with the
drift-kinetic one (the FLR part of the operator is a 3 % effect at this `nu` and `k_perp`). The
ladder below therefore uses explicit collisions (same CFL step). At higher collisionality the
explicit stella operator and GYACOMO's gyrokinetic one part company (`nu = 0.2`: stella 0.380,
GYACOMO 0.329, drift-kinetic 0.378; `nu = 0.5`: 0.372 against 0.273): stella's explicit operator
shows no FLR stabilisation although the `nu k_perp^2 rho_s^2` term is in the code; this is not
pursued here since the comparison is made at `nu = 0.05`, where the discrepancy between the
converged growth rates is within the resolution scatter.

**Collisionless Miller ladder.** With `nu = 0` the two codes agree where both converge: stella
gives `gamma = 0.3394, 0.3413, 0.3494, 0.3510, 0.3509` at `R/L_T = 6.96` for 64, 144, 256, 576 and
1024 points (`omega = -0.604`), GYACOMO `(24,12)` 0.3544 (T) / 0.3523 (HC) (1 %), and at `R/L_T = 4.0`
stella 0.1466, 0.1146, 0.0965, 0.0848, 0.0826 (+77, +39, +17, +2.7 % against 1024 points, i.e.
convergence from above) against 0.0776 (T) / 0.0778 (HC) for `(24,12)` (6 %). Near the threshold
neither discretisation is converged below ~500 degrees of freedom: the stella thresholds are
3.30, 3.46, 3.23 and 3.29 for 144 to 1024 points with a spurious unstable branch at `R/L_T = 2.5`
below 576 points and the stable side at 2.5 still moving (-0.17 at 576, -0.10 at 1024 points), and
the GYACOMO sets below `(24,12)` settle on other branches at `R/L_T <= 3.5` with truncation,
hyper-collisions and the closure alike (`(16,8)`: `gamma(4.0) = 0.106 / 0.092 / 0.112`, `(12,6)`:
0.037 / 0.041 / 0.040 with `omega` from -0.41 to -0.55), so that no threshold can be assigned
(`run_miller_pm2.py`, `analyse_miller.py --nu 0`). As in the s-alpha case, the closure does not
replace collisions at marginality.

**Collisional Miller ladder (explicit collisions) against GYACOMO.** The finest stella grids
reproduce the GYACOMO reference: `gamma = 0.0782 / 0.3551` at `R/L_T = 4.0 / 6.96` on `(48,24)` (2304
points) against `0.0777 / 0.3513` for `(24,12)` (0.6 and 1.1 %), `omega = -0.458 / -0.630` against
`-0.454 / -0.627`, threshold 3.32 (`(32,16)`) against 3.33. Ladder (threshold and error against
`(48,24)`; the GYACOMO lines are repeated from the table above for the equal-DOF comparison):

| velocity-space DOF | code, set | `R/L_T,crit` | error at 4.0 | at 6.96 |
|---|---|---|---|---|
| 15 | GM (4,2) T / LF | 2.81 / 3.13 | +125 / +55 | +19 / +5 |
| 16 | stella (4,2) | spurious mode (`gamma` 0.0002-0.06, `omega` > 0) | - | - |
| 28 | GM (6,3) T / LF | 2.86 / 3.03 | +57 / +34 | +0.2 / -0.8 |
| 36 | stella (6,3) | 4.17 (spurious branch at `R/L_T <= 4`) | -184 | +21 |
| 45 | GM (8,4) T / LF | 3.13 / 3.22 | +4 / -1.7 | -1.8 / -0.4 |
| 64 | stella (8,4) | 2.81 | +88 | +0.5 |
| 91 | GM (12,6) T / LF | 3.36 / 3.35 | -2.8 / -0.7 | +0.1 / +0.3 |
| 144 | stella (12,6) | 3.19 | +18 | +1.9 |
| 153 | GM (16,8) T / LF | 3.33 / 3.32 | +0.2 / +0.9 | -0.2 / -0.2 |
| 256 | stella (16,8) | 3.28 | +7.5 | +1.2 |
| 325 | GM (24,12) T | 3.33 | 0 | 0 |
| 576 | stella (24,12) | 3.31 | +2.8 | +0.4 |
| 1024 | stella (32,16) | 3.32 | +1.2 | +0.2 |
| 288 / 288 | stella (24,6) / (12,12) | - | +19 / +2.2 | +1.9 / +0.4 |
| 1152 / 1152 | stella (48,12) / (24,24) | - | +3.0 / -0.1 | +0.5 / 0 |

The velocity grid converges from above near the threshold and needs about 600 points for 2 %
at `R/L_T = 4.0`, where the closed `(8,4)` set (45 moments) is within 2 % and the closed `(12,6)` set
(91 moments) within 1 %; at equal degrees of freedom the gyro-moment hierarchy is one to two
orders of magnitude more accurate near marginality with either closure, and the Landau-fluid
closure gains another factor two to four over truncation. Away from the threshold
(`R/L_T = 6.96`) the two discretisations are comparable (1-2 % from 45 moments or 64 points). The
rectangular grids show that the near-marginal accuracy of the grid is set by `nmu`, not `nvgrid`
(`(12,12)`: 2.2 % with 288 points; `(48,12)`: 3.0 % with 1152), i.e. by the resolution of the
perpendicular energy and of the trapped-passing structure rather than of the parallel resonance,
consistent with the gyro-moment convergence being limited by `J` rather than `P` here. The
coarsest grids (16 and 36 points) support a spurious numerical mode (`omega` in the electron
direction at 16 points, a second branch below `R/L_T = 4` at 36 points), the analogue of the
spurious branches of the truncated low-order hierarchy. These results are the near-marginal figure of the
manuscript (figure `cbc_marginal` of the writing project `gyac_landau_fluid_closure`; drawn from the raw runs by
`testcases/landau_fluid_closure/near_marginal/letter_fig4.py`).

## 5. Recommendations and open points

- Use `hierarchy_closure = 'landau_fluid'` with the defaults (parallel and curvature
  closures, grad-B off) for `(P, J) >= (4,2)` in tokamak geometry; add `lf_perp = .true.`
  for drift-dominated 2D (Z-pinch) problems; for `(2,1)` and `(3,1)` set
  `lf_qpar = lf_qdrift = lf_qperp = 1` (unconditionally dissipative, growth rates within
  10 % at `(2,1)` on the CBC, frequencies 25 % low).
- Keep `HYP_V = 'hypcoll'` with a small `mu_p` for the zonal flows when the Rosenbluth–Hinton
  residual matters; the closure does not replace it there.
- The drift closures are fitted ladder by ladder; the coupling of the `v_par^2` and
  `mu` parts of the drift resonance and the FLR kernels at `k_perp rho >~ 1` are not in the
  fit, which is where the `(4,2)` over-damping at `ky rho_s = 0.4` and the slower
  convergence of the closed Z-pinch runs at high `ky` come from. A fit of the two
  drift closures together on the 2D `(p, j)` response, or on the toroidal response at
  finite `k_par` as Beer did, is the natural next step.
- The parallel closure needs `num_procs_z = 1`; an MPI gather along `z` would lift this.
- A closure of the mirror-force ladder (trapped particles) is missing; it is what limits
  the zonal flow residual at a given `P`.
- Nonlinearly, compare against the `(8,4)` run at `64 x 48 x 16` (deck in
  `testcases/landau_fluid_closure/nonlinear_CBC`) before drawing conclusions on the heat
  flux; the closure was designed and validated on the linear response.

- Kinetic electrons at finite `beta`: use the closure with its defaults and `(P,J) >= (8,4)`; it makes the
  collisionless case runnable (no spurious electron mode, no `nu >= 0.02` needed) but `(4,2)` remains
  insufficient for electron-driven modes with either closure (Sec. 4.6).
