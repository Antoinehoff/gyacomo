# cosolver: gyrokinetic collision matrices for GYACOMO

GYACOMO applies the gyrokinetic (finite k_perp) Sugama, improved Sugama, Landau
(Coulomb) and Lorentz collision operators through Hermite-Laguerre matrices read from an HDF5
file (`mat_file` in the `&COLLISION` namelist). This package writes those
files. It replaces the original COSOlver code, whose sources are lost; the
physics is that of Frei et al., *J. Plasma Phys.* 87, 905870501 (2021).

## Use

Python 3 with numpy, scipy and h5py (the repository `.venv`); pytest for the
tests. From the repository root:

```sh
python -m cosolver --model SG --pmax 20 --jmax 10 --kmax 8 --nk 150 --nproc 6
```

| option | meaning |
|---|---|
| `--model` | `SG` Sugama, `IS` improved Sugama, `LD` Landau/Coulomb, `LR` Lorentz (pitch-angle scattering with momentum conservation, like species), `DG` Dougherty (like species; for tests, GYACOMO has it built in) |
| `--pmax`, `--jmax` | largest Hermite and Laguerre degrees. A file serves every run with smaller (P, J): the matrix elements do not depend on the truncation |
| `--kmax`, `--nk`, `--grid` | k_perp rho_s grid from 0 to `kmax`; `quadratic` (default, dense near 0) or `uniform` |
| `--sigma-e`, `--tau-i` | sqrt(m_e/m_i) and T_i/T_e. They are built into the file: one file per mass and temperature ratio |
| `--dk` | drift-kinetic file, the k_perp = 0 matrices only (`GK_CO = .f.`) |
| `--nproc`, `--resume` | processes (one k_perp point each); keep the points already written |
| `--legacy-ee` | not physical, see "Comparison with published results" |

In GYACOMO:

```fortran
&COLLISION
  collision_model = 'SG'      ! 'IS', 'LD', 'LR': selects the matrix path, the file decides the operator
  GK_CO           = .t.
  INTERSPECIES    = .t.
  mat_file        = 'gk_sugama_P_20_J_10_N_150_kpm_8.0_sige_0.023338_taui_1.000.h5'
/
```

`mat_file` is a 128 character string: use a short path or a link. The cost of
the Sugama, improved Sugama and Lorentz files is seconds per k_perp point; the Landau ion-ion
matrix at (20,10) takes 3 s at k_perp rho_s = 0.5 and 90 s at 8 on one core
(1 to 3 GB of memory).

## File layout

What `load_COSOlver_mat` (`src/cosolver_interface_mod.f90`) reads:

```
/dims_i, /dims_e      [Pmax, Jmax]
/coordkperp           k_perp rho_s, ascending, first entry 0
/NNNNN/Caapj/Ceepj    like-species matrices (test + field); NNNNN = 00000, 00001, ...
/NNNNN/Caapj/Ciipj      is the 0-based index in coordkperp
/NNNNN/Ceipj/CeipjT   electrons on ions, test and field parts
/NNNNN/Ceipj/CeipjF
/NNNNN/Ciepj/CiepjT   ions on electrons
/NNNNN/Ciepj/CiepjF
```

A matrix C has the row of the output moment and the column of the input
moment, index (Jmax+1) p + j; the datasets hold its transpose, because GYACOMO
reads them in Fortran order. The matrices are per unit nu_ab (normalization of
Frei et al. 2021, the same as GYACOMO's built-in drift-kinetic matrices) and act
on the moments of the non-adiabatic part h of the distribution functions, test
part on those of species a and field part on those of species b. GYACOMO
interpolates linearly in k_perp between the stored points; the test part grows
exactly like k_perp^2, hence the default grid dense near 0.

The Larmor argument of a species is b_a = k_perp v_ta/Omega_a =
sgn(q_a) k_perp sigma_a sqrt(2 tau_a) with k_perp in rho_s units, as in
GYACOMO's kernels (charges +-1).

## Method

No closed-form gyro-moment sums are evaluated. The operators are projected on
the Hermite-Laguerre basis by Gauss quadrature in velocity space, in double
precision.

For one Fourier mode the gyrokinetic operator is the gyro-average at fixed
gyrocentre of `e^{+i k.rho_a} C[e^{-i k.rho_b} h_b]`.

- **Test part** (`flr.py`). A Fokker-Planck test operator is local in velocity;
  the phases turn every velocity derivative into `d/dv - i kappa` with
  `kappa = k x b/Omega`, the terms linear in kappa gyro-average to zero and

      C_test(k_perp) = C_test(0) + b_a^2 R2,

  with R2 the matrix of the classical diffusion term
  `-(1/2)[D_perp (1 + xi^2) + D_par (1 - xi^2)]` (Frei et al. 2021, eq 3.72).
  `C_test(0)` is the drift-kinetic matrix (`dk.py`, the construction of
  `src/coulomb_matrices_mod.f90`).
- **Field part and every finite-rank term** (`gyro.py`). With the Jacobi-Anger
  expansion of the phases, an isotropic operator acts on the gyro-harmonic m of
  a spherical harmonic l as a radial operator K_l that does not depend on m:

      C[pj, p'j'] = 2 pi sum_{m>=0} a_m sum_{l>=m} int v^2 dv A^a_{pj,lm}(v) K_l[B^b_{p'j',lm}](v),
      A_{pj,lm}(v) = int dxi Pbar_l^m(xi) HL_pj J_m(b v sqrt(1 - xi^2)).

  J_m(-z) = (-1)^m J_m(z) carries the sign of the charge.
  - Sugama (`sugama.py`): rank-one terms in l = 1 (parallel momentum with J0,
    perpendicular momentum with J1) and l = 0 (energy), radial functions in
    closed form, including the terms for T_a /= T_b.
  - Improved Sugama (`sugama.py`, Sugama et al. 2019): the Sugama operator
    plus `P_a (C^Landau - C^Sugama) P_b`, P the projector on the functions
    `F_M v L_k^(3/2)(v^2)`, k = 0, 1 (momentum and heat flux, the three
    components of v), so that the friction and heat-flux matrix elements are
    those of the Landau operator. Same definition as GYACOMO's built-in
    drift-kinetic `IS`; four more rank-one terms in l = 1, polynomial radial
    functions.
  - Lorentz (`lorentz.py`): one rank-one term in l = 1.
  - Landau (`landau.py`, `rosenbluth.py`): K_l is the multipole expansion of
    the Rosenbluth potentials for every l, integrated on a panelled Gauss grid
    with sub-rules graded towards the peak of the kernels (accurate to 1e-12 up
    to l = 200). The sums over l and m stop when the remaining terms are below
    a tolerance; about l <= 190, m <= 55 for (20,10) at k_perp rho_s = 8.
- **Polarization**. Nothing is stored: the matrices act on h. The only term of
  Frei et al. 2021 not carried by h multiplies C(F_Ma, F_Mb), which vanishes
  for the Sugama, improved Sugama (at T_a = T_b), Lorentz and Dougherty models
  and for Landau at T_a = T_b; for
  Landau at T_a /= T_b it is dropped, as is the equilibrium temperature
  equilibration.

## Verification

`python -m pytest cosolver/tests` (about 110 tests, half a minute):

- drift-kinetic matrices against `unit/fixtures/coulomb_matrices_ref.txt` and
  against closed-form elements (like species: `C_20,20 = -(16/15) sqrt(2/pi)`
  for Landau, `-(64/45) sqrt(2/pi)` for Sugama, ...; momentum exchange for any
  mass and temperature ratio);
- the gyrokinetic Dougherty operator through the engine against its closed
  form in the kernels K_n (Frei, Hoffmann & Ricci 2022, eqs C3-C5), to 1e-13;
- every operator at k_perp = 0 against the drift-kinetic matrices, for like,
  electron-ion, ion-electron and unequal temperature pairs, to 1e-11;
- every operator at finite k_perp against an independent route (`series.py`):
  the Legendre-Sonine series structure of Frei et al. 2021 (eqs 3.35, 3.47-3.48)
  with the drift-kinetic blocks, to 1e-10 (1e-13 when converged), up to Larmor
  arguments of 3.5;
- the Rosenbluth integrals against incomplete gamma functions up to l = 200;
- symmetry and negative definiteness of the like-species operators,
  independence of the truncation (P, J), convergence in l and m.

With GYACOMO (`python -m cosolver.validation.<name>`, needs a built executable,
`$GYACOMO_EXEC` or `bin/gyacomo23_dp`):

- `round_trip`: a drift-kinetic file read with `GK_CO = .f.` gives the growth
  rates of `mat_file = 'none'` to 1e-11 (dataset names, index order,
  transposition, normalization);
- `dougherty_check`: the gyrokinetic Dougherty matrix file gives the growth
  rates of `collision_model = 'DG'` (Larmor radius of each species, J1 sign,
  k_perp grid, moments of h);
- `zpinch_entropy_mode`: see below; GYACOMO with the matrix files and the
  eigenvalue solver `zpinch.py` agree to 1e-6;
- `frei2022_itg`: ITG growth rates of Frei, Hoffmann & Ricci (2022), Figs 8-9,
  compared point by point with the published lines read from the images of
  the paper (`validation/data/frei2022_figs8_9.json`; the improved Sugama
  operator is added, without reference);
- `file_check <file>`: runs a (4,2) Z-pinch case with any hydrogen, T_i = T_e
  file and compares with matrices computed directly at each ky (block
  extraction from a larger file and k_perp interpolation).

## Comparison with published results

- **Local ITG** (Frei, Hoffmann & Ricci, *J. Plasma Phys.* 88, 2022, Figs 8
  and 9; ion-ion collisions only, (P,J) = (18,6)). The reference is the band
  covered by the stroke of each published line (about 0.001 in gamma). In ten
  of the twelve panels (slab and toroidal at nu = 0.1 and 1, slab at
  nu = 0.01, gyrokinetic and drift-kinetic) 481 of the 493 points of the
  Coulomb, Sugama and pitch-angle curves lie in the band, the others within
  0.002 of it. Three things do not match:
  - toroidal, nu = 0.01 (both figures): for k_perp > 0.8 the curves computed
    at (18,6) are up to 0.01 below the published ones; at (28,10) they fall in
    the bands (`--pmax 28 --jmax 10`). The published lines of these two panels
    are those of the converged hierarchy;
  - the published gyrokinetic Dougherty line is below the one of the operator
    of eqs C3-C5 (the one built in GYACOMO) by up to 0.02 at nu = 0.1; the
    drift-kinetic Dougherty lines agree. Not explained;
  - the published drift-kinetic Dougherty line of the slab nu = 1 panel is
    off by 0.05: it coincides at every point with the nu = 0.1 curve.

  The drift-kinetic matrices must act on the gyrocentre moments to reproduce
  Fig. 9; acting on the non-adiabatic moments they give growth rates up to
  0.016 lower for k_perp > 1.
- **Z-pinch entropy mode** (Hoffmann, Frei & Ricci, *J. Plasma Phys.* 89, 2023,
  Fig. 10; kinetic electrons). At nu = 0.1 the published Dougherty and Sugama
  curves are reproduced to 0.003-0.03. The published Coulomb and Lorentz curves
  are reproduced, to 0.001-0.01, **only if the electron-electron matrix is
  evaluated at the ion Larmor radius** (`--legacy-ee`: the electron block is
  then the ion block at the same k_perp rho_s). With the electron Larmor
  radius, which is what the kernels of GYACOMO use and what the published
  Sugama curves correspond to, both operators damp the mode much less at
  ky rho_s ~ 1 and the Coulomb result stays close to the Sugama one. The old
  Coulomb and pitch-angle matrix files therefore overestimated the electron
  classical diffusion by about m_i/m_e. In the nu = 0.01 panels every curve,
  the built-in Dougherty included, is 3 to 15 % above the published one at low
  ky: a difference in the runs, not in the matrices.

The improved Sugama operator has no published gyrokinetic curve in these two
papers. In both cases its growth rates lie between the Sugama and Coulomb ones
and close to Sugama (the correction acts on friction and heat flux, which
matter little for these perpendicular modes).

## Limits

- Gyro-averaged operators do not conserve the gyrocentre density at finite
  k_perp (classical diffusion): conservation is exact at k_perp = 0 only.
- Charges +-1; electrons and ions only (what GYACOMO's loader accepts).
- `LR` from a file has the momentum-restoring field part; the `LR` operator
  built in GYACOMO (`mat_file = 'none'`) is the test part alone.
- The improved Sugama correction covers the l = 1, k <= 1 plane only (as in
  GYACOMO); it is not checked for negative definiteness in general (it holds
  for like species at the k_perp tested). For T_a /= T_b the Landau elements it
  restores include the friction of the unequal-temperature background.
- The sign of the electron-ion terms with odd m in the original files is not
  known; the physical one is used here.
