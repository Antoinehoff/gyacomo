"""Helpers to run small linear GYACOMO cases for the validation scripts."""
import os
import subprocess

import h5py
import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "work")

ZPINCH_DECK = """&BASIC
  nrun       = 99999999
  dt         = {dt}
  tmax       = {tmax}
  maxruntime = 72000
  job2load   = -1
/
&GRID
  pmax   = {pmax}
  jmax   = {jmax}
  Nx     = 2
  Lx     = 1.0e4
  Ny     = {ny}
  Ly     = {ly}
  Nz     = 1
  SG     = .f.
  Nexc   = 1
/
&GEOMETRY
  geom   = 'z-pinch'
/
&DIAGNOSTICS
  dtsave_0d = {dtsave}
  dtsave_1d = -1
  dtsave_2d = -1
  dtsave_3d = -1
  dtsave_5d = -1
  write_doubleprecision = .t.
  write_gamma = .f.
  write_hf    = .f.
  write_phi   = .f.
  write_Na00  = .f.
  write_Napj  = .f.
  write_dens  = .f.
  write_fvel  = .f.
  write_temp  = .f.
/
&MODEL
  LINEARITY = 'linear'
  Na      = 2
  mu_x    = 0.0
  mu_y    = 0.0
  N_HD    = 4
  mu_z    = 0.0
  HYP_V   = 'hypcoll'
  mu_p    = 0.0
  mu_j    = 0.0
  nu      = {nu}
  beta    = 0.0
  ADIAB_E = .f.
/
&CLOSURE
  hierarchy_closure='truncation'
  dmax = -1
  nonlinear_closure='truncation'
  nmax = 0
/
&SPECIES
 name_ = 'ions'
 tau_  = {tau_i}
 sigma_= 1.0
 q_    = 1.0
 k_N_  = {k_n}
 k_T_  = {k_t}
/
&SPECIES
 name_ = 'electrons'
 tau_  = 1.0
 sigma_= {sigma_e}
 q_    =-1.0
 k_N_  = {k_n}
 k_T_  = {k_t}
/
&COLLISION
  collision_model = '{model}'
  GK_CO           = {gk_co}
  INTERSPECIES    = {interspecies}
  mat_file        = '{mat_file}'
/
&INITIAL
  INIT_OPT         = 'phi'
  ACT_ON_MODES     = 'donothing'
  init_background  = 0.0
  init_noiselvl    = 0.005
  iseed            = 42
/
&TIME_INTEGRATION
  numerical_scheme = 'RK4'
/
&LINEAR_GROWTH
  LIN_GROWTH  = .t.
  lin_tol     = {lin_tol}
  lin_nconv   = 5
  lin_ceiling = 1.0e3
  lin_floor   = 1.0e-3
/
"""

ZPINCH_DEFAULTS = dict(dt=0.01, tmax=30.0, pmax=4, jmax=2, ny=32, ly=2 * np.pi / 0.1,
                       dtsave=0.5, nu=0.1, tau_i=1.0, sigma_e=0.023338, k_n=2.0, k_t=0.5,
                       model="DG", gk_co=True, interspecies=True, mat_file="none",
                       lin_tol=1.0e-30)


def executable():
    """The GYACOMO executable: $GYACOMO_EXEC, or the newest double precision build."""
    path = os.environ.get("GYACOMO_EXEC")
    if path:
        return path
    for candidate in ("bin/cosolver_check/gyacomo23_dp", "bin/gyacomo23_dp"):
        path = os.path.join(REPO, candidate)
        if os.path.exists(path):
            return path
    raise FileNotFoundError("no GYACOMO executable, set GYACOMO_EXEC")


def logical(value):
    return ".t." if value else ".f."


def run_zpinch(name, workdir=WORK, **options):
    """Run a linear Z-pinch case in workdir/name and return (ky, gamma, omega).

    The fields are kx = 0 (and a second, nearly identical kx = 2 pi/Lx), one
    point along z, ky = 2 pi n/Ly. With the default lin_tol the run goes to
    tmax and the last growth rate measurement is returned.
    """
    params = dict(ZPINCH_DEFAULTS, **options)
    params["gk_co"] = logical(params["gk_co"])
    params["interspecies"] = logical(params["interspecies"])
    rundir = os.path.join(workdir, name)
    os.makedirs(rundir, exist_ok=True)
    mat_file = params["mat_file"]
    if mat_file != "none":
        # mat_file is a 128 character string in GYACOMO: link the file in the run folder
        link = os.path.join(rundir, "matrices.h5")
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(os.path.abspath(mat_file), link)
        params["mat_file"] = "matrices.h5"
    with open(os.path.join(rundir, "fort_00.90"), "w") as f:
        f.write(ZPINCH_DECK.format(**params))
    output = os.path.join(rundir, "outputs_00.h5")
    if os.path.exists(output):
        os.remove(output)
    with open(os.path.join(rundir, "out_00.txt"), "w") as log:
        result = subprocess.run([executable(), "0"], cwd=rundir, stdout=log,
                                stderr=subprocess.STDOUT)
    if result.returncode != 0 or not os.path.exists(output):
        raise RuntimeError(f"GYACOMO failed in {rundir}, see out_00.txt")
    return read_growth(output)


def read_growth(output):
    """(ky, gamma, omega) of the last growth rate measurement."""
    with h5py.File(output, "r") as f:
        ky = f["data/grid/coordky"][:]
        gamma = f["data/var0d/lin_gamma"][-1]
        omega = f["data/var0d/lin_omega"][-1]
    return ky, gamma, omega
