MODULE model
  ! Module for diagnostic parameters
  USE prec_const
  IMPLICIT NONE
  PRIVATE
  ! INPUTS
  CHARACTER(len=16), &
            PUBLIC, PROTECTED ::LINEARITY= 'linear'   ! To turn on non linear bracket term
  REAL(xp), PUBLIC, PROTECTED ::    mu_x =  0._xp     ! spatial    x-Hyperdiffusivity coefficient (for num. stability)
  REAL(xp), PUBLIC, PROTECTED ::    mu_y =  0._xp     ! spatial    y-Hyperdiffusivity coefficient (for num. stability)
  INTEGER,  PUBLIC, PROTECTED ::    N_HD =  4         ! order of numerical perpendicular spatial diffusion
  INTEGER,  PUBLIC, PROTECTED ::   N_HDz =  4         ! order of numerical parallel spatial diffusion
  LOGICAL,  PUBLIC, PROTECTED ::   HDz_h =  .false.    ! to apply z-hyperdiffusion on non adiab part
  LOGICAL,  PUBLIC, PROTECTED :: CONS_DZ =  .false.    ! parallel streaming derivative in the form that cancels the mirror
                                                      ! term exactly in the free energy budget (collocated z grid only)
  REAL(xp), PUBLIC, PROTECTED ::    mu_z =  0._xp     ! spatial    z-Hyperdiffusivity coefficient (for num. stability)
  REAL(xp), PUBLIC, PROTECTED ::    mu_p =  0._xp     ! kinetic para hyperdiffusivity coefficient (for num. stability)
  REAL(xp), PUBLIC, PROTECTED ::    mu_j =  0._xp     ! kinetic perp hyperdiffusivity coefficient (for num. stability)
  CHARACTER(len=16), &
  PUBLIC, PROTECTED ::   HYP_V = 'hypcoll'  ! hyperdiffusion model for velocity space ('none','hypcoll','dvpar4')
  INTEGER,  PUBLIC, PROTECTED ::      Na =  1         ! number of evolved species
  LOGICAL,  PUBLIC            :: ADIAB_E =  .false.   ! adiabatic electron model
  LOGICAL,  PUBLIC            :: ADIAB_I =  .false.   ! adiabatic ion model
  REAL(xp), PUBLIC, PROTECTED ::   tau_i =  1.0       ! electron-ion temperature ratio for ion adiabatic model
  REAL(xp), PUBLIC, PROTECTED ::     q_i =  1.0       ! ion charge for ion adiabatic model
  REAL(xp), PUBLIC, PROTECTED ::      nu =  0._xp     ! collision frequency parameter
  REAL(xp), PUBLIC, PROTECTED ::    k_gB =  1._xp     ! artificial magnetic gradient tuner  (L_ref/L_gB)
  REAL(xp), PUBLIC, PROTECTED ::    k_cB =  1._xp     ! artificial magnetic curvature tuner (L_ref/L_cB)
  REAL(xp), PUBLIC, PROTECTED ::    k_mB =  1._xp     ! artificial mirror force tuner       (L_ref/L_cB)
  REAL(xp), PUBLIC, PROTECTED ::    k_tB =  1._xp     ! artificial trapping term tuner      (L_ref/L_cB)
  REAL(xp), PUBLIC, PROTECTED ::   k_ldB =  1._xp     ! artificial Landau damping tuner     (L_ref/L_cB)
  REAL(xp), PUBLIC, PROTECTED ::    beta =  0._xp     ! electron plasma Beta (8piNT_e/B0^2)
  ! Parallel magnetic fluctuations delta B_par (compressional component), solved
  ! from perpendicular pressure balance together with Poisson. Needs beta > 0.
  LOGICAL,  PUBLIC, PROTECTED ::    BPAR =  .false.
  ! Parallel nonlinearity -(q/m) grad_par<phi - v_par psi> dg/dv_par (and the
  ! nonlinear streaming that pairs with its psi part), one order higher in rho*
  ! than the ExB bracket, see nonlinear_mod. Collocated z grid only.
  CHARACTER(len=16), &
            PUBLIC, PROTECTED ::   PARNL = 'none'     ! 'none', 'phi' (phi part only) or 'full' (phi and psi parts)
  REAL(xp), PUBLIC, PROTECTED ::rho_star =  0._xp     ! rho_s/L_ref, the size of the parallel nonlinearity
  LOGICAL,  PUBLIC, PROTECTED :: PARNL_ELEC_ONLY = .false. ! apply it to the negatively charged species only
  REAL(xp), PUBLIC, PROTECTED :: ExBrate =  0._xp     ! ExB background shearing rate (radially constant shear flow)
  INTEGER,  PUBLIC, PROTECTED ::   ikxZF =  0         ! Background zonal mode wavenumber (acts in the nonlinear term)
  REAL(xp), PUBLIC, PROTECTED ::  ZFrate =  0._xp     ! Shearing rate of the background zonal mode
  LOGICAL,  PUBLIC, PROTECTED :: ZF_ONLY =  .false.   ! Cancels the nonlinear term excepts the background ZF contribution
  ! Auxiliary variable
  LOGICAL,  PUBLIC, PROTECTED ::      EM =  .true.    ! Electromagnetic effects flag
  LOGICAL,  PUBLIC, PROTECTED ::  MHD_PD =  .true.    ! MHD pressure drift
  ! Removes Landau damping in temperature and higher equation (Ivanov 2022)
  LOGICAL,  PUBLIC, PROTECTED :: RM_LD_T_EQ = .false.
  ! Flag to force the reality condition symmetry for the kx at ky=0
  LOGICAL,  PUBLIC, PROTECTED :: FORCE_SYMMETRY = .false.
  ! Add or remove the ExB nonlinear correction (Mcmillan 2019)
  LOGICAL,  PUBLIC, PROTECTED :: ExB_NL_CORRECTION = .true.
  CHARACTER(len=16), &
  PUBLIC, PROTECTED           :: KN_MODEL  =  'std'   ! Kernel model
  INTEGER,  PUBLIC, PROTECTED :: ORDER     = 1        ! order for Taylor expansion
  INTEGER,  PUBLIC, PROTECTED :: ORDER_NUM = 2        ! numerator order for Pade approx
  INTEGER,  PUBLIC, PROTECTED :: ORDER_DEN = 4        ! denominator order for Pade approx

  ! Module's routines
  PUBLIC :: model_readinputs, model_outputinputs

CONTAINS

  SUBROUTINE model_readinputs
    !    Read the input parameters
    USE basic,          ONLY: lu_in, speak
    USE parallel,       ONLY: num_procs_p
    USE prec_const,     ONLY: xp
    USE grid,           ONLY: jmax, Nz, SG ! read before the model namelist
    IMPLICIT NONE

    NAMELIST /MODEL/     LINEARITY, RM_LD_T_EQ, FORCE_SYMMETRY, MHD_PD, &
                         Na, ADIAB_E, ADIAB_I, q_i, tau_i, &
                         mu_x, mu_y, N_HD, N_HDz, HDz_h, CONS_DZ, mu_z, mu_p, mu_j, HYP_V, &
                         nu, k_gB, k_cB, k_mB, k_tB, k_ldB, &
                         beta, BPAR, PARNL, rho_star, PARNL_ELEC_ONLY, &
                         ExBrate, ExB_NL_CORRECTION,&
                         ikxZF, ZFrate, ZF_ONLY, KN_MODEL, ORDER, ORDER_NUM, ORDER_DEN

    READ(lu_in,model)

    IF (ADIAB_E .AND. ADIAB_I) &
      ERROR STOP '>> ERROR << cannot have both adiab e and adiab i models'

    IF((HYP_V .EQ. 'dvpar4') .AND. (num_procs_p .GT. 1)) &
      ERROR STOP '>> ERROR << dvpar4 velocity dissipation is not compatible with current p parallelization'

    IF(Na .EQ. 1) THEN
      IF((.NOT. ADIAB_E) .AND. (.NOT. ADIAB_I)) ERROR STOP "With one species, ADIAB_E or ADIAB_I must be set to .true. STOP"
      IF(ADIAB_E) THEN
        CALL speak('Adiabatic electron model -> beta = 0',1)
        beta = 0._xp
        EM   = .false.
      ENDIF
      IF(ADIAB_I) CALL speak('Adiabatic ion model',1)
    ENDIF

    IF(beta .GT. 0) THEN
      CALL speak('Electromagnetic effects are included',1)
      EM = .TRUE.
    ELSE
      EM = .FALSE.
    ENDIF

    ! delta B_par is a correction to an electromagnetic run: without beta it
    ! has no source, so it is silently a no-op rather than an error.
    IF(BPAR .AND. (.NOT. EM)) THEN
      CALL speak('BPAR requires beta > 0 -> parallel magnetic fluctuations are off',1)
      BPAR = .FALSE.
    ENDIF
    IF(BPAR) THEN
      CALL speak('Parallel magnetic fluctuations (delta B_par) are included',1)
      ! The adiabatic electron path closes Poisson with the flux surface average
      ! of phi (inv_poisson_op_fsa) and does not know about the phi-B_par coupling.
      IF(ADIAB_E) &
        ERROR STOP '>> ERROR << BPAR is not compatible with the adiabatic electron model'
      ! The gkeyll kernels come with a Pade polarization that is not
      ! 1 - sum_j K_j^2, so the coupled Poisson/pressure balance operator
      ! could not be built consistently with them.
      IF(KN_MODEL(1:6) .EQ. 'gkeyll') &
        ERROR STOP '>> ERROR << BPAR is not compatible with the gkeyll kernel models'
      ! Even in the long wavelength limit the mu delta B_par term is
      ! x = L_0 - L_1, so the first Laguerre moment must be evolved.
      IF(jmax .LT. 1) &
        ERROR STOP '>> ERROR << BPAR requires jmax >= 1'
      IF((KN_MODEL .EQ. 'taylor') .OR. (KN_MODEL .EQ. 'pade')) &
        CALL speak('NOTE: BPAR uses K_j - K_{j-1} of the '//TRIM(KN_MODEL)//' kernels',1)
      ! The delta B_par parallel force lives in the Landau damping of the j > 0
      ! moments, which RM_LD_T_EQ removes.
      IF(RM_LD_T_EQ) &
        CALL speak('WARNING: RM_LD_T_EQ removes most of the delta B_par parallel force',0)
    ENDIF

    ! Free energy conserving parallel streaming derivative (processing_mod)
    IF(CONS_DZ) THEN
      IF(SG) &
        ERROR STOP '>> ERROR << CONS_DZ is not implemented on the staggered z grid, set SG = .false.'
      CALL speak('Parallel streaming derivative in its free energy conserving form (CONS_DZ)',1)
    ENDIF

    ! Parallel nonlinearity. Like BPAR without beta, it is silently a no-op
    ! where it has nothing to act on (linear run, no parallel direction).
    SELECT CASE(TRIM(PARNL))
    CASE('none')
    CASE('phi','full')
      IF(TRIM(LINEARITY) .NE. 'nonlinear') THEN
        CALL speak('PARNL requires LINEARITY = nonlinear -> parallel nonlinearity is off',1)
        PARNL = 'none'
      ELSEIF(Nz .LE. 4) THEN ! the z gradients are only built for Nz > 4 (compute_gradients_z)
        CALL speak('PARNL requires Nz > 4 -> parallel nonlinearity is off',1)
        PARNL = 'none'
      ELSE
        IF(rho_star .LE. 0._xp) &
          ERROR STOP '>> ERROR << PARNL requires rho_star > 0 (rho_s/L_ref)'
        ! The term couples N^p to N^{p-1}, which sit on opposite grids when
        ! the z grid is staggered: that version is not written.
        IF(SG) &
          ERROR STOP '>> ERROR << PARNL is not implemented on the staggered z grid, set SG = .false.'
        ! The psi part has no source without beta
        IF((TRIM(PARNL) .EQ. 'full') .AND. (.NOT. EM)) THEN
          CALL speak('PARNL = full requires beta > 0 -> only the phi part is kept',1)
          PARNL = 'phi'
        ENDIF
        CALL speak('Parallel nonlinearity is included ('//TRIM(PARNL)//')',1)
      ENDIF
    CASE DEFAULT
      ERROR STOP '>> ERROR << PARNL not recognized (none, phi, full)'
    END SELECT

    IF(abs(ExBrate) .LT. epsilon(ExBrate))&
      ExB_NL_CORRECTION = .false.

    ! The background zonal mode is injected at the kx index pair (ikxZF+1,
    ! total_nkx-ikxZF+1), which is out of the kx grid for ikxZF < 1 (and carries
    ! no amplitude there either, since the drive scales with ikxZF)
    IF((abs(ZFrate) .GT. epsilon(ZFrate)) .AND. (ikxZF .LT. 1)) &
      ERROR STOP '>> ERROR << a non zero ZFrate requires ikxZF >= 1'

  END SUBROUTINE model_readinputs

  SUBROUTINE model_outputinputs(fid)
    ! Write the input parameters to the results_xx.h5 file
    USE futils, ONLY: attach, creatd
    IMPLICIT NONE
    INTEGER, INTENT(in) :: fid
    CHARACTER(len=256)  :: str
    WRITE(str,'(a)') '/data/input/model'
    CALL creatd(fid, 0,(/0/),TRIM(str),'Model Input')
    CALL attach(fid, TRIM(str), "LINEARITY", LINEARITY)
    CALL attach(fid, TRIM(str),"RM_LD_T_EQ",RM_LD_T_EQ)
    CALL attach(fid, TRIM(str),      "mu_x",    mu_x)
    CALL attach(fid, TRIM(str),      "mu_y",    mu_y)
    CALL attach(fid, TRIM(str),      "N_HD",    N_HD)
    CALL attach(fid, TRIM(str),      "mu_z",    mu_z)
    CALL attach(fid, TRIM(str),     "HDz_h",   HDz_h)
    CALL attach(fid, TRIM(str),   "CONS_DZ", CONS_DZ)
    CALL attach(fid, TRIM(str),      "mu_p",    mu_p)
    CALL attach(fid, TRIM(str),      "mu_j",    mu_j)
    CALL attach(fid, TRIM(str),     "HYP_V",   HYP_V)
    CALL attach(fid, TRIM(str),        "Na",      Na)
    CALL attach(fid, TRIM(str),        "nu",      nu)
    CALL attach(fid, TRIM(str),      "k_gB",    k_gB)
    CALL attach(fid, TRIM(str),      "k_cB",    k_cB)
    CALL attach(fid, TRIM(str),    "MHD_PD",  MHD_PD)
    CALL attach(fid, TRIM(str),      "beta",    beta)
    CALL attach(fid, TRIM(str),      "BPAR",    BPAR)
    CALL attach(fid, TRIM(str),     "PARNL",   PARNL)
    CALL attach(fid, TRIM(str),  "rho_star",rho_star)
    CALL attach(fid, TRIM(str),"PARNL_ELEC_ONLY",PARNL_ELEC_ONLY)
    CALL attach(fid, TRIM(str),   "ExBrate", ExBrate)
    CALL attach(fid, TRIM(str),     "ikxZF",   ikxZF)
    CALL attach(fid, TRIM(str),    "ZFrate",  ZFrate)
    CALL attach(fid, TRIM(str),   "ADIAB_E", ADIAB_E)
    CALL attach(fid, TRIM(str),   "ADIAB_I", ADIAB_I)
    CALL attach(fid, TRIM(str),     "tau_i",   tau_i)
    CALL attach(fid, TRIM(str),"kern model",KN_MODEL)
    CALL attach(fid, TRIM(str), "order den",ORDER_DEN)
    CALL attach(fid, TRIM(str), "order num",ORDER_NUM)
    CALL attach(fid, TRIM(str),     "order",   ORDER)
  END SUBROUTINE model_outputinputs

END MODULE model
