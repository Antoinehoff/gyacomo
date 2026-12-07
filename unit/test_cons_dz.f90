PROGRAM test_cons_dz
  ! Exercises CONS_DZ, the form of the parallel streaming derivative that
  ! conserves free energy (processing_mod, compute_gradients_z).
  !
  ! Without gradients, collisions and hyperdiffusion the linear RHS of the non
  ! adiabatic moments n is -L n with L anti-Hermitian in the Jacobian weighted
  ! sum over z, so that for every species
  !   C = Re sum_z J sum_{kx,ky,p,j} conj(n) RHS = 0.
  ! For the parallel part this rests on a cancellation between streaming and
  ! mirror force: with w = J gradz_coeff = 1/hatB,
  !   sum_z w ( conj(n^p) dz n^{p+1} + conj(n^{p+1}) dz n^p )
  ! must be minus sum_z w dlnBdz 2 Re( conj(n^p) n^{p+1} ), the on-site term the
  ! mirror and trapping coefficients leave. A centred stencil gives this only
  ! for the parallel scales it resolves; on grid scale data the two do not
  ! cancel and the operator can grow modes although it has no drive (ky = 0
  ! modes at large kx with kinetic electrons). CONS_DZ writes
  !   dz n = sqrt(hatB) dz( n/sqrt(hatB) ) + (1/2) dlnBdz n
  ! whose first part is exactly antisymmetric and whose second part is on-site.
  !
  ! 1. C on moments that are random in z (the fields are left at zero so that
  !    n = N: L acts on n whatever it is made of, and this keeps the K_{J+1}
  !    field terms of the Laguerre edge, which have no partner, out of the sum):
  !      on   C = 0 to round off, for each species
  !      off  C is far above round off (the defect)
  ! 2. On data smooth in z the two forms are the same derivative to the order
  !    of the stencil.
  ! 3. The parallel hyperdiffusion input is untouched by the switch.
  !
  ! One deck per process, so the setting is a command line argument:
  !   on   CONS_DZ = .true.
  !   off  CONS_DZ = .false. (default)
  !
  ! Single rank, s-alpha with magnetic shear (twist and shift parallel boundary,
  ! Dirichlet at the ends of the chains), two kinetic species, electromagnetic,
  ! magnetic drifts on.
  USE prec_const, ONLY: xp
  USE basic,      ONLY: lu_in
  USE parallel,   ONLY: ppinit
  USE grid,       ONLY: total_nkx, total_nky, local_nkx, local_nky, local_na, local_np, local_nj, local_nz, &
                        ngj_o2, ngp_o2, ngz_o2, ngz, zarray, iky0, ieven, jmax, pmax, inv_deltaz
  USE fields,     ONLY: moments, phi, psi
  USE array,      ONLY: Sapj, Capj, moments_rhs, nadiab_moments, ddz_napj, ddzND_Napj
  USE model,      ONLY: CONS_DZ, EM, N_HDz
  USE geometry,   ONLY: Jacobian
  USE calculus,   ONLY: grad_z, grad_z4
  USE ghosts,     ONLY: update_ghosts_moments, update_ghosts_EM
  USE processing, ONLY: compute_nadiab_moments, compute_gradients_z, compute_interp_z
  USE moments_eq_rhs,   ONLY: compute_moments_eq_rhs
  USE time_integration, ONLY: set_updatetlevel
  USE test_harness
  IMPLICIT NONE

  INTEGER,  PARAMETER :: T_PMAX = 4, T_JMAX = 2
  INTEGER,  PARAMETER :: T_NX = 8, T_NY = 8, T_NZ = 32
  ! |C| over sum J |n| |RHS|. On: 5e-18 and 2e-18 measured (ions, electrons).
  ! Off: 2e-5 and 1e-4 on the random data below, small next to the whole RHS
  ! (the sum is over 1e5 terms of random sign and the streaming term dominates
  ! |RHS|) but thirteen orders above round off and of one sign per mode once
  ! the magnetic drift localises it along z.
  REAL(xp), PARAMETER :: CONS_ROUNDOFF = 1.0e-12_xp, DEFECT_MIN = 1.0e-7_xp
  ! smooth data (first two z harmonics, Nz = 32): the two forms differ by the
  ! fourth order error of the stencil, 1.7e-4 of the derivative measured
  REAL(xp), PARAMETER :: SMOOTH_TOL = 2.0e-3_xp

  CHARACTER(len=32) :: mode
  LOGICAL  :: want_on
  INTEGER  :: nargs, ia, ip, ij, iky, ikx, iz, izi, ipi, iji
  REAL(xp) :: cons(2), scale(2), ratio, err, ref, tol
  COMPLEX(xp), ALLOCATABLE :: f_in(:), f_out(:)

  CALL ppinit
  nargs = COMMAND_ARGUMENT_COUNT()
  IF (nargs .GE. 1) THEN
    CALL GET_COMMAND_ARGUMENT(1, mode)
  ELSE
    mode = 'on'
  ENDIF
  SELECT CASE (TRIM(mode))
  CASE ('on');  want_on = .TRUE.
  CASE ('off'); want_on = .FALSE.
  CASE DEFAULT
    WRITE(*,'(A)') 'unknown mode "'//TRIM(mode)//'"'
    CALL start_suite('conserving parallel derivative ['//TRIM(mode)//']')
    CALL check('mode is known to the test', .FALSE.)
    CALL finish_suite
    STOP
  END SELECT

  CALL start_suite('conserving parallel derivative ['//TRIM(mode)//']')
  tol = tol_of(1.0e3_xp)

  CALL write_input_deck
  CALL readinputs
  CALL auxval
  CALL set_updatetlevel(1)
  ALLOCATE(f_in(local_nz+ngz), f_out(local_nz))

  !--------------------------------------------------------------- Setup
  CALL section('the run was configured the way the test assumes')
  CALL check_int('single rank: local_nky is the total', local_nky, total_nky)
  CALL check_int('single rank: local_nkx is the total', local_nkx, total_nkx)
  CALL check_int('two kinetic species', local_na, 2)
  CALL check_int('pmax as requested', pmax, T_PMAX)
  CALL check_int('jmax as requested', jmax, T_JMAX)
  CALL check('CONS_DZ as requested', CONS_DZ .EQV. want_on)
  CALL check('electromagnetic', EM)
  CALL check_int('fourth order parallel hyperdiffusion', N_HDz, 4)

  !------------------------------------------------- 1. free energy budget
  CALL section('free energy budget of the linear operator on data random in z')
  CALL fill_random_moments
  CALL linear_rhs
  CALL budget(cons, scale)
  DO ia = 1,local_na
    ratio = ABS(cons(ia))/scale(ia)
    WRITE(*,'(A,I0,A,ES10.2)') '    species ', ia, ': |C|/sum J |n||RHS| = ', ratio
    IF (want_on) THEN
      CALL check('the budget closes to round off', ratio .LT. CONS_ROUNDOFF)
    ELSE
      CALL check('the centred stencil leaves a defect far above round off', ratio .GT. DEFECT_MIN)
    ENDIF
  ENDDO
  CALL check('the right hand side is not trivially zero', MINVAL(scale) .GT. 0._xp)

  !------------------------------------------- 2. same derivative when smooth
  CALL section('on data smooth in z it is the centred derivative to the order of the stencil')
  CALL fill_smooth_moments
  CALL compute_nadiab_moments
  CALL compute_gradients_z
  err = 0._xp; ref = 0._xp
  DO ia = 1,local_na
    DO ip = 1,local_np
      ipi = ip + ngp_o2
      DO ij = 1,local_nj
        iji = ij + ngj_o2
        DO ikx = 1,local_nkx
          f_in = nadiab_moments(ia,ipi,iji,iky0,ikx,:)
          CALL grad_z(0, local_nz, ngz, inv_deltaz, f_in, f_out)
          err = MAX(err, MAXVAL(ABS(ddz_napj(ia,ipi,iji,iky0,ikx,:) - f_out)))
          ref = MAX(ref, MAXVAL(ABS(f_out)))
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  WRITE(*,'(A,ES10.2)') '    max |ddz_napj - centred dz| / max |centred dz| = ', err/ref
  IF (want_on) THEN
    CALL check('the difference is the truncation error of the stencil', (err .LT. SMOOTH_TOL*ref) .AND. (err .GT. 0._xp))
  ELSE
    CALL check('off: ddz_napj is the centred derivative itself', err .EQ. 0._xp)
  ENDIF

  !------------------------------------------- 3. hyperdiffusion untouched
  CALL section('the parallel hyperdiffusion input does not depend on the switch')
  err = 0._xp; ref = 0._xp
  DO ia = 1,local_na
    DO ip = 1,local_np
      ipi = ip + ngp_o2
      DO ij = 1,local_nj
        iji = ij + ngj_o2
        DO ikx = 1,local_nkx
          f_in = moments(ia,ipi,iji,iky0,ikx,:,1)
          CALL grad_z4(local_nz, ngz, inv_deltaz, f_in, f_out)
          err = MAX(err, MAXVAL(ABS(ddzND_Napj(ia,ipi,iji,iky0,ikx,:) - f_out)))
          ref = MAX(ref, MAXVAL(ABS(f_out)))
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  CALL check('ddzND_Napj is grad_z4 of the moments', (err .EQ. 0._xp) .AND. (ref .GT. 0._xp))

  CALL finish_suite

CONTAINS

  !> Moments random in (kx,ky,z), fields at zero: n = N.
  SUBROUTINE fill_random_moments
    INTEGER :: nseed
    INTEGER, ALLOCATABLE :: seed(:)
    REAL(xp) :: r(2)
    CALL RANDOM_SEED(SIZE=nseed)
    ALLOCATE(seed(nseed)); seed = 20261126
    CALL RANDOM_SEED(PUT=seed)
    moments = 0._xp; phi = 0._xp; psi = 0._xp
    DO iz = 1,local_nz
      izi = iz + ngz_o2
      DO ia = 1,local_na
        DO ip = 1,local_np
          ipi = ip + ngp_o2
          DO ij = 1,local_nj
            iji = ij + ngj_o2
            DO ikx = 1,local_nkx
              DO iky = 1,local_nky
                CALL RANDOM_NUMBER(r)
                moments(ia,ipi,iji,iky,ikx,izi,1) = CMPLX(r(1)-0.5_xp, r(2)-0.5_xp, xp)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    CALL update_ghosts_moments
    CALL update_ghosts_EM
  END SUBROUTINE fill_random_moments

  !> ky = 0 (periodic in z) moments made of the first two z harmonics.
  SUBROUTINE fill_smooth_moments
    REAL(xp) :: z, a
    moments = 0._xp; phi = 0._xp; psi = 0._xp
    DO iz = 1,local_nz
      izi = iz + ngz_o2
      z = zarray(izi,ieven)
      DO ia = 1,local_na
        DO ip = 1,local_np
          ipi = ip + ngp_o2
          DO ij = 1,local_nj
            iji = ij + ngj_o2
            DO ikx = 1,local_nkx
              a = 1._xp + 0.1_xp*REAL(ip + 2*ij + 3*ikx + 5*ia, xp)
              moments(ia,ipi,iji,iky0,ikx,izi,1) = a*CMPLX(COS(z) + 0.5_xp*SIN(2._xp*z), SIN(z) - 0.3_xp*COS(2._xp*z), xp)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    CALL update_ghosts_moments
    CALL update_ghosts_EM
  END SUBROUTINE fill_smooth_moments

  !> Linear RHS of the current moments and fields, as assemble_RHS builds it.
  SUBROUTINE linear_rhs
    CALL compute_nadiab_moments
    CALL compute_gradients_z
    CALL compute_interp_z
    Sapj = 0._xp; Capj = 0._xp
    CALL compute_moments_eq_rhs
  END SUBROUTINE linear_rhs

  !> Per species: c = Re sum_z J sum conj(n) RHS and s = sum_z J sum |n| |RHS|.
  SUBROUTINE budget(c, s)
    REAL(xp), INTENT(OUT) :: c(2), s(2)
    COMPLEX(xp) :: n, r
    c = 0._xp; s = 0._xp
    DO iz = 1,local_nz
      izi = iz + ngz_o2
      DO ikx = 1,local_nkx
        DO iky = 1,local_nky
          DO ij = 1,local_nj
            iji = ij + ngj_o2
            DO ip = 1,local_np
              ipi = ip + ngp_o2
              DO ia = 1,local_na
                n = nadiab_moments(ia,ipi,iji,iky,ikx,izi)
                r = moments_rhs(ia,ip,ij,iky,ikx,iz,1)
                c(ia) = c(ia) + Jacobian(izi,ieven)*REAL(CONJG(n)*r, xp)
                s(ia) = s(ia) + Jacobian(izi,ieven)*ABS(n)*ABS(r)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  END SUBROUTINE budget

  SUBROUTINE write_input_deck
    OPEN(UNIT=lu_in, STATUS='SCRATCH', ACTION='READWRITE', FORM='FORMATTED')
    WRITE(lu_in,'(A)')       '&GRID'
    WRITE(lu_in,'(A,I0)')    '  pmax = ', T_PMAX
    WRITE(lu_in,'(A,I0)')    '  jmax = ', T_JMAX
    WRITE(lu_in,'(A,I0)')    '  Nx   = ', T_NX
    WRITE(lu_in,'(A)')       '  Lx   = 40.0'
    WRITE(lu_in,'(A,I0)')    '  Ny   = ', T_NY
    WRITE(lu_in,'(A)')       '  Ly   = 40.0'
    WRITE(lu_in,'(A,I0)')    '  Nz   = ', T_NZ
    WRITE(lu_in,'(A)')       '  SG   = .false.'
    WRITE(lu_in,'(A)')       '  Nexc = 1'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&GEOMETRY'
    WRITE(lu_in,'(A)')       "  geom  = 's-alpha'"
    WRITE(lu_in,'(A)')       '  q0    = 1.4'
    WRITE(lu_in,'(A)')       '  shear = 0.8'
    WRITE(lu_in,'(A)')       '  eps   = 0.18'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&DIAGNOSTICS'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&MODEL'
    WRITE(lu_in,'(A)')       "  LINEARITY = 'linear'"
    WRITE(lu_in,'(A)')       '  Na      = 2'
    WRITE(lu_in,'(A)')       '  ADIAB_E = .false.'
    WRITE(lu_in,'(A)')       '  beta    = 0.05'
    WRITE(lu_in,'(A)')       '  MHD_PD  = .false.'
    ! nothing that drives or dissipates
    WRITE(lu_in,'(A)')       '  nu      = 0.0'
    WRITE(lu_in,'(A)')       '  mu_x    = 0.0'
    WRITE(lu_in,'(A)')       '  mu_y    = 0.0'
    WRITE(lu_in,'(A)')       '  mu_z    = 0.0'
    WRITE(lu_in,'(A)')       '  mu_p    = 0.0'
    WRITE(lu_in,'(A)')       '  mu_j    = 0.0'
    IF (want_on) &
      WRITE(lu_in,'(A)')     '  CONS_DZ = .true.'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&CLOSURE'
    WRITE(lu_in,'(A)')       "  hierarchy_closure = 'truncation'"
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&SPECIES'
    WRITE(lu_in,'(A)')       "  name_  = 'ion'"
    WRITE(lu_in,'(A)')       '  tau_   = 1.0'
    WRITE(lu_in,'(A)')       '  sigma_ = 1.0'
    WRITE(lu_in,'(A)')       '  q_     = 1.0'
    WRITE(lu_in,'(A)')       '  k_N_   = 0.0'
    WRITE(lu_in,'(A)')       '  k_T_   = 0.0'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&SPECIES'
    WRITE(lu_in,'(A)')       "  name_  = 'elc'"
    WRITE(lu_in,'(A)')       '  tau_   = 0.8'
    WRITE(lu_in,'(A)')       '  sigma_ = 0.2'
    WRITE(lu_in,'(A)')       '  q_     = -1.0'
    WRITE(lu_in,'(A)')       '  k_N_   = 0.0'
    WRITE(lu_in,'(A)')       '  k_T_   = 0.0'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&COLLISION'
    WRITE(lu_in,'(A)')       "  collision_model = 'DG'"
    WRITE(lu_in,'(A)')       '  GK_CO           = .true.'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&INITIAL'
    WRITE(lu_in,'(A)')       "  INIT_OPT = 'phi'"
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&TIME_STEPPING'
    WRITE(lu_in,'(A)')       '  t_end        = 1.0'
    WRITE(lu_in,'(A)')       '  dt           = 0.01'
    WRITE(lu_in,'(A)')       "  time_stepper = 'RK4'"
    WRITE(lu_in,'(A)')       '/'
    REWIND(lu_in)
  END SUBROUTINE write_input_deck

END PROGRAM test_cons_dz
