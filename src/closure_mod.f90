module closure
! Contains the routines to define closures
USE prec_const, ONLY: xp, imagu, PI
use, intrinsic :: iso_c_binding
IMPLICIT NONE
INCLUDE 'fftw3.f03'
! Input
CHARACTER(len=32),  PUBLIC, PROTECTED :: hierarchy_closure = 'truncation'! closure for the moment hierarchy
INTEGER,            PUBLIC, PROTECTED :: dmax              = -1          ! max evolved degree moment
CHARACTER(len=32),  PUBLIC, PROTECTED :: nonlinear_closure = 'truncation'! nonlinear truncation method
INTEGER,            PUBLIC, PROTECTED :: nmax              = 0           ! upperbound of the nonlinear sum over n
! Landau-fluid closure (hierarchy_closure = 'landau_fluid') inputs, see the
! header of set_landau_fluid_closure
INTEGER,            PUBLIC, PROTECTED :: lf_qpar   = 3       ! terms in the parallel (Hermite, p+1) closure
INTEGER,            PUBLIC, PROTECTED :: lf_qdrift = 2       ! terms in the curvature (Hermite, p+2) closure
INTEGER,            PUBLIC, PROTECTED :: lf_qperp  = 2       ! terms in the grad-B (Laguerre, j+1) closure
LOGICAL,            PUBLIC, PROTECTED :: lf_par    = .TRUE.  ! switch of the parallel closure
LOGICAL,            PUBLIC, PROTECTED :: lf_drift  = .TRUE.  ! switch of the curvature closure
LOGICAL,            PUBLIC, PROTECTED :: lf_perp   = .FALSE. ! switch of the grad-B closure (off: over-damps the tokamak ITG at J <= 4, see doc)
LOGICAL,            PUBLIC, PROTECTED :: lf_mirror = .FALSE. ! use the parallel-closure ghost in the mirror terms (else truncation there)
LOGICAL,            PUBLIC, PROTECTED :: lf_zonal  = .FALSE. ! apply the grad-B closure to the ky = 0 row too (else truncation there)
!  Attributes
LOGICAL,DIMENSION(:,:), ALLOCATABLE, PUBLIC, PROTECTED :: evolve_mom     ! array that sets if a moment has to be evolved or not
INTEGER,DIMENSION(:),   ALLOCATABLE, PUBLIC, PROTECTED :: nmaxarray      ! upperbound of the nonlinear sum over n (depend on j)
INTEGER,DIMENSION(:,:), ALLOCATABLE, PUBLIC, PROTECTED :: smaxarray      ! upperbound of the nonlinear sum over s (depend on n and j)
! Landau-fluid closure coefficients, for k_par > 0 (lf_cpar) and omega_d > 0
! (lf_cdrift, lf_cperp); the other signs follow by symmetry (see the fits)
COMPLEX(xp), DIMENSION(:), ALLOCATABLE, PUBLIC, PROTECTED :: lf_cpar, lf_cdrift, lf_cperp
! curvature closure of the ladder of parity P-1: N_{P+1,j} as it enters the
! curvature term of the p = P-1 equation (the ghost N_{P+1} itself carries the
! parallel closure, for the streaming and, optionally, mirror terms)
COMPLEX(xp), DIMENSION(:), ALLOCATABLE, PUBLIC, PROTECTED :: lf_cdrift1
INTEGER,                                PUBLIC, PROTECTED :: lf_qdrift1 = 0
COMPLEX(xp), DIMENSION(:,:,:,:,:), ALLOCATABLE, PUBLIC, PROTECTED :: lf_gdrift ! (ia,ij,iky,ikx,iz) interior indices
LOGICAL,     PUBLIC, PROTECTED :: lf_drift1_active = .FALSE. ! lf_gdrift replaces the P+1 ghost in the curvature term
LOGICAL,     PUBLIC, PROTECTED :: lf_mirror_trunc  = .FALSE. ! the mirror terms of the p = P row see N_{P+1} = 0
! Landau-fluid closure work: ballooning chains of connected kx modes, per ky
INTEGER,     DIMENSION(:),   ALLOCATABLE :: lf_nchain   ! number of chains (local_nky)
INTEGER,     DIMENSION(:,:), ALLOCATABLE :: lf_order    ! ikx in chain order (local_nky,total_nkx)
INTEGER,     DIMENSION(:,:), ALLOCATABLE :: lf_cstart   ! first position of chain ic (local_nky,total_nkx+1)
LOGICAL,     DIMENSION(:,:), ALLOCATABLE :: lf_closed   ! the chain closes on itself (local_nky,total_nkx)
TYPE(C_PTR), DIMENSION(:),   ALLOCATABLE :: lf_planf, lf_planb ! FFTW plans per chain length
LOGICAL,     DIMENSION(:),   ALLOCATABLE :: lf_planned
COMPLEX(xp), DIMENSION(:),   ALLOCATABLE :: lf_wk_in, lf_wk_out ! FFTW work arrays
COMPLEX(xp), DIMENSION(:,:), ALLOCATABLE :: lf_hilb, lf_src ! (total_nkx,local_nz) sign(k_par) transform of a moment
INTEGER, PUBLIC, PROTECTED :: lf_ipg1 = -1, lf_ipg2 = -1, lf_ijg1 = -1 ! local indices of the P+1, P+2 and J+1 ghosts
LOGICAL :: lf_holds_pmax = .FALSE.
! The fits are done in double precision whatever the build precision
INTEGER, PARAMETER :: fp = KIND(1.0d0)
REAL(fp), PARAMETER :: PI_fp = 3.141592653589793238462643383279502884197_fp
REAL(fp), DIMENSION(:,:), ALLOCATABLE :: lfc_A ! weighted design matrix
REAL(fp), DIMENSION(:),   ALLOCATABLE :: lfc_b
INTEGER :: lfc_rows = 0
! Cached quadrature of the Fourier-Laplace representation of Hermite responses.
INTEGER :: lf_quad_p = -1
REAL(fp), ALLOCATABLE :: lf_quad_t(:), lf_quad_basis(:,:), lf_quad_t2(:), lf_quad_basis2(:,:)

PUBLIC :: closure_readinputs, set_closure_model, apply_closure_model, apply_landau_fluid_closure
PUBLIC :: lf_fit_parallel, lf_fit_drift_hermite, lf_fit_drift_laguerre, &
          lf_hermite_stream_moments, lf_hermite_drift_moments, lf_laguerre_drift_moments, &
          lf_faddeeva_w, lf_expint_e1, lf_expint_ei

CONTAINS

! Restore the operator-specific ghost after temporary matrix-free trial states.
SUBROUTINE lf_restore_drift_ghost(saved)
  COMPLEX(xp), INTENT(IN) :: saved(:,:,:,:,:)
  lf_gdrift = saved
END SUBROUTINE lf_restore_drift_ghost

SUBROUTINE closure_readinputs
  USE basic, ONLY: lu_in
  IMPLICIT NONE
  NAMELIST /CLOSURE/ hierarchy_closure, dmax, nonlinear_closure, nmax, &
                     lf_qpar, lf_qdrift, lf_qperp, lf_par, lf_drift, lf_perp, lf_mirror, lf_zonal
  READ(lu_in,closure)
END SUBROUTINE

SUBROUTINE set_closure_model
  USE basic, ONLY: speak
  USE grid,  ONLY: local_np, ngp, local_nj, ngj, parray, jarray,&
                   pmax, jmax, ngj_o2
  USE CLA,   ONLY: set_monomial_trunc_coeff
  IMPLICIT NONE
  INTEGER :: ip,ij,in
  ! adapt the dmax if it is set <0
  IF(dmax .LT. 0) &
    dmax = MIN(pmax,2*jmax+1)
  ! set the evolve mom array
  ALLOCATE(evolve_mom(local_np+ngp,local_nj+ngj))
  evolve_mom = .FALSE.
  SELECT CASE(hierarchy_closure)
  CASE('truncation','landau_fluid')
    DO ip = 1,local_np+ngp
      DO ij = 1, local_nj+ngj
        evolve_mom(ip,ij) = ((parray(ip).GE.0) .AND. (jarray(ij).GE.0)) &
                      .AND. (parray(ip).LE.pmax) .AND. (jarray(ij).LE.jmax)
      ENDDO
    ENDDO
  CASE('monomial')
    DO ip = 1,local_np+ngp
      DO ij = 1, local_nj+ngj
        evolve_mom(ip,ij) = ((parray(ip).GE.0) .AND. (jarray(ij).GE.0)) &
                      .AND. (parray(ip).LE.pmax) .AND. (jarray(ij).LE.jmax)
      ENDDO
    ENDDO
  CASE('max_degree')
    IF (dmax .GT. (pmax+2*jmax)) &
      ERROR STOP "dmax is higher than the maximal moments degree available"
    DO ip = 1,local_np+ngp
      DO ij = 1, local_nj+ngj
        evolve_mom(ip,ij) = ((parray(ip).GE.0) .AND. (jarray(ij).GE.0)) &
                      .AND. (parray(ip)+2*jarray(ij) .LE. dmax)
      ENDDO
    ENDDO
  CASE('hot_electrons')
    !! Evolve moments only up to the maximal degree MIN(pmax,2*jmax+1)
    dmax = MIN(pmax,2*jmax+1)
    DO ip = 1,local_np+ngp
      DO ij = 1, local_nj+ngj
        evolve_mom(ip,ij) = ((parray(ip).GE.0) .AND. (jarray(ij).GE.0)) &
                    .AND. (parray(ip)+2*jarray(ij) .LE. dmax)
      ENDDO
    ENDDO
    !! Change the linear matrix coefficients to remove coupling
    ! in the higher order GM equations
    CALL asymptotic_tau_closure
  CASE DEFAULT
    ERROR STOP "closure scheme not recognized (avail: truncation,max_degree,monomial,hot_electrons,landau_fluid)"
  END SELECT

  ! If monomial truncation, setup the coefficients required
  SELECT CASE(hierarchy_closure)
  CASE('monomial')
    CALL set_monomial_trunc_coeff(pmax,jmax)
  CASE('landau_fluid')
    CALL set_landau_fluid_closure
  END SELECT

  ! Set the nonlinear closure scheme, i.e. the bounds of the two Laguerre sums of
  ! the ExB (and flutter) nonlinear term computed in compute_nonlinear,
  !   S_apj = sum_{n=0}^{nmax(j)} { K_n phi , sum_{s=0}^{smax(n,j)} d_njs N_aps }.
  ! The dealiased Poisson bracket conserves the Laguerre free energy sum_j |N_apj|^2
  ! only if every retained coupling (n,j,s) comes with its mirror (n,s,j), i.e. if
  ! the set of retained triplets is symmetric in (j,s) (d_njs is). Otherwise the
  ! unpaired couplings pump energy into N_apj, which is catastrophic for moments
  ! that phi does not see (ions at k_perp rho_i >> 1 in multiscale runs).
  !  truncation (nmax >= 0), full_sum : n <= nmax,  s <= min(n+j, J)   conserving
  !  anti_laguerre_aliasing           : n <= J-j,   s <= min(n+j, J)   NOT conserving
  !      (only products L_n L_j whose Laguerre expansion stays within the retained
  !       range are used, but the coupling (n,j,s>j) then has no mirror)
  !  anti_laguerre_aliasing_sym       : n <= J-j,   s <= min(n+j, J-n) conserving
  !      (the largest symmetric subset of the former: n + max(j,s) <= J)
  ALLOCATE(nmaxarray(local_nj))
  ALLOCATE(smaxarray(jmax+1,local_nj))
  ! default bound of the s sum: every retained moment the product L_n L_j projects on
  DO ij = 1,local_nj
    DO in = 1,jmax+1
      smaxarray(in,ij) = MIN(jarray(ij+ngj_o2) + (in-1), jmax)
    ENDDO
  ENDDO
  SELECT CASE(nonlinear_closure)
  CASE('truncation','monomial')
    IF(nmax .LT. 0) THEN
      CALL speak("Set nonlinear truncation to anti Laguerre aliasing (not free-energy conserving, see anti_laguerre_aliasing_sym or full_sum)",2)
      DO ij = 1,local_nj
        nmaxarray(ij) = jmax - jarray(ij+ngj_o2)
      ENDDO
    ELSE
      DO ij = 1,local_nj
        nmaxarray(ij) = MIN(nmax,jmax)
      ENDDO
    ENDIF
  CASE('anti_laguerre_aliasing')
    DO ij = 1,local_nj
      nmaxarray(ij) = jmax - jarray(ij+ngj_o2)
    ENDDO
  CASE('anti_laguerre_aliasing_sym')
    DO ij = 1,local_nj
      nmaxarray(ij) = jmax - jarray(ij+ngj_o2)
      ! s <= J - n as well, so that (n,j,s) is retained iff (n,s,j) is
      DO in = 1,jmax+1
        smaxarray(in,ij) = MIN(smaxarray(in,ij), jmax - (in-1))
      ENDDO
    ENDDO
  CASE('full_sum')
    nmaxarray(:) = jmax
  CASE DEFAULT
    ERROR STOP "nonlinear closure scheme not recognized (avail: truncation,anti_laguerre_aliasing,anti_laguerre_aliasing_sym,full_sum)"
  END SELECT
END SUBROUTINE set_closure_model

! Closure based on an ordering of tau. We remove all O(tau) terms in the last moment equation
SUBROUTINE asymptotic_tau_closure
  USE array, ONLY:  xnapj, &
                    ynapp1j, ynapm1j, ynapp1jm1, ynapm1jm1,&
                    zNapm1j, zNapm1jp1, zNapm1jm1,&
                    xnapj, xnapjp1, xnapjm1,&
                    xnapp1j, xnapm1j, xnapp2j, xnapm2j
  USE grid,  ONLY:  parray, jarray, &
                    local_na, local_np, local_nj, ngj_o2, ngp_o2
  USE prec_const, ONLY: xp
  IMPLICIT NONE
  INTEGER     :: ia,ip,ij,p_int, j_int ! polynom. dagrees
  REAL(xp)    :: p_xp, j_xp
  !! these large loops are not efficient but it is done only once
  !! and it's easier to read.
  DO ia = 1,local_na
    DO ip = 1,local_np
      p_int= parray(ip+ngp_o2)   ! Hermite degree
      p_xp = REAL(p_int,xp) ! REAL of Hermite degree
      DO ij = 1,local_nj
        j_int= jarray(ij+ngj_o2)   ! Laguerre degree
        j_xp = REAL(j_int,xp) ! REAL of Laguerre degree
        !! We se to zero all effects related to tau
        !! in the two highest degree GMs
        IF((parray(ip)+2*jarray(ij) .GE. (dmax-1))) THEN
            ! these cancel out the magn. curvature and perp. gradient coeff.
            xnapj(ia,ip,ij)= 0._xp
            xnapp2j(ia,ip) = 0._xp
            xnapm2j(ia,ip) = 0._xp
            xnapjp1(ia,ij) = 0._xp
            xnapjm1(ia,ij) = 0._xp
        ENDIF
        !! We se to zero all effects related to sqrt(tau)
        !! in the highest degree GMs
        IF((parray(ip)+2*jarray(ij) .GE. (dmax))) THEN
          ! Mirror force terms
          ynapp1j(ia,ip,ij)   = 0._xp
          ynapm1j(ia,ip,ij)   = 0._xp
          ynapp1jm1(ia,ip,ij) = 0._xp
          ynapm1jm1(ia,ip,ij) = 0._xp
          ! Trapping terms
          zNapm1j(ia,ip,ij)   = 0._xp
          zNapm1jp1(ia,ip,ij) = 0._xp
          zNapm1jm1(ia,ip,ij) = 0._xp
          ! Landau damping
          xnapp1j(ia,ip)      = 0._xp
          xnapm1j(ia,ip)      = 0._xp
        ENDIF
      ENDDO
    ENDDO
  ENDDO
END SUBROUTINE asymptotic_tau_closure

! Positive Oob indices are approximated with a model
SUBROUTINE apply_closure_model
  USE prec_const, ONLY: xp
  USE grid,       ONLY: local_nj,ngj,local_np,ngp,local_na,deltap,ngj_o2,ngp_o2
  USE fields,     ONLY: moments
  USE time_integration, ONLY: moment_tlevel
  USE CLA, ONLY: c_Pp1, c_Pp2, c_Jp1
  USE parallel, ONLY: num_procs_p
  IMPLICIT NONE
  INTEGER ::ij,ip,ia, ipi, iji, ipmax, ijmax, iq, ik, iqi, iki
  ! Set to zero all non evolving moments
  DO ij = 1, local_nj+ngj
    DO ip = 1,local_np+ngp
      DO ia = 1,local_na
        IF(.NOT. evolve_mom(ip,ij))&
          moments(ia,ip,ij,:,:,:,moment_tlevel) = 0._xp
      ENDDO
    ENDDO
  ENDDO
  SELECT CASE (hierarchy_closure)
    CASE('truncation','max_degree','hot_electrons','landau_fluid')
      ! do nothing (the Landau-fluid ghosts are filled by apply_landau_fluid_closure,
      ! once the fields of the new state are known)
    CASE('monomial')
      IF(num_procs_p .GT. 1) ERROR STOP "STOP: monomial closure is not parallelized in p"
      !
      ipmax = local_np+ngp_o2
      ijmax = local_nj+ngj_o2
      DO ia = 1,local_na
        IF(deltap .EQ. 1) THEN ! We solve for every Hermite
          !! P+1 truncation : NaP+1,j = sum_{q=0}^P c^{P+1}_q Nqj
          DO ij = 1, local_nj
            iji = ij + ngj_o2
            moments(ia,ipmax+1,iji,:,:,:,moment_tlevel) = 0._xp
            DO iq = 1, local_np
              iqi = iq + ngp_o2
              moments(ia,ipmax+1,iji,:,:,:,moment_tlevel) = moments(ia,ipmax+1,iji,:,:,:,moment_tlevel) &
                + c_Pp1(iq) * moments(ia,iqi,iji,:,:,:,moment_tlevel)
            ENDDO
          ENDDO
          !! P+2 truncation : NaP+2,j = sum_{q=0}^P c^{P+2}_q Nqj
          DO ij = 1, local_nj
            iji = ij + ngj_o2
            moments(ia,ipmax+2,iji,:,:,:,moment_tlevel) = 0._xp
            DO iq = 1, local_np
              iqi = iq + ngp_o2
              moments(ia,ipmax+2,iji,:,:,:,moment_tlevel) = moments(ia,ipmax+2,iji,:,:,:,moment_tlevel) &
                + c_Pp2(iq) * moments(ia,iqi,iji,:,:,:,moment_tlevel)
            ENDDO
          ENDDO
        ELSE
          !! P+2 truncation only : NaP+2,j = sum_{q=0}^P c^{P+2}_q Nqj
          DO ij = 1, local_nj
            iji = ij + ngj_o2
            moments(ia,ipmax+1,iji,:,:,:,moment_tlevel) = 0._xp
            DO iq = 1, local_np
              iqi = iq + ngp_o2
              moments(ia,ipmax+1,iji,:,:,:,moment_tlevel) = moments(ia,ipmax+1,iji,:,:,:,moment_tlevel) &
                + c_Pp2(2*(iq-1)+1) * moments(ia,iqi,iji,:,:,:,moment_tlevel)
            ENDDO
          ENDDO
        ENDIF
        !! J+1 truncation : Nap,J+1 = sum_{k=0}^J c^{J+1}_k Npk
        DO ip = 1, local_np
          ipi = ip + ngp_o2
          moments(ia,ipi,ijmax+1,:,:,:,moment_tlevel) = 0._xp
          DO ik = 1, local_nj
            iki = ik + ngj_o2
            moments(ia,iki,ijmax+1,:,:,:,moment_tlevel) = moments(ia,iki,ijmax+1,:,:,:,moment_tlevel) &
              + c_Jp1(ik) * moments(ia,ipi,iki,:,:,:,moment_tlevel)
          ENDDO
        ENDDO
      ENDDO
    CASE DEFAULT
      ERROR STOP "closure scheme not recognized"
  END SELECT
END SUBROUTINE apply_closure_model


SUBROUTINE closure_outputinputs(fid)
  ! Write the input parameters to the results_xx.h5 file
  USE futils, ONLY: attach, creatd
  IMPLICIT NONE
  INTEGER, INTENT(in) :: fid
  CHARACTER(len=256)  :: str
  WRITE(str,'(a)') '/data/input/closure'
  CALL creatd(fid, 0,(/0/),TRIM(str),'Closure Input')
  CALL attach(fid, TRIM(str),"hierarchy_closure",hierarchy_closure)
  CALL attach(fid, TRIM(str),             "dmax",dmax)
  CALL attach(fid, TRIM(str),"nonlinear_closure",nonlinear_closure)
  CALL attach(fid, TRIM(str),             "nmax",nmax)
  CALL attach(fid, TRIM(str),          "lf_qpar",lf_qpar)
  CALL attach(fid, TRIM(str),        "lf_qdrift",lf_qdrift)
  CALL attach(fid, TRIM(str),         "lf_qperp",lf_qperp)
  CALL attach(fid, TRIM(str),           "lf_par",lf_par)
  CALL attach(fid, TRIM(str),         "lf_drift",lf_drift)
  CALL attach(fid, TRIM(str),          "lf_perp",lf_perp)
  CALL attach(fid, TRIM(str),        "lf_mirror",lf_mirror)
  CALL attach(fid, TRIM(str),         "lf_zonal",lf_zonal)
END SUBROUTINE closure_outputinputs

!==============================================================================!
!   Landau-fluid closure of the Hermite-Laguerre hierarchy
!
! The linear gyro-moment hierarchy phase mixes along three one dimensional
! ladders (GYACOMO normalisation, exp(-i w t) modes, w_d = (tau/q)(C_kxky - beta P ky)):
!
!   parallel streaming  (Hermite, step 1) :
!       zeta N_p = sqrt(p+1) N_{p+1} + sqrt(p) N_{p-1},                 zeta = w/(k_par v_t)
!   curvature drift, 2 s_par^2 part (Hermite, step 2) :
!       zeta N_p = sqrt((p+1)(p+2)) N_{p+2} + (2p+1) N_p + sqrt(p(p-1)) N_{p-2},  zeta = w/w_d
!   grad-B drift, mu part (Laguerre, step 1) :
!       zeta N_j = (2j+1) N_j - (j+1) N_{j+1} - j N_{j-1},               zeta = w/w_d
!
! Closure by truncation reflects the phase mixing wave at the last retained
! moment (recurrence, undamped poles on the real axis, no Landau or toroidal
! damping). Here the first non evolved moment of each ladder is instead set
! to the linear combination of the last q retained ones,
!
!   N_{P+1,j} = sum_{m<q} c^par_m   N_{P-m,j}     c^par_m = i sgn(k_par) a_m (m even), b_m (m odd)
!   N_{P+2,j} = sum_{m<q} c^drift_m N_{P-2m,j}    c^drift(w_d<0) = conj(c^drift(w_d>0))
!   N_{p,J+1} = sum_{m<q} c^perp_m  N_{p,J-m}     c^perp (w_d<0) = conj(c^perp (w_d>0))
!
! whose coefficients are fitted (weighted least squares on the real zeta axis,
! i.e. on the response function) to the exact causal solution of the infinite
! ladder, the Hermite/Laguerre moments of F_M/(zeta - v) with Im zeta -> 0+.
! This uses the Hammett-Perkins/Smith closure form, with real-axis least
! squares instead of Smith's asymptotic matching, on the three ladders separately (the toroidal ones in the spirit of Beer &
! Hammett 1996). The structure in sgn(k_par) and sgn(w_d) follows from the
! v_par -> -v_par symmetry of the streaming ladder and from the reality of the
! drift ladders. sgn(k_par) is the Hilbert transform along the ballooning
! chains of connected kx modes (so the parallel closure needs num_procs_z = 1),
! sgn(w_d) is local in (kx,ky,z).
!
! Each fitted isolated ladder is checked for spectral stability at startup.
! Multi-term closures need not dissipate quadratic free energy for every state
! and coupled stability is not guaranteed. The low-moment balance equations
! are unchanged for P >= 4 and J >= 2; this is not free-energy conservation.
!
! The drift closures model secular phase mixing at a given w_d. On the zonal
! row (ky = 0) w_d ~ kx sin(z) averages out along the orbit and the grad-B
! (Laguerre) closure, which reaches the density row and its potential, makes
! the zonal flow/GAM problem unstable (Rosenbluth-Hinton test, (P,J) = (16,8))
! while the curvature (Hermite) closure is harmless there and improves the
! residual. The ky = 0 row therefore keeps the truncation closure of the
! Laguerre ladder unless lf_zonal is set; the parallel and curvature closures
! are applied there as well.
!==============================================================================!
SUBROUTINE set_landau_fluid_closure
  USE basic,    ONLY: speak
  USE grid,     ONLY: local_np, ngp_o2, ngp, local_nj, ngj_o2, parray, jarray, pmax, jmax, &
                      deltap, total_nz, local_nz, total_nkx, local_nky, local_nkx, SG, local_na
  USE parallel, ONLY: num_procs_z, num_procs_p, rank_p
  USE model,    ONLY: k_cB, k_gB
  USE geometry, ONLY: ikx_zBC_L, ikx_zBC_R
  IMPLICIT NONE
  INTEGER :: ip, ij, iky, ikx, il, ir, head, cur, pos, nch, nsteps, m
  LOGICAL, DIMENSION(:), ALLOCATABLE :: visited
  CHARACTER(len=256) :: msg
  IF (SG) ERROR STOP "landau_fluid closure: not available with the staggered grid (SG = .t.)"
  IF (local_nkx .NE. total_nkx) ERROR STOP "landau_fluid closure: kx must not be distributed"
  ! The moments the closures act on
  lf_holds_pmax = (rank_p .EQ. num_procs_p-1)
  lf_ipg1 = -1; lf_ipg2 = -1; lf_ijg1 = -1
  DO ip = local_np+ngp_o2+1, local_np+ngp
    IF (parray(ip) .EQ. pmax+1) lf_ipg1 = ip
    IF (parray(ip) .EQ. pmax+2) lf_ipg2 = ip
  ENDDO
  DO ij = 1, SIZE(jarray)
    IF (jarray(ij) .EQ. jmax+1) lf_ijg1 = ij
  ENDDO
  ! Parallel closure: needs the P+1 moment (deltap = 1) and a parallel direction
  IF (lf_par .AND. ((deltap .NE. 1) .OR. (total_nz .LE. 4))) THEN
    CALL speak('landau_fluid: no parallel dynamics, the parallel closure is off',1)
    lf_par = .FALSE.
  ENDIF
  IF (lf_par .AND. (num_procs_z .GT. 1)) &
    ERROR STOP "landau_fluid closure: the parallel closure needs num_procs_z = 1 (Hilbert transform along z)"
  IF (lf_drift .AND. (k_cB .EQ. 0._xp)) lf_drift = .FALSE.
  IF (lf_perp  .AND. ((k_gB .EQ. 0._xp) .OR. (jmax .LT. 1))) lf_perp = .FALSE.
  ! Number of terms: a closure cannot use more moments than the ladder holds,
  ! and must find them on the rank that applies it
  ! (the parallel closure never reaches p = 0, whose field part would enter)
  lf_qpar   = MAX(1, MIN(lf_qpar,   pmax))
  lf_qdrift = MAX(1, MIN(lf_qdrift, pmax/2+1))
  lf_qperp  = MAX(1, MIN(lf_qperp,  jmax+1))
  lf_qdrift1 = MAX(1, MIN(lf_qdrift, (pmax-1)/2+1))
  ! The P+1 ghost carries the parallel closure, which must not enter the curvature
  ! term of the p = P-1 row: that term gets the curvature closure of its own ladder
  ! (lf_gdrift), or zero when the curvature closure is off
  lf_drift1_active = (lf_par .OR. lf_drift) .AND. (deltap .EQ. 1) .AND. (pmax .GE. 1)
  lf_mirror_trunc  = lf_par .AND. (.NOT. lf_mirror)
  IF (lf_holds_pmax) THEN
    IF (lf_par   .AND. (local_np .LT. lf_qpar)) &
      ERROR STOP "landau_fluid closure: the last p rank holds fewer moments than lf_qpar"
    IF (lf_drift .AND. (local_np .LT. (2*(lf_qdrift-1))/deltap+1)) &
      ERROR STOP "landau_fluid closure: the last p rank holds fewer moments than the curvature closure needs"
  ENDIF
  ! Fit the coefficients
  IF (lf_par) THEN
    ALLOCATE(lf_cpar(lf_qpar))
    CALL lf_fit_parallel(pmax, lf_qpar, lf_cpar)
    msg = 'landau_fluid: parallel closure N_{P+1} = sum_m c_m N_{P-m}, c (k_par>0) ='
    DO m = 1,lf_qpar
      msg = TRIM(msg)//' ('//TRIM(str_r(REAL(lf_cpar(m))))//','//TRIM(str_r(AIMAG(lf_cpar(m))))//')'
    ENDDO
    CALL speak(TRIM(msg),1)
  ENDIF
  IF (lf_drift1_active) THEN
    ALLOCATE(lf_gdrift(local_na,local_nj,local_nky,local_nkx,local_nz))
    lf_gdrift = 0._xp
  ENDIF
  IF (lf_drift1_active .AND. lf_drift) THEN
    ALLOCATE(lf_cdrift1(lf_qdrift1))
    CALL lf_fit_drift_hermite(pmax-1, lf_qdrift1, lf_cdrift1)
    msg = 'landau_fluid: curvature closure of the p = P-1 row N_{P+1} = sum_m c_m N_{P-1-2m}, c (w_d>0) ='
    DO m = 1,lf_qdrift1
      msg = TRIM(msg)//' ('//TRIM(str_r(REAL(lf_cdrift1(m))))//','//TRIM(str_r(AIMAG(lf_cdrift1(m))))//')'
    ENDDO
    CALL speak(TRIM(msg),1)
  ENDIF
  IF (lf_drift) THEN
    ALLOCATE(lf_cdrift(lf_qdrift))
    CALL lf_fit_drift_hermite(pmax, lf_qdrift, lf_cdrift)
    msg = 'landau_fluid: curvature closure N_{P+2} = sum_m c_m N_{P-2m}, c (w_d>0) ='
    DO m = 1,lf_qdrift
      msg = TRIM(msg)//' ('//TRIM(str_r(REAL(lf_cdrift(m))))//','//TRIM(str_r(AIMAG(lf_cdrift(m))))//')'
    ENDDO
    CALL speak(TRIM(msg),1)
  ENDIF
  IF (lf_perp) THEN
    ALLOCATE(lf_cperp(lf_qperp))
    CALL lf_fit_drift_laguerre(jmax, lf_qperp, lf_cperp)
    msg = 'landau_fluid: grad-B closure N_{J+1} = sum_m c_m N_{J-m}, c (w_d>0) ='
    DO m = 1,lf_qperp
      msg = TRIM(msg)//' ('//TRIM(str_r(REAL(lf_cperp(m))))//','//TRIM(str_r(AIMAG(lf_cperp(m))))//')'
    ENDDO
    CALL speak(TRIM(msg),1)
  ENDIF
  ! Ballooning chains for the Hilbert transform: follow the parallel boundary
  ! map from the left end (or around the cycle) of every connected set of kx
  IF (lf_par) THEN
    ALLOCATE(lf_nchain(local_nky), lf_order(local_nky,total_nkx), &
             lf_cstart(local_nky,total_nkx+1), lf_closed(local_nky,total_nkx))
    ALLOCATE(visited(total_nkx))
    DO iky = 1,local_nky
      visited = .FALSE.; nch = 0; pos = 0
      DO ikx = 1,total_nkx
        IF (visited(ikx)) CYCLE
        ! walk left to the head of the chain
        head = ikx; nsteps = 0
        DO
          il = ikx_zBC_L(iky,head)
          IF ((il .EQ. -99) .OR. (il .EQ. ikx)) EXIT
          head = il; nsteps = nsteps + 1
          IF (nsteps .GT. total_nkx) ERROR STOP "landau_fluid closure: inconsistent parallel boundary map (left)"
        ENDDO
        ! walk right from the head collecting the members
        nch = nch + 1
        lf_cstart(iky,nch) = pos + 1
        lf_closed(iky,nch) = .FALSE.
        cur = head
        DO
          pos = pos + 1
          lf_order(iky,pos) = cur
          visited(cur) = .TRUE.
          ir = ikx_zBC_R(iky,cur)
          IF (ir .EQ. -99) EXIT
          IF (ir .EQ. head) THEN
            lf_closed(iky,nch) = .TRUE.
            EXIT
          ENDIF
          IF (visited(ir)) ERROR STOP "landau_fluid closure: inconsistent parallel boundary map (right)"
          cur = ir
        ENDDO
      ENDDO
      lf_nchain(iky) = nch
      lf_cstart(iky,nch+1) = pos + 1
      IF (pos .NE. total_nkx) ERROR STOP "landau_fluid closure: chains do not cover the kx grid"
    ENDDO
    DEALLOCATE(visited)
    ALLOCATE(lf_planf(total_nkx), lf_planb(total_nkx), lf_planned(total_nkx))
    lf_planned = .FALSE.
    ALLOCATE(lf_wk_in(total_nkx*local_nz), lf_wk_out(total_nkx*local_nz))
    ALLOCATE(lf_hilb(total_nkx,local_nz), lf_src(total_nkx,local_nz))
  ENDIF
CONTAINS
  FUNCTION str_r(x) RESULT(s)
    REAL(xp), INTENT(IN) :: x
    CHARACTER(len=16) :: s
    WRITE(s,'(F9.5)') x
    s = ADJUSTL(s)
  END FUNCTION str_r
END SUBROUTINE set_landau_fluid_closure

!------------------------------------------------------------------------------
! Fill the ghost moments N_{P+1,j}, N_{P+2,j} and N_{p,J+1} with the closure.
! Called once the fields of the state are known (the closures act on the non
! adiabatic moments n_pj = N_pj + field terms, so the ghost N is the closed n
! minus the field term the RHS adds back). The z ghosts of the new values are
! not set here: call update_ghosts_moments afterwards.
!------------------------------------------------------------------------------
SUBROUTINE apply_landau_fluid_closure
  USE grid,       ONLY: local_na, local_np, local_nj, local_nky, local_nkx, local_nz, &
                        ngp_o2, ngj_o2, ngz_o2, deltap, parray, jarray, kyarray, ieven, iodd
  USE fields,     ONLY: moments, phi, psi, dBpar
  USE array,      ONLY: nadiab_moments, kernel, kernel_dB
  USE processing, ONLY: compute_nadiab_moments
  USE species,    ONLY: tau, q, Ptot, q_tau, q_o_sqrt_tau_sigma
  USE model,      ONLY: beta, BPAR, k_cB, k_gB
  USE geometry,   ONLY: Ckxky
  USE time_integration, ONLY: moment_tlevel
  IMPLICIT NONE
  INTEGER :: ia, ip, ij, iky, ikx, iz, izi, ipmax, ijmax, m, ipsrc, p_int
  REAL(xp)    :: wd, sg
  COMPLEX(xp) :: cm, acc, fieldpart
  IF (hierarchy_closure .NE. 'landau_fluid') RETURN
  ipmax = local_np + ngp_o2
  ijmax = local_nj + ngj_o2
  ! non adiabatic moments of the current state (interior entries are what we use)
  CALL compute_nadiab_moments
  !---------------------------------------------------- parallel: N_{P+1,j}
  IF (lf_par .AND. lf_holds_pmax) THEN
    DO ia = 1,local_na
      DO ij = 1+ngj_o2, ijmax
        DO iky = 1,local_nky
          DO iz = 1,local_nz
            DO ikx = 1,local_nkx
              moments(ia,lf_ipg1,ij,iky,ikx,iz+ngz_o2,moment_tlevel) = 0._xp
            ENDDO
          ENDDO
          DO m = 0,lf_qpar-1
            ipsrc = ipmax - m
            cm    = lf_cpar(m+1)
            IF (MOD(m,2) .EQ. 0) THEN ! c_m sgn(k_par) n_{P-m}
              DO iz = 1,local_nz
                DO ikx = 1,local_nkx
                  lf_src(ikx,iz) = nadiab_moments(ia,ipsrc,ij,iky,ikx,iz+ngz_o2)
                ENDDO
              ENDDO
              CALL lf_sign_kpar(iky, lf_src, lf_hilb)
              DO iz = 1,local_nz
                DO ikx = 1,local_nkx
                  moments(ia,lf_ipg1,ij,iky,ikx,iz+ngz_o2,moment_tlevel) = &
                  moments(ia,lf_ipg1,ij,iky,ikx,iz+ngz_o2,moment_tlevel) + cm*lf_hilb(ikx,iz)
                ENDDO
              ENDDO
            ELSE                      ! c_m n_{P-m}
              DO iz = 1,local_nz
                DO ikx = 1,local_nkx
                  moments(ia,lf_ipg1,ij,iky,ikx,iz+ngz_o2,moment_tlevel) = &
                  moments(ia,lf_ipg1,ij,iky,ikx,iz+ngz_o2,moment_tlevel) &
                  + cm*nadiab_moments(ia,ipsrc,ij,iky,ikx,iz+ngz_o2)
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF
  !---------------------------------------------------- curvature: N_{P+2,j}
  IF (lf_drift .AND. lf_holds_pmax) THEN
    DO ia = 1,local_na
      DO ij = 1+ngj_o2, ijmax
        DO iky = 1,local_nky
          DO ikx = 1,local_nkx
            DO iz = 1,local_nz
              izi = iz + ngz_o2
              wd  = tau(ia)/q(ia)*k_cB*(Ckxky(iky,ikx,izi,ieven) - beta*Ptot*kyarray(iky))
              sg  = SIGN(1._xp, wd)
              acc = 0._xp
              DO m = 0,lf_qdrift-1
                ipsrc = ipmax - 2*m/deltap
                IF (sg .GT. 0._xp) THEN
                  cm = lf_cdrift(m+1)
                ELSE
                  cm = CONJG(lf_cdrift(m+1))
                ENDIF
                acc = acc + cm*nadiab_moments(ia,ipsrc,ij,iky,ikx,izi)
              ENDDO
              moments(ia,lf_ipg2,ij,iky,ikx,izi,moment_tlevel) = acc
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF
  !---------------------------------------------------- curvature of the p = P-1 row: N_{P+1,j}
  IF (lf_drift1_active .AND. lf_drift .AND. lf_holds_pmax) THEN
    DO ia = 1,local_na
      DO ij = 1,local_nj
        DO iky = 1,local_nky
          DO ikx = 1,local_nkx
            DO iz = 1,local_nz
              izi = iz + ngz_o2
              wd  = tau(ia)/q(ia)*k_cB*(Ckxky(iky,ikx,izi,ieven) - beta*Ptot*kyarray(iky))
              sg  = SIGN(1._xp, wd)
              acc = 0._xp
              DO m = 0,lf_qdrift1-1
                ipsrc = ipmax - 1 - 2*m
                IF (sg .GT. 0._xp) THEN
                  cm = lf_cdrift1(m+1)
                ELSE
                  cm = CONJG(lf_cdrift1(m+1))
                ENDIF
                acc = acc + cm*nadiab_moments(ia,ipsrc,ij+ngj_o2,iky,ikx,izi)
              ENDDO
              lf_gdrift(ia,ij,iky,ikx,iz) = acc
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF
  !---------------------------------------------------- grad-B: N_{p,J+1}
  IF (lf_perp) THEN
    DO ia = 1,local_na
      DO ip = 1+ngp_o2, ipmax
        p_int = parray(ip)
        DO iky = 1,local_nky
          IF ((.NOT. lf_zonal) .AND. (kyarray(iky) .EQ. 0._xp)) CYCLE
          DO ikx = 1,local_nkx
            DO iz = 1,local_nz
              izi = iz + ngz_o2
              wd  = tau(ia)/q(ia)*k_gB*(Ckxky(iky,ikx,izi,ieven) - beta*Ptot*kyarray(iky))
              sg  = SIGN(1._xp, wd)
              acc = 0._xp
              DO m = 0,lf_qperp-1
                IF (sg .GT. 0._xp) THEN
                  cm = lf_cperp(m+1)
                ELSE
                  cm = CONJG(lf_cperp(m+1))
                ENDIF
                acc = acc + cm*nadiab_moments(ia,ip,ijmax-m,iky,ikx,izi)
              ENDDO
              ! the field part the RHS adds to the ghost (compute_nadiab_moments)
              fieldpart = 0._xp
              IF (p_int .EQ. 0) THEN
                fieldpart = q_tau(ia)*kernel(ia,lf_ijg1,iky,ikx,izi,ieven)*phi(iky,ikx,izi)
                IF (BPAR) fieldpart = fieldpart + kernel_dB(ia,lf_ijg1,iky,ikx,izi,ieven)*dBpar(iky,ikx,izi)
              ELSEIF ((p_int .EQ. 1) .AND. (beta .GT. 0._xp)) THEN
                fieldpart = -q_o_sqrt_tau_sigma(ia)*kernel(ia,lf_ijg1,iky,ikx,izi,iodd)*psi(iky,ikx,izi)
              ENDIF
              moments(ia,ip,lf_ijg1,iky,ikx,izi,moment_tlevel) = acc - fieldpart
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDIF
END SUBROUTINE apply_landau_fluid_closure

!------------------------------------------------------------------------------
! out = sgn(k_par) in, along the ballooning chains of ky row iky: the modes of
! a chain are laid end to end (with the twist-and-shift phases), Fourier
! transformed along the extended z, multiplied by the sign of the wavenumber
! and transformed back. A chain that closes on itself with a total phase
! exp(i theta) is handled as a Bloch function (wavenumbers shifted by theta/L).
!------------------------------------------------------------------------------
SUBROUTINE lf_sign_kpar(iky, fin, fout)
  USE grid,     ONLY: local_nz, total_nkx
  USE geometry, ONLY: pb_phase_R
  IMPLICIT NONE
  INTEGER,     INTENT(IN)  :: iky
  COMPLEX(xp), DIMENSION(total_nkx,local_nz), INTENT(IN)  :: fin
  COMPLEX(xp), DIMENSION(total_nkx,local_nz), INTENT(OUT) :: fout
  INTEGER     :: ic, l, L_, N_, ikx, iz, n, nshift, pos0
  COMPLEX(xp) :: ph, phtot
  REAL(xp)    :: theta, kshift, kn
  DO ic = 1,lf_nchain(iky)
    pos0 = lf_cstart(iky,ic)
    L_   = lf_cstart(iky,ic+1) - pos0
    N_   = L_*local_nz
    ! gather
    ph = 1._xp
    DO l = 1,L_
      ikx = lf_order(iky,pos0+l-1)
      DO iz = 1,local_nz
        lf_wk_in((l-1)*local_nz+iz) = ph*fin(ikx,iz)
      ENDDO
      ph = ph*pb_phase_R(iky)
    ENDDO
    phtot = 1._xp
    IF (lf_closed(iky,ic)) phtot = ph
    theta = ATAN2(AIMAG(phtot), REAL(phtot))
    IF (ABS(theta) .LT. 1.0e-12_xp) theta = 0._xp
    kshift = theta/REAL(N_,xp) ! in units of 2 pi / L_ext, i.e. of the mode spacing
    IF (theta .NE. 0._xp) THEN
      DO n = 1,N_
        lf_wk_in(n) = lf_wk_in(n)*EXP(-imagu*theta*REAL(n-1,xp)/REAL(N_,xp))
      ENDDO
    ENDIF
    CALL lf_fft(L_, N_, .TRUE.)
    ! multiply by sgn(k): modes n = 0..N-1 stand for n (n <= N/2) and n - N
    DO n = 1,N_
      nshift = n-1
      IF (nshift .GT. N_/2) nshift = nshift - N_
      kn = REAL(nshift,xp) + kshift/(2._xp*PI)*REAL(N_,xp) ! = (2 pi nshift + theta)/(2 pi) in mode units
      IF ((2*(n-1) .EQ. N_) .AND. (theta .EQ. 0._xp)) THEN
        lf_wk_in(n) = 0._xp ! Nyquist mode, sign undefined
      ELSE
        lf_wk_in(n) = SIGN(1._xp, kn)*lf_wk_out(n)
        IF (kn .EQ. 0._xp) lf_wk_in(n) = 0._xp
      ENDIF
    ENDDO
    CALL lf_fft(L_, N_, .FALSE.)
    IF (theta .NE. 0._xp) THEN
      DO n = 1,N_
        lf_wk_out(n) = lf_wk_out(n)*EXP(imagu*theta*REAL(n-1,xp)/REAL(N_,xp))
      ENDDO
    ENDIF
    ! scatter, undoing the phases and the FFT normalisation
    ph = 1._xp
    DO l = 1,L_
      ikx = lf_order(iky,pos0+l-1)
      DO iz = 1,local_nz
        fout(ikx,iz) = CONJG(ph)*lf_wk_out((l-1)*local_nz+iz)/REAL(N_,xp)
      ENDDO
      ph = ph*pb_phase_R(iky)
    ENDDO
  ENDDO
END SUBROUTINE lf_sign_kpar

! FFTW transform lf_wk_in(1:N) -> lf_wk_out(1:N) (forward: exp(-i), backward: exp(+i), unnormalised)
SUBROUTINE lf_fft(L_, N_, forward)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: L_, N_
  LOGICAL, INTENT(IN) :: forward
  IF (.NOT. lf_planned(L_)) THEN
#ifdef SINGLE_PRECISION
    CALL sfftw_plan_dft_1d(lf_planf(L_), N_, lf_wk_in, lf_wk_out, FFTW_FORWARD,  FFTW_ESTIMATE)
    CALL sfftw_plan_dft_1d(lf_planb(L_), N_, lf_wk_in, lf_wk_out, FFTW_BACKWARD, FFTW_ESTIMATE)
#else
    CALL dfftw_plan_dft_1d(lf_planf(L_), N_, lf_wk_in, lf_wk_out, FFTW_FORWARD,  FFTW_ESTIMATE)
    CALL dfftw_plan_dft_1d(lf_planb(L_), N_, lf_wk_in, lf_wk_out, FFTW_BACKWARD, FFTW_ESTIMATE)
#endif
    lf_planned(L_) = .TRUE.
  ENDIF
#ifdef SINGLE_PRECISION
  IF (forward) THEN
    CALL sfftw_execute_dft(lf_planf(L_), lf_wk_in, lf_wk_out)
  ELSE
    CALL sfftw_execute_dft(lf_planb(L_), lf_wk_in, lf_wk_out)
  ENDIF
#else
  IF (forward) THEN
    CALL dfftw_execute_dft(lf_planf(L_), lf_wk_in, lf_wk_out)
  ELSE
    CALL dfftw_execute_dft(lf_planb(L_), lf_wk_in, lf_wk_out)
  ENDIF
#endif
END SUBROUTINE lf_fft

!==============================================================================!
! Fits of the closure coefficients (double precision whatever the build)
!==============================================================================!
! Parallel streaming ladder, closure N_{P+1} = sum_{m<q} c_m N_{P-m} with
! c_m = i a_m (m even) and b_m (m odd), a and b real, fitted for k_par > 0 on
! zeta in [-6,6] with a Gaussian weight of width 2.5 (the forward recursion of
! the response is evaluated by the sourced forward recurrence).
SUBROUTINE lf_fit_parallel(P, q, c)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: P, q
  COMPLEX(xp), DIMENSION(q), INTENT(OUT) :: c
  INTEGER,  PARAMETER :: nz = 1201
  REAL(fp), PARAMETER :: zmax = 6.0_fp, zw = 2.5_fp
  COMPLEX(fp), DIMENSION(0:P+1) :: h
  REAL(fp), DIMENSION(2*nz,q) :: A
  REAL(fp), DIMENSION(2*nz) :: b
  REAL(fp), DIMENSION(q) :: x, rr, ri
  REAL(fp) :: zeta, w
  INTEGER  :: s, m, n
  A = 0._fp; b = 0._fp
  DO s = 1,nz
    zeta = -zmax + 2._fp*zmax*REAL(s-1,fp)/REAL(nz-1,fp)
    w    = EXP(-zeta**2/(2._fp*zw**2))
    CALL lf_hermite_stream_moments(zeta, P+1, h)
    DO m = 0,q-1
      IF (MOD(m,2) .EQ. 0) THEN
        rr(m+1) = -AIMAG(h(P-m)); ri(m+1) =  REAL(h(P-m))
      ELSE
        rr(m+1) =  REAL(h(P-m));  ri(m+1) = AIMAG(h(P-m))
      ENDIF
    ENDDO
    A(2*s-1,:) = SQRT(w)*rr; A(2*s,:) = SQRT(w)*ri
    b(2*s-1) = SQRT(w)*REAL(h(P+1)); b(2*s) = SQRT(w)*AIMAG(h(P+1))
  ENDDO
  CALL lf_least_squares(A, b, x)
  DO m = 0,q-1
    IF (MOD(m,2) .EQ. 0) THEN
      c(m+1) = CMPLX(0._xp, REAL(x(m+1),xp), xp)
    ELSE
      c(m+1) = CMPLX(REAL(x(m+1),xp), 0._xp, xp)
    ENDIF
  ENDDO
  CALL lf_check_spectrum('streaming', P, c)
END SUBROUTINE lf_fit_parallel

! Curvature (2 s_par^2) Hermite ladder, closure N_{P+2} = sum_{m<q} c_m N_{P-2m}
! (complex c for w_d > 0), fitted on zeta in [-4, 2(P+2)].
SUBROUTINE lf_fit_drift_hermite(P, q, c)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: P, q
  COMPLEX(xp), DIMENSION(q), INTENT(OUT) :: c
  INTEGER, PARAMETER :: nz = 1601
  COMPLEX(fp), DIMENSION(0:P+2) :: h
  COMPLEX(fp), DIMENSION(q) :: src
  REAL(fp) :: zmin, zmax, zw, zeta, w
  INTEGER  :: s, m
  zmin = -4._fp; zmax = 2._fp*REAL(P+2,fp); zw = 1.2_fp*REAL(P+2,fp)
  CALL lf_fit_complex_init(q, nz)
  DO s = 1,nz
    zeta = zmin + (zmax-zmin)*REAL(s-1,fp)/REAL(nz-1,fp) + 1.0e-3_fp
    w    = EXP(-(zeta/zw)**2/2._fp)
    CALL lf_hermite_drift_moments(zeta, P+2, MOD(P,2), h)
    DO m = 0,q-1
      src(m+1) = h(P-2*m)
    ENDDO
    CALL lf_fit_complex_add(q, w, src, h(P+2))
  ENDDO
  CALL lf_fit_complex_solve(q, c)
  CALL lf_check_spectrum('curvature', P, c)
END SUBROUTINE lf_fit_drift_hermite

! grad-B (mu) Laguerre ladder, closure N_{J+1} = sum_{m<q} c_m N_{J-m}
! (complex c for w_d > 0), fitted on zeta in [-4, min(20, 2.5(J+1)+2)].
SUBROUTINE lf_fit_drift_laguerre(J, q, c)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: J, q
  COMPLEX(xp), DIMENSION(q), INTENT(OUT) :: c
  INTEGER, PARAMETER :: nz = 1601
  COMPLEX(fp), DIMENSION(0:J+1) :: h
  COMPLEX(fp), DIMENSION(q) :: src
  REAL(fp) :: zmin, zmax, zw, zeta, w
  INTEGER  :: s, m
  zmin = -4._fp; zmax = MIN(20._fp, 2.5_fp*REAL(J+1,fp)+2._fp); zw = 0.6_fp*zmax
  CALL lf_fit_complex_init(q, nz)
  DO s = 1,nz
    zeta = zmin + (zmax-zmin)*REAL(s-1,fp)/REAL(nz-1,fp) + 1.0e-3_fp
    w    = EXP(-(zeta/zw)**2/2._fp)
    CALL lf_laguerre_drift_moments(zeta, J+1, h)
    DO m = 0,q-1
      src(m+1) = h(J-m)
    ENDDO
    CALL lf_fit_complex_add(q, w, src, h(J+1))
  ENDDO
  CALL lf_fit_complex_solve(q, c)
  CALL lf_check_spectrum('grad-B', J, c)
END SUBROUTINE lf_fit_drift_laguerre

! Weighted least squares, retaining the design matrix instead of squaring its
! condition number in normal equations. DGELSY uses rank-revealing pivoted QR.
SUBROUTINE lf_fit_complex_init(q, nsamples)
  INTEGER, INTENT(IN) :: q, nsamples
  IF (ALLOCATED(lfc_A)) DEALLOCATE(lfc_A, lfc_b)
  ALLOCATE(lfc_A(2*nsamples,2*q), lfc_b(2*nsamples))
  lfc_rows = 0
END SUBROUTINE lf_fit_complex_init
SUBROUTINE lf_fit_complex_add(q, w, src, tgt)
  INTEGER, INTENT(IN) :: q
  REAL(fp), INTENT(IN) :: w
  COMPLEX(fp), INTENT(IN) :: src(q), tgt
  INTEGER :: r
  r = lfc_rows + 1
  lfc_A(r,1:q) = SQRT(w)*REAL(src); lfc_A(r,q+1:2*q) = -SQRT(w)*AIMAG(src)
  lfc_A(r+1,1:q) = SQRT(w)*AIMAG(src); lfc_A(r+1,q+1:2*q) = SQRT(w)*REAL(src)
  lfc_b(r) = SQRT(w)*REAL(tgt); lfc_b(r+1) = SQRT(w)*AIMAG(tgt)
  lfc_rows = r + 1
END SUBROUTINE lf_fit_complex_add
SUBROUTINE lf_fit_complex_solve(q, c)
  INTEGER, INTENT(IN) :: q
  COMPLEX(xp), INTENT(OUT) :: c(q)
  REAL(fp) :: x(2*q)
  CALL lf_least_squares(lfc_A, lfc_b, x)
  c = CMPLX(x(1:q), x(q+1:2*q), KIND=xp)
  DEALLOCATE(lfc_A, lfc_b)
END SUBROUTINE lf_fit_complex_solve

SUBROUTINE lf_least_squares(A, b, x)
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  REAL(fp), INTENT(IN) :: A(:,:), b(:)
  REAL(fp), INTENT(OUT) :: x(:)
  REAL(fp), ALLOCATABLE :: acopy(:,:), rhs(:,:), work(:)
  REAL(fp) :: query(1), rcond
  INTEGER :: nr, nc, rank, info, lwork
  INTEGER, ALLOCATABLE :: jpvt(:)
  nr = SIZE(A,1); nc = SIZE(A,2)
  ALLOCATE(acopy(nr,nc), rhs(MAX(nr,nc),1), jpvt(nc))
  acopy = A; rhs = 0._fp; rhs(1:nr,1) = b; jpvt = 0
  rcond = 100._fp*EPSILON(1._fp)
  CALL DGELSY(nr,nc,1,acopy,nr,rhs,MAX(nr,nc),jpvt,rcond,rank,query,-1,info)
  IF (info .NE. 0) ERROR STOP 'landau_fluid: least-squares workspace query failed'
  lwork = MAX(1,INT(query(1))); ALLOCATE(work(lwork))
  CALL DGELSY(nr,nc,1,acopy,nr,rhs,MAX(nr,nc),jpvt,rcond,rank,work,lwork,info)
  IF ((info .NE. 0) .OR. (rank .NE. nc)) ERROR STOP 'landau_fluid: rank-deficient coefficient fit'
  x = rhs(1:nc,1)
  IF (.NOT. ALL(ieee_is_finite(x))) ERROR STOP 'landau_fluid: non-finite closure coefficients'
END SUBROUTINE lf_least_squares

! Check only the isolated, field-free ladder with a positive frequency scale.
! This is a spectral check, not a proof of dissipativity or coupled stability.
FUNCTION lf_ladder_growth(kind, cutoff, c) RESULT(growth)
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  CHARACTER(len=*), INTENT(IN) :: kind
  INTEGER, INTENT(IN) :: cutoff
  COMPLEX(xp), INTENT(IN) :: c(:)
  REAL(fp) :: growth, off, top
  COMPLEX(fp), ALLOCATABLE :: H(:,:), eig(:), work(:)
  REAL(fp), ALLOCATABLE :: rwork(:)
  COMPLEX(fp) :: dummy(1,1)
  INTEGER :: n, i, p, m, info
  n = cutoff+1
  IF (kind .EQ. 'curvature') n = cutoff/2+1
  ALLOCATE(H(n,n), eig(n), work(4*n), rwork(2*n)); H = 0._fp
  DO i = 1,n
    SELECT CASE(kind)
    CASE('streaming')
      off = SQRT(REAL(i,fp)); top = SQRT(REAL(cutoff+1,fp))
    CASE('curvature')
      p = MOD(cutoff,2)+2*(i-1)
      H(i,i) = REAL(2*p+1,fp)
      off = SQRT(REAL(p+1,fp)*REAL(p+2,fp))
      top = SQRT(REAL(cutoff+1,fp)*REAL(cutoff+2,fp))
    CASE('grad-B')
      H(i,i) = REAL(2*i-1,fp)
      off = -REAL(i,fp); top = -REAL(cutoff+1,fp)
    CASE DEFAULT
      ERROR STOP 'landau_fluid: unknown ladder in spectral check'
    END SELECT
    IF (i .LT. n) THEN
      H(i,i+1) = off; H(i+1,i) = off
    ENDIF
  ENDDO
  DO m = 1,SIZE(c)
    H(n,n-m+1) = H(n,n-m+1) + top*CMPLX(c(m),KIND=fp)
  ENDDO
  CALL ZGEEV('N','N',n,H,n,eig,dummy,1,dummy,1,work,SIZE(work),rwork,info)
  IF (info .NE. 0) ERROR STOP 'landau_fluid: isolated-ladder eigensolve failed'
  IF (.NOT. ALL(ieee_is_finite(REAL(eig))) .OR. .NOT. ALL(ieee_is_finite(AIMAG(eig)))) &
    ERROR STOP 'landau_fluid: non-finite isolated-ladder eigenvalue'
  growth = MAXVAL(AIMAG(eig))
END FUNCTION lf_ladder_growth
SUBROUTINE lf_check_spectrum(kind, cutoff, c)
  CHARACTER(len=*), INTENT(IN) :: kind
  INTEGER, INTENT(IN) :: cutoff
  COMPLEX(xp), INTENT(IN) :: c(:)
  REAL(fp) :: growth
  growth = lf_ladder_growth(kind, cutoff, c)
  IF (growth .GT. 1.e-10_fp*REAL(cutoff+1,fp)) THEN
    WRITE(*,*) 'landau_fluid: unstable isolated ',kind,' ladder, cutoff=',cutoff,', max Im omega=',growth
    ERROR STOP 'landau_fluid: change closure order or fitting parameters'
  ENDIF
END SUBROUTINE lf_check_spectrum

!==============================================================================!
! Exact causal moments of the three ladders (Im zeta -> 0+)
!==============================================================================!
! h_p(zeta) = (2 pi)^-1/2 int he_p(v) exp(-v^2/2)/(v - zeta) dv, he_p orthonormal
! probabilists' Hermite, i.e. the response of the streaming ladder to a source
! at p = 0: zeta h_p = sqrt(p+1) h_{p+1} + sqrt(p) h_{p-1} - delta_p0
SUBROUTINE lf_hermite_stream_moments(zeta, pmax_, h)
  IMPLICIT NONE
  REAL(fp), INTENT(IN) :: zeta
  INTEGER,  INTENT(IN) :: pmax_
  COMPLEX(fp), DIMENSION(0:pmax_), INTENT(OUT) :: h
  INTEGER :: p
  h(0) = lf_zfun(CMPLX(zeta/SQRT(2._fp),0._fp,fp))/SQRT(2._fp)
  IF (pmax_ .GE. 1) h(1) = zeta*h(0) + 1._fp
  DO p = 1,pmax_-1
    h(p+1) = (zeta*h(p) - SQRT(REAL(p,fp))*h(p-1))/SQRT(REAL(p+1,fp))
  ENDDO
END SUBROUTINE lf_hermite_stream_moments

! m_p(zeta) = pi^-1/2 int H_p(s) exp(-s^2)/(zeta - 2 s^2) ds (parity 0: even p,
! source at p = 0; parity 1: odd p, source H_1 at p = 1), H_p normalised physicists'
SUBROUTINE lf_hermite_drift_moments(zeta, pmax_, parity, m)
  IMPLICIT NONE
  REAL(fp), INTENT(IN) :: zeta
  INTEGER,  INTENT(IN) :: pmax_, parity
  COMPLEX(fp), DIMENSION(0:pmax_), INTENT(OUT) :: m
  COMPLEX(fp) :: a, h, h2, factor
  COMPLEX(fp), ALLOCATABLE :: phase(:), phase2(:)
  REAL(fp) :: err, scale
  INTEGER :: p
  IF (zeta .EQ. 0._fp) ERROR STOP 'landau_fluid: curvature response is singular at zeta=0'
  IF (pmax_ .NE. lf_quad_p) CALL lf_prepare_hermite_quadrature(pmax_)
  a = SQRT(CMPLX(zeta,0._fp,fp))
  phase = EXP(CMPLX(0._fp,1._fp,fp)*a*lf_quad_t)
  phase2 = EXP(CMPLX(0._fp,1._fp,fp)*a*lf_quad_t2)
  m = 0._fp; err = 0._fp; scale = 1._fp
  DO p = parity,pmax_,2
    ! h_p(a) = i (-i)^p / sqrt(p!) int_0^inf t^p exp(-t^2/2+i a t) dt.
    ! Partial fractions give m_p=-h_p(sqrt(zeta))/sqrt(zeta) for the
    ! even ladder and -h_p(sqrt(zeta)) for the H_1-driven odd ladder.
    factor = -CMPLX(0._fp,1._fp,fp)*CMPLX(0._fp,-1._fp,fp)**MOD(p,4)
    IF (parity .EQ. 0) factor = factor/a
    h = factor*SUM(lf_quad_basis(p,:)*phase)
    h2 = factor*SUM(lf_quad_basis2(p,:)*phase2)
    m(p) = h2
    err = MAX(err,ABS(h-h2)); scale = MAX(scale,ABS(h2))
  ENDDO
  IF (err .GT. 5.e-12_fp*scale) ERROR STOP 'landau_fluid: Hermite response quadrature did not converge'
END SUBROUTINE lf_hermite_drift_moments

! The Gaussian envelope peaks at sqrt(p); twelve additional units bound its
! tail well below double precision. Compare n- and 2n-point Gauss-Legendre
! quadrature on every call. Cache the real basis once per requested cutoff.
SUBROUTINE lf_prepare_hermite_quadrature(pmax_)
  INTEGER, INTENT(IN) :: pmax_
  INTEGER :: n
  IF (ALLOCATED(lf_quad_t)) DEALLOCATE(lf_quad_t,lf_quad_basis,lf_quad_t2,lf_quad_basis2)
  n = MAX(128,2*(pmax_+1))
  ALLOCATE(lf_quad_t(n),lf_quad_basis(0:pmax_,n),lf_quad_t2(2*n),lf_quad_basis2(0:pmax_,2*n))
  CALL lf_hermite_quadrature_rule(pmax_,lf_quad_t,lf_quad_basis)
  CALL lf_hermite_quadrature_rule(pmax_,lf_quad_t2,lf_quad_basis2)
  lf_quad_p = pmax_
END SUBROUTINE lf_prepare_hermite_quadrature
SUBROUTINE lf_hermite_quadrature_rule(pmax_,t,basis)
  INTEGER, INTENT(IN) :: pmax_
  REAL(fp), INTENT(OUT) :: t(:), basis(0:,:)
  REAL(fp) :: x, dx, pn, pm, tmp, deriv, weight, bound
  INTEGER :: n, i, k, p, it, side, idx
  n = SIZE(t); bound = SQRT(REAL(pmax_,fp))+12._fp
  DO i = 1,(n+1)/2
    x = COS(PI_fp*(REAL(i,fp)-0.25_fp)/(REAL(n,fp)+0.5_fp))
    DO it = 1,50
      pn = 1._fp; pm = 0._fp
      DO k = 1,n
        tmp = pm; pm = pn
        pn = ((2._fp*k-1._fp)*x*pm-(k-1._fp)*tmp)/REAL(k,fp)
      ENDDO
      deriv = REAL(n,fp)*(x*pn-pm)/(x*x-1._fp)
      dx = pn/deriv; x = x-dx
      IF (ABS(dx) .LT. 4._fp*EPSILON(x)) EXIT
    ENDDO
    IF (it .GT. 50) ERROR STOP 'landau_fluid: quadrature node failed to converge'
    weight = bound/((1._fp-x*x)*deriv*deriv)
    DO side = 1,2
      idx = i
      IF (side .EQ. 2) idx = n+1-i
      t(idx) = bound*(1._fp+REAL(2*side-3,fp)*x)/2._fp
      DO p = 0,pmax_
        basis(p,idx) = weight*EXP(REAL(p,fp)*LOG(t(idx))-t(idx)**2/2._fp-LOG_GAMMA(REAL(p+1,fp))/2._fp)
      ENDDO
    ENDDO
  ENDDO
END SUBROUTINE lf_hermite_quadrature_rule

! l_j(zeta) = int_0^inf L_j(w) exp(-w)/(zeta - w) dw
SUBROUTINE lf_laguerre_drift_moments(zeta, jmax_, l)
  IMPLICIT NONE
  REAL(fp), INTENT(IN) :: zeta
  INTEGER,  INTENT(IN) :: jmax_
  COMPLEX(fp), DIMENSION(0:jmax_), INTENT(OUT) :: l
  INTEGER :: j
  IF (zeta .GT. 0._fp) THEN
    l(0) = CMPLX(EXP(-zeta)*lf_expint_ei(zeta), -PI_fp*EXP(-zeta), fp)
  ELSE
    l(0) = CMPLX(-EXP(-zeta)*lf_expint_e1(-zeta), 0._fp, fp)
  ENDIF
  IF (jmax_ .GE. 1) l(1) = (1._fp - zeta)*l(0) + 1._fp
  DO j = 1,jmax_-1
    l(j+1) = ((REAL(2*j+1,fp) - zeta)*l(j) - REAL(j,fp)*l(j-1))/REAL(j+1,fp)
  ENDDO
END SUBROUTINE lf_laguerre_drift_moments

!==============================================================================!
! Special functions
!==============================================================================!
! Plasma dispersion function Z(z) = i sqrt(pi) w(z), Im z >= 0
FUNCTION lf_zfun(z) RESULT(zf)
  IMPLICIT NONE
  COMPLEX(fp), INTENT(IN) :: z
  COMPLEX(fp) :: zf
  zf = CMPLX(0._fp, SQRT(PI_fp), fp)*lf_faddeeva_w(z)
END FUNCTION lf_zfun

! Faddeeva function w(z) = exp(-z^2) erfc(-i z) for Im z >= 0, Weideman (1994)
! rational expansion with N = 40 terms (relative accuracy ~1e-15)
FUNCTION lf_faddeeva_w(z) RESULT(w)
  IMPLICIT NONE
  COMPLEX(fp), INTENT(IN) :: z
  COMPLEX(fp) :: w, zz, p, d
  REAL(fp), PARAMETER :: L = 5.3182958969449885_fp
  REAL(fp), PARAMETER, DIMENSION(40) :: a = (/ &
    -1.77821042773763456e-15_fp, +1.24421637324239186e-15_fp, &
    +1.13303306465622336e-14_fp, -5.39480842931620204e-15_fp, &
    -7.07947797787137921e-14_fp, +1.36360414576904586e-14_fp, &
    +4.53073392763016865e-13_fp, +1.20095987914243225e-13_fp, &
    -2.90763797072486843e-12_fp, -2.72741829121514473e-12_fp, &
    +1.77143633095511164e-11_fp, +3.47273321210650465e-11_fp, &
    -9.05512997917412551e-11_fp, -3.56323415218184891e-10_fp, &
    +2.10859996130352556e-10_fp, +3.01778049216494529e-09_fp, &
    +3.24974651633169726e-09_fp, -1.83156168009901421e-08_fp, &
    -6.35177348939919258e-08_fp, +1.41986423590756417e-08_fp, &
    +5.91213695291109522e-07_fp, +1.48356611335467162e-06_fp, &
    -1.06601389833105463e-06_fp, -1.80074471446598832e-05_fp, &
    -5.59130926423148720e-05_fp, -3.93936314547873307e-05_fp, &
    +4.39807015986939704e-04_fp, +2.70540563307383481e-03_fp, &
    +1.00481862427834606e-02_fp, +2.92029164712418639e-02_fp, &
    +7.18236177907432272e-02_fp, +1.55042638024794843e-01_fp, &
    +2.99894379961500479e-01_fp, +5.26652898827708604e-01_fp, &
    +8.47217457659381501e-01_fp, +1.25638156757651309e+00_fp, &
    +1.72538308481797786e+00_fp, +2.20151379487831189e+00_fp, &
    +2.61605415276186060e+00_fp, +2.89962450938970528e+00_fp /)
  INTEGER :: i
  d  = L - CMPLX(0._fp,1._fp,fp)*z
  zz = (L + CMPLX(0._fp,1._fp,fp)*z)/d
  p  = a(1)
  DO i = 2,40
    p = p*zz + a(i)
  ENDDO
  w = 2._fp*p/d**2 + (1._fp/SQRT(PI_fp))/d
END FUNCTION lf_faddeeva_w

! Exponential integral E_1(x), x > 0
FUNCTION lf_expint_e1(x) RESULT(e1)
  IMPLICIT NONE
  REAL(fp), INTENT(IN) :: x
  REAL(fp) :: e1, term, s, b, c, d, h, an, del
  REAL(fp), PARAMETER :: euler = 0.57721566490153286060651209_fp
  REAL(fp), PARAMETER :: eps = 1.0e-16_fp, fpmin = 1.0e-300_fp
  INTEGER :: n
  IF (x .LE. 0._fp) ERROR STOP "lf_expint_e1: x must be > 0"
  IF (x .LE. 1._fp) THEN
    s = 0._fp; term = 1._fp
    DO n = 1,200
      term = -term*x/REAL(n,fp)
      s = s + term/REAL(n,fp)
      IF (ABS(term/REAL(n,fp)) .LT. eps*ABS(s)) EXIT
    ENDDO
    e1 = -euler - LOG(x) - s
  ELSE ! modified Lentz continued fraction
    b = x + 1._fp; c = 1._fp/fpmin; d = 1._fp/b; h = d
    DO n = 1,500
      an = -REAL(n*n,fp)
      b  = b + 2._fp
      d  = 1._fp/(an*d + b)
      c  = b + an/c
      del = c*d
      h  = h*del
      IF (ABS(del-1._fp) .LT. eps) EXIT
    ENDDO
    e1 = h*EXP(-x)
  ENDIF
END FUNCTION lf_expint_e1

! Exponential integral Ei(x), x > 0
FUNCTION lf_expint_ei(x) RESULT(ei)
  IMPLICIT NONE
  REAL(fp), INTENT(IN) :: x
  REAL(fp) :: ei, term, s, prev
  REAL(fp), PARAMETER :: euler = 0.57721566490153286060651209_fp
  REAL(fp), PARAMETER :: eps = 1.0e-16_fp
  INTEGER :: n
  IF (x .LE. 0._fp) ERROR STOP "lf_expint_ei: x must be > 0"
  IF (x .LT. 40._fp) THEN
    s = 0._fp; term = 1._fp
    DO n = 1,400
      term = term*x/REAL(n,fp)
      s = s + term/REAL(n,fp)
      IF (term/REAL(n,fp) .LT. eps*s) EXIT
    ENDDO
    ei = euler + LOG(x) + s
  ELSE ! asymptotic series
    s = 1._fp; term = 1._fp; prev = 1._fp
    DO n = 1,100
      term = term*REAL(n,fp)/x
      IF (term .GT. prev) EXIT
      s = s + term
      prev = term
      IF (term .LT. eps) EXIT
    ENDDO
    ei = EXP(x)/x*s
  ENDIF
END FUNCTION lf_expint_ei

END module closure
