PROGRAM test_parnl
  ! Exercises the parallel nonlinearity (PARNL input, nonlinear_mod): the part
  ! of the perturbed Hamiltonian q<phi - v_par psi> that is one order higher in
  ! rho* = rho_s/L_ref than the Poisson bracket,
  !   -(q/m) grad_par<phi - v_par psi> dg/dv_par   and   -(q/m) <psi> grad_par g,
  ! which adds to the RHS of N^{pj}
  !   rho* sum_{n,s} d_njs {
  !     - q/(sigma sqrt(tau)) sqrt(p) G^phi_n # N^{p-1,s}
  !     + q/sigma^2 G^psi_n # [ (p+1) N^{p,s} + sqrt(p(p-1)) N^{p-2,s} ]
  !     + q/sigma^2 (K_n psi) # D^{p,s} }
  !   G^f_n  = gradz_coeff [ dz(K_n f)  + dlnBdz (n K_n - (n+1) K_{n+1}) f ]
  !   D^{ps} = gradz_coeff [ dz N^{ps} - dlnBdz ((s+1) N^{ps} - s N^{p,s-1}) ]
  ! (# the convolution in kx, ky). compute_Sapj_parnl returns minus this.
  !
  ! 1. Maxwellian limit. The term is the nonlinear continuation of the linear
  !    parallel force of the fields: with g replaced by the Maxwellian
  !    (N^{00}(k=0) = 1/rho*) it must give back what the linear RHS does with
  !    phi and psi alone (Landau, mirror and trapping terms acting on the field
  !    part of the non adiabatic moments): phi at p = 1, psi at p = 0 and 2.
  !    This ties sign, normalization, geometry factors and parallel boundary
  !    condition to the linear operator, to round off. The one exception is
  !    the top Laguerre moment at p = 0, where the truncated gyroaverage sum
  !    leaves a known K_{J+1} term (checked as such).
  ! 2. Convolution. On random fields the routine must be the brute force
  !    k-space convolution of the formula above, written here independently
  !    (grad_z of calculus_mod, full plane sums): Hermite and Laguerre
  !    couplings, transposition, 1/NxNy and the 2/3 dealiasing.
  ! 3. Conservation. The phi part does not touch p = 0. The psi part conserves
  !    the particles of a flux tube: sum_z J S(p=0,j=0,k=0) = 0 up to the z
  !    discretization (and up to K_{J+1} N^{0J} at the Laguerre edge, removed
  !    here by leaving N^{0J} empty).
  ! 4. The Poisson bracket is untouched: Sapj minus the parallel part still
  !    conserves sum |N|^2.
  !
  ! One deck per process (readinputs runs once), so the case is a command line
  ! argument and "make check" runs the binary once per case:
  !   phi        PARNL = 'phi'
  !   full       PARNL = 'full'
  !   nobeta     PARNL = 'full' without beta: falls back to the phi part
  !   elec_only  PARNL = 'full' on the negatively charged species only
  !   none       PARNL = 'none': nothing is added
  !
  ! Single rank, s-alpha with magnetic shear (twist and shift parallel boundary)
  ! and two kinetic species.
  USE prec_const, ONLY: xp
  USE basic,      ONLY: lu_in
  USE parallel,   ONLY: ppinit
  USE grid,       ONLY: total_nkx, total_nky, local_nkx, local_nky, local_na, local_np, local_nj, local_nz, &
                        ngj_o2, ngp_o2, ngz_o2, ngz, parray, kxarray, kx_max, zarray, &
                        iky0, ikx0, ip0, ij0, ieven, jmax, pmax, AA_x, AA_y, deltakx, inv_deltaz
  USE fields,     ONLY: moments, phi, psi
  USE array,      ONLY: Sapj, Capj, dnjs, kernel, moments_rhs
  USE model,      ONLY: EM, PARNL, rho_star
  USE species,    ONLY: q, q_o_sqrt_tau_sigma, sqrt_tau_o_sigma
  USE geometry,   ONLY: gradz_coeff, dlnBdz, Jacobian
  USE calculus,   ONLY: grad_z
  USE closure,    ONLY: nmaxarray, smaxarray
  USE ghosts,     ONLY: update_ghosts_moments, update_ghosts_EM
  USE processing, ONLY: compute_nadiab_moments, compute_gradients_z, compute_interp_z
  USE moments_eq_rhs,   ONLY: compute_moments_eq_rhs
  USE time_integration, ONLY: set_updatetlevel
  USE nonlinear,  ONLY: compute_Sapj, compute_Sapj_parnl, nonlinear_init
  USE test_harness
  IMPLICIT NONE

  INTEGER,  PARAMETER :: T_PMAX = 4, T_JMAX = 2
  INTEGER,  PARAMETER :: T_NX = 16, T_NY = 16, T_NZ = 32
  REAL(xp), PARAMETER :: T_RHOSTAR = 0.01_xp
  ! sum_z J S(0,0,0) over sum_z J |S(0,0,0)|: 6e-6 to 8e-6 from the 4th order z
  ! stencil on the fields below, against 1e-2 (ions) and 0.13 (electrons) when
  ! the dlnBdz correction of the streaming product is dropped
  REAL(xp), PARAMETER :: CONS_TOL = 1.0e-4_xp

  CHARACTER(len=32) :: mode, parnl_in, parnl_want
  REAL(xp) :: beta_in, tol, err, scale, errz, edge, cons, cons_scale, inj, inj_scale, w
  LOGICAL  :: elec_only, active, with_psi, applies
  INTEGER  :: nargs, ia, ip, ij, iky, ikx, iz, izi, ipi, iji, p, k, Mx, My
  INTEGER,     ALLOCATABLE :: mx_of(:)
  COMPLEX(xp), ALLOCATABLE :: rhs_lin(:,:,:,:,:,:), Spar(:,:,:,:,:,:), E(:,:)
  REAL(xp) :: row_scale(0:T_PMAX), row_err(0:T_PMAX)
  INTEGER  :: zplanes(3)

  CALL ppinit
  nargs = COMMAND_ARGUMENT_COUNT()
  IF (nargs .GE. 1) THEN
    CALL GET_COMMAND_ARGUMENT(1, mode)
  ELSE
    mode = 'full'
  ENDIF
  beta_in = 0.05_xp; elec_only = .FALSE.
  SELECT CASE (TRIM(mode))
  CASE ('phi');       parnl_in = 'phi';  parnl_want = 'phi'
  CASE ('full');      parnl_in = 'full'; parnl_want = 'full'
  CASE ('nobeta');    parnl_in = 'full'; parnl_want = 'phi';  beta_in = 0._xp
  CASE ('elec_only'); parnl_in = 'full'; parnl_want = 'full'; elec_only = .TRUE.
  CASE ('none');      parnl_in = 'none'; parnl_want = 'none'
  CASE DEFAULT
    WRITE(*,'(A)') 'unknown mode "'//TRIM(mode)//'"'
    CALL start_suite('parallel nonlinearity ['//TRIM(mode)//']')
    CALL check('mode is known to the test', .FALSE.)
    CALL finish_suite
    STOP
  END SELECT
  active   = TRIM(parnl_want) .NE. 'none'
  with_psi = TRIM(parnl_want) .EQ. 'full'

  CALL start_suite('parallel nonlinearity ['//TRIM(mode)//']')
  tol = tol_of(1.0e5_xp)

  CALL write_input_deck
  CALL readinputs
  CALL auxval
  CALL nonlinear_init ! work arrays of the nonlinear term, allocated by control in a run
  CALL set_updatetlevel(1)

  !--------------------------------------------------------------- Setup
  CALL section('the run was configured the way the test assumes')
  CALL check_int('single rank: local_nky is the total', local_nky, total_nky)
  CALL check_int('single rank: local_nkx is the total', local_nkx, total_nkx)
  CALL check_int('two kinetic species', local_na, 2)
  CALL check_int('pmax as requested', pmax, T_PMAX)
  CALL check_int('jmax as requested', jmax, T_JMAX)
  CALL check_int('every Hermite degree is evolved (p index step is 1)', parray(ip0+1), 1)
  CALL check('PARNL after the input checks is "'//TRIM(parnl_want)//'"', TRIM(PARNL) .EQ. TRIM(parnl_want))
  CALL check_real('rho_star read back', rho_star, T_RHOSTAR, tol)
  CALL check('electromagnetic iff beta > 0', EM .EQV. (beta_in .GT. 0._xp))
  CALL check('species 1 is the ions, species 2 the electrons', (q(1) .GT. 0._xp) .AND. (q(2) .LT. 0._xp))

  ! modes kept by the 2/3 rule, as integer wavenumbers of the full (ky,kx) plane
  ALLOCATE(mx_of(local_nkx))
  Mx = 0; My = -1
  DO ikx = 1,local_nkx
    mx_of(ikx) = NINT(kxarray(iky0,ikx)/deltakx)
    IF (AA_x(ikx) .GT. 0._xp) Mx = MAX(Mx, ABS(mx_of(ikx)))
  ENDDO
  DO iky = 1,local_nky
    IF (AA_y(iky) .GT. 0._xp) My = iky-1
  ENDDO
  CALL check('the dealiased ky modes are the first ones', ALL(AA_y(1:My+1) .GT. 0._xp) .AND. (My .GE. 2))
  CALL check('products of dealiased kx modes do not wrap onto them', (3*Mx .LT. T_NX) .AND. (Mx .GE. 2))
  ALLOCATE(E(0:My,-Mx:Mx))
  ALLOCATE(Spar(local_na,local_np,local_nj,local_nky,local_nkx,local_nz))

  IF (.NOT. active) THEN
    !------------------------------------------------------------- none
    CALL section('PARNL = none adds nothing')
    CALL fill_random_fields
    CALL compute_Sapj_parnl
    CALL check('the parallel part of Sapj is exactly zero', MAXVAL(ABS(Sapj)) .EQ. 0._xp)
    CALL compute_Sapj
    CALL check('the bracket is still there', MAXVAL(ABS(Sapj)) .GT. 0._xp)
    CALL finish_suite
    STOP
  ENDIF

  !---------------------------------------------------- 1. Maxwellian limit
  CALL section('on a Maxwellian the term is the linear parallel force of the fields')
  CALL fill_random_fields
  ! what the linear RHS makes of phi and psi alone
  moments = 0._xp
  CALL compute_nadiab_moments
  CALL compute_gradients_z
  CALL compute_interp_z
  Sapj = 0._xp; Capj = 0._xp
  CALL compute_moments_eq_rhs
  ALLOCATE(rhs_lin(local_na,local_np,local_nj,local_nky,local_nkx,local_nz))
  rhs_lin = moments_rhs(:,:,:,:,:,:,1)
  ! the term on N^{00}(k=0) = 1, at every z (ghosts included)
  moments(:,ip0,ij0,iky0,ikx0,:,1) = 1._xp
  CALL compute_Sapj_parnl
  Spar = Sapj
  DO ia = 1,local_na
    applies = (.NOT. elec_only) .OR. (q(ia) .LT. 0._xp)
    row_scale = 0._xp; row_err = 0._xp
    DO ip = 1,local_np
      p = parray(ip+ngp_o2)
      DO iz = 1,local_nz
        DO ikx = 1,local_nkx
          DO iky = 1,local_nky
            IF (AA_x(ikx)*AA_y(iky) .LE. 0._xp) CYCLE
            DO ij = 1,local_nj
              row_scale(p) = MAX(row_scale(p), ABS(rho_star*rhs_lin(ia,ip,ij,iky,ikx,iz)))
              row_err(p)   = MAX(row_err(p), ABS(-Spar(ia,ip,ij,iky,ikx,iz) - rho_star*rhs_lin(ia,ip,ij,iky,ikx,iz)))
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    scale = MAXVAL(row_scale)
    WRITE(*,'(A,I0,A,*(ES10.2))') '  species ', ia, ' max|rho* RHS_lin| per p: ', row_scale
    WRITE(*,'(A,I0,A,*(ES10.2))') '  species ', ia, ' max|-S - rho* RHS_lin| per p: ', row_err
    CALL check('the linear force of phi sits at p = 1', row_scale(1) .GT. 0._xp)
    IF (EM) THEN
      CALL check('the linear force of psi sits at p = 0 and p = 2', &
                 (row_scale(0) .GT. 0._xp) .AND. (row_scale(2) .GT. 0._xp))
    ELSE
      CALL check('without psi nothing at p = 0 and p = 2', (row_scale(0) .EQ. 0._xp) .AND. (row_scale(2) .EQ. 0._xp))
    ENDIF
    CALL check('no linear parallel force of the fields above p = 2', MAXVAL(row_scale(3:)) .EQ. 0._xp)
    IF (applies) THEN
      CALL check('phi part: -S(p=1) = rho* RHS_lin(p=1) to round off', row_err(1) .LT. tol*scale)
      IF (with_psi) THEN
        CALL check('psi part: -S(p=2) = rho* RHS_lin(p=2) to round off', row_err(2) .LT. tol*scale)
        ! At p = 0 the two psi products combine into the linear force through
        ! sum_n d_nj1 K_n = -2j K_j + j K_{j-1} + (j+1) K_{j+1}, whose last term
        ! is beyond the gyroaverage sum (n <= J) for the top Laguerre moment:
        ! exact below j = J, and off by the known edge term at j = J.
        CALL maxwellian_p0_errors(ia, err, errz, edge)
        WRITE(*,'(A,I0,A,ES10.2,A,ES10.2,A,ES10.2)') '  species ', ia, ' p = 0: max error for j < J: ', err, &
          '  at j = J minus the edge term: ', errz, '  edge term: ', edge
        CALL check('psi part: -S(p=0,j<J) = rho* RHS_lin(p=0,j<J) to round off', err .LT. tol*scale)
        CALL check('psi part: -S(p=0,j=J) is off by -rho* q/sigma^2 gradz dlnBdz (J+1) K_{J+1} psi only', &
                   errz .LT. tol*scale)
        CALL check('that edge term is what row_err(0) measured', ABS(row_err(0) - edge) .LT. tol*scale)
      ELSE
        CALL check('phi only: S(p=0) and S(p=2) are exactly zero', &
                   (MAXVAL(ABS(Spar(ia,1,:,:,:,:))) .EQ. 0._xp) .AND. (MAXVAL(ABS(Spar(ia,3,:,:,:,:))) .EQ. 0._xp))
      ENDIF
      CALL check('S is exactly zero above p = 2', MAXVAL(ABS(Spar(ia,4:,:,:,:,:))) .EQ. 0._xp)
    ELSE
      CALL check('species left out: S is exactly zero', MAXVAL(ABS(Spar(ia,:,:,:,:,:))) .EQ. 0._xp)
    ENDIF
  ENDDO
  ! a constant has no Poisson bracket: the full nonlinear term is the same
  CALL compute_Sapj
  CALL check('with the bracket: same Sapj (a constant is not advected)', &
             MAXVAL(ABS(Sapj - Spar)) .LT. tol*MAXVAL(ABS(Spar)))

  !-------------------------------------------------------- 2. Convolution
  CALL section('on random fields the term is the convolution sum of the formula')
  CALL fill_random_fields
  CALL compute_Sapj_parnl
  Spar = Sapj
  zplanes = (/ 1, local_nz/2, local_nz /) ! both ends see the twist and shift ghosts
  DO ia = 1,local_na
    err = 0._xp; scale = 0._xp
    DO k = 1,3
      iz = zplanes(k)
      DO ip = 1,local_np
        DO ij = 1,local_nj
          CALL expected_plane(ia, ip, ij, iz, E)
          DO ikx = 1,local_nkx
            IF (AA_x(ikx) .LE. 0._xp) CYCLE
            DO iky = 1,My+1
              scale = MAX(scale, ABS(E(iky-1,mx_of(ikx))))
              err   = MAX(err, ABS(Spar(ia,ip,ij,iky,ikx,iz) - E(iky-1,mx_of(ikx))))
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    WRITE(*,'(A,I0,A,ES10.2,A,ES10.2)') '  species ', ia, ' max|S|: ', scale, '  max|S - formula|: ', err
    applies = (.NOT. elec_only) .OR. (q(ia) .LT. 0._xp)
    IF (applies) THEN
      CALL check('the term is not trivially zero', scale .GT. 0._xp)
      CALL check('S = formula on every dealiased mode, all (p,j), to round off', err .LT. tol*scale)
    ELSE
      CALL check('species left out: S is exactly zero', MAXVAL(ABS(Spar(ia,:,:,:,:,:))) .EQ. 0._xp)
    ENDIF
  ENDDO
  errz = 0._xp
  DO ikx = 1,local_nkx
    DO iky = 1,local_nky
      IF (AA_x(ikx)*AA_y(iky) .LE. 0._xp) errz = MAX(errz, MAXVAL(ABS(Spar(:,:,:,iky,ikx,:))))
    ENDDO
  ENDDO
  CALL check('S is exactly zero on the aliased modes', errz .EQ. 0._xp)

  !------------------------------------------ 4. the bracket is untouched
  ! (same random fields) Sapj minus the parallel part is the Poisson bracket,
  ! which conserves sum_pjk |N|^2 of each species with the full_sum closure
  CALL section('the Poisson bracket is still there, unchanged')
  CALL compute_Sapj
  DO ia = 1,local_na
    inj = 0._xp; inj_scale = 0._xp
    DO iz = 1,local_nz
      izi = iz + ngz_o2
      DO ip = 1,local_np
        ipi = ip + ngp_o2
        DO ij = 1,local_nj
          iji = ij + ngj_o2
          DO ikx = 1,local_nkx
            DO iky = 1,local_nky
              w = 2._xp
              IF (iky .EQ. iky0) w = 1._xp
              inj       = inj + w*REAL(CONJG(moments(ia,ipi,iji,iky,ikx,izi,1)) &
                                       *(Sapj(ia,ip,ij,iky,ikx,iz) - Spar(ia,ip,ij,iky,ikx,iz)), xp)
              inj_scale = inj_scale + w*ABS(moments(ia,ipi,iji,iky,ikx,izi,1)) &
                                       *ABS(Sapj(ia,ip,ij,iky,ikx,iz) - Spar(ia,ip,ij,iky,ikx,iz))
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    WRITE(*,'(A,I0,A,ES10.2)') '  species ', ia, ' |sum Re(N* (S - S_par))|/sum|N||S - S_par|: ', ABS(inj)/inj_scale
    CALL check('Sapj - S_par is not zero', inj_scale .GT. 0._xp)
    CALL check('Sapj - S_par conserves sum |N|^2 to round off', ABS(inj) .LT. tol*inj_scale)
  ENDDO

  !------------------------------------------------------ 3. Conservation
  CALL section('particle conservation')
  IF (.NOT. with_psi) THEN
    ! (random fields of the previous sections)
    CALL check('phi part: S(p=0) is exactly zero, at every (j,k,z)', MAXVAL(ABS(Spar(:,1,:,:,:,:))) .EQ. 0._xp)
  ELSE
    ! fields smooth and periodic along z (ky = 0 modes, which the twist and
    ! shift does not connect to other kx), N^{0J} empty
    CALL fill_smooth_ky0_fields
    CALL compute_Sapj_parnl
    DO ia = 1,local_na
      applies = (.NOT. elec_only) .OR. (q(ia) .LT. 0._xp)
      IF (.NOT. applies) CYCLE
      cons = 0._xp; cons_scale = 0._xp
      DO iz = 1,local_nz
        izi = iz + ngz_o2
        cons       = cons       + Jacobian(izi,ieven)*REAL(Sapj(ia,1,1,iky0,ikx0,iz),xp)
        cons_scale = cons_scale + Jacobian(izi,ieven)*ABS(Sapj(ia,1,1,iky0,ikx0,iz))
      ENDDO
      WRITE(*,'(A,I0,A,ES10.2)') '  species ', ia, ' |sum_z J S(0,0,0)|/sum_z J |S(0,0,0)|: ', ABS(cons)/cons_scale
      CALL check('S(p=0,j=0,k=0) is not zero plane by plane', cons_scale .GT. 0._xp)
      CALL check('psi part: sum_z J S(p=0,j=0,k=0) vanishes to the accuracy of the z stencil', &
                 ABS(cons) .LT. CONS_TOL*cons_scale)
    ENDDO
  ENDIF

  CALL finish_suite

CONTAINS

  !> Random moments on the evolved (p,j) range, random phi and psi (if beta > 0)
  !! on every z plane, with the ky = 0 rows made Hermitian in kx so that the
  !! half spectrum describes real fields, then the ghost cells.
  SUBROUTINE fill_random_fields
    INTEGER :: ia, ip, ij, iky, ikx, iz, izi, ipi, iji, nseed
    INTEGER, ALLOCATABLE :: seed(:)
    REAL(xp) :: r(2)
    CALL RANDOM_SEED(SIZE=nseed)
    ALLOCATE(seed(nseed)); seed = 20261125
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
            CALL hermitian_ky0_row(moments(ia,ipi,iji,:,:,izi,1))
          ENDDO
        ENDDO
      ENDDO
      DO ikx = 1,local_nkx
        DO iky = 1,local_nky
          CALL RANDOM_NUMBER(r)
          phi(iky,ikx,izi) = CMPLX(r(1)-0.5_xp, r(2)-0.5_xp, xp)
          IF (EM) THEN
            CALL RANDOM_NUMBER(r)
            psi(iky,ikx,izi) = 0.3_xp*CMPLX(r(1)-0.5_xp, r(2)-0.5_xp, xp)
          ENDIF
        ENDDO
      ENDDO
      CALL hermitian_ky0_row(phi(:,:,izi))
      IF (EM) CALL hermitian_ky0_row(psi(:,:,izi))
    ENDDO
    CALL update_ghosts_moments
    CALL update_ghosts_EM
  END SUBROUTINE fill_random_fields

  !> Maxwellian limit at p = 0 for species ia (uses Spar and rhs_lin of section 1):
  !! largest |-S - rho* RHS_lin| over the dealiased modes for j < J, the same at
  !! j = J once the Laguerre edge term
  !!   -rho* q/sigma^2 gradz_coeff dlnBdz (J+1) K_{J+1} psi
  !! is taken out, and the largest size of that term.
  SUBROUTINE maxwellian_p0_errors(ia, err_low, err_top, edge_max)
    INTEGER,  INTENT(IN)  :: ia
    REAL(xp), INTENT(OUT) :: err_low, err_top, edge_max
    INTEGER     :: ij, iky, ikx, iz, izi
    COMPLEX(xp) :: diff, edge
    err_low = 0._xp; err_top = 0._xp; edge_max = 0._xp
    DO iz = 1,local_nz
      izi = iz + ngz_o2
      DO ikx = 1,local_nkx
        DO iky = 1,local_nky
          IF (AA_x(ikx)*AA_y(iky) .LE. 0._xp) CYCLE
          DO ij = 1,local_nj
            diff = -Spar(ia,1,ij,iky,ikx,iz) - rho_star*rhs_lin(ia,1,ij,iky,ikx,iz)
            IF (ij .LT. local_nj) THEN
              err_low = MAX(err_low, ABS(diff))
            ELSE
              edge = -rho_star*q_o_sqrt_tau_sigma(ia)*sqrt_tau_o_sigma(ia)*gradz_coeff(izi,ieven)*dlnBdz(izi,ieven) &
                     *REAL(jmax+1,xp)*kernel(ia,local_nj+ngj_o2+1,iky,ikx,izi,ieven)*psi(iky,ikx,izi)
              err_top  = MAX(err_top, ABS(diff - edge))
              edge_max = MAX(edge_max, ABS(edge))
            ENDIF
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  END SUBROUTINE maxwellian_p0_errors

  !> ky = 0 modes only, each a random Hermitian kx profile times a smooth real
  !! function of z, 1 + a cos(z) + b sin(z). The highest Laguerre moment of
  !! p = 0 is left empty (see the header).
  SUBROUTINE fill_smooth_ky0_fields
    INTEGER :: ia, ip, ij, ikx, iz, izi, ipi, iji, nseed
    INTEGER, ALLOCATABLE :: seed(:)
    REAL(xp) :: ab(2)
    COMPLEX(xp) :: amp(local_nky,local_nkx)
    CALL RANDOM_SEED(SIZE=nseed)
    ALLOCATE(seed(nseed)); seed = 5112026
    CALL RANDOM_SEED(PUT=seed)
    moments = 0._xp; phi = 0._xp; psi = 0._xp
    DO ia = 1,local_na
      DO ip = 1,local_np
        ipi = ip + ngp_o2
        DO ij = 1,local_nj
          iji = ij + ngj_o2
          IF ((parray(ipi) .EQ. 0) .AND. (ij .EQ. local_nj)) CYCLE
          CALL random_ky0_profile(amp)
          CALL RANDOM_NUMBER(ab)
          DO iz = 1,local_nz
            izi = iz + ngz_o2
            moments(ia,ipi,iji,iky0,:,izi,1) = amp(iky0,:) &
              *(1._xp + 0.6_xp*(ab(1)-0.5_xp)*COS(zarray(izi,ieven)) + 0.6_xp*(ab(2)-0.5_xp)*SIN(zarray(izi,ieven)))
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    CALL random_ky0_profile(amp)
    CALL RANDOM_NUMBER(ab)
    DO iz = 1,local_nz
      izi = iz + ngz_o2
      phi(iky0,:,izi) = amp(iky0,:) &
        *(1._xp + 0.6_xp*(ab(1)-0.5_xp)*COS(zarray(izi,ieven)) + 0.6_xp*(ab(2)-0.5_xp)*SIN(zarray(izi,ieven)))
    ENDDO
    CALL random_ky0_profile(amp)
    CALL RANDOM_NUMBER(ab)
    DO iz = 1,local_nz
      izi = iz + ngz_o2
      psi(iky0,:,izi) = 0.3_xp*amp(iky0,:) &
        *(1._xp + 0.6_xp*(ab(1)-0.5_xp)*COS(zarray(izi,ieven)) + 0.6_xp*(ab(2)-0.5_xp)*SIN(zarray(izi,ieven)))
    ENDDO
    CALL update_ghosts_moments
    CALL update_ghosts_EM
  END SUBROUTINE fill_smooth_ky0_fields

  !> Random Hermitian kx profile on the ky = 0 row, zero elsewhere
  SUBROUTINE random_ky0_profile(F)
    COMPLEX(xp), INTENT(OUT) :: F(:,:)
    INTEGER  :: ikx
    REAL(xp) :: r(2)
    F = 0._xp
    DO ikx = 1,local_nkx
      CALL RANDOM_NUMBER(r)
      F(iky0,ikx) = CMPLX(r(1)-0.5_xp, r(2)-0.5_xp, xp)
    ENDDO
    CALL hermitian_ky0_row(F)
  END SUBROUTINE random_ky0_profile

  !> F(kx, ky=0) = conjg(F(-kx, ky=0)), F(0,0) real, modes without a partner zeroed.
  SUBROUTINE hermitian_ky0_row(F)
    COMPLEX(xp), INTENT(INOUT) :: F(:,:) ! (ky, kx)
    INTEGER  :: ikx, jkx, i_
    REAL(xp) :: kx
    DO ikx = 1,local_nkx
      kx = kxarray(iky0,ikx)
      IF (kx .EQ. 0._xp) THEN
        F(iky0,ikx) = CMPLX(REAL(F(iky0,ikx),xp), 0._xp, xp)
      ELSE IF (kx .GT. 0._xp) THEN
        jkx = 0
        DO i_ = 1,local_nkx
          IF (ABS(kxarray(iky0,i_) + kx) .LT. 1.0e-10_xp*kx_max) jkx = i_
        ENDDO
        IF (jkx .EQ. 0) THEN
          F(iky0,ikx) = 0._xp
        ELSE
          F(iky0,jkx) = CONJG(F(iky0,ikx))
        ENDIF
      ENDIF
    ENDDO
    ! the negative Nyquist mode has no positive partner
    DO ikx = 1,local_nkx
      kx = kxarray(iky0,ikx)
      IF (kx .LT. 0._xp) THEN
        jkx = 0
        DO i_ = 1,local_nkx
          IF (ABS(kxarray(iky0,i_) + kx) .LT. 1.0e-10_xp*kx_max) jkx = i_
        ENDDO
        IF (jkx .EQ. 0) F(iky0,ikx) = 0._xp
      ENDIF
    ENDDO
  END SUBROUTINE hermitian_ky0_row

  !> The dealiased modes of a half spectrum F(ky >= 0, kx) on the full plane,
  !! FF(my,mx) with FF(-my,-mx) = conjg(FF(my,mx)).
  SUBROUTINE full_plane(F, FF)
    COMPLEX(xp), INTENT(IN)  :: F(:,:)
    COMPLEX(xp), INTENT(OUT) :: FF(-My:My,-Mx:Mx)
    INTEGER :: iky, ikx, m_y, m_x
    FF = 0._xp
    DO ikx = 1,local_nkx
      IF (AA_x(ikx) .LE. 0._xp) CYCLE
      DO iky = 1,My+1
        FF(iky-1,mx_of(ikx)) = F(iky,ikx)
      ENDDO
    ENDDO
    DO m_x = -Mx,Mx
      DO m_y = 1,My
        FF(-m_y,m_x) = CONJG(FF(m_y,-m_x))
      ENDDO
    ENDDO
  END SUBROUTINE full_plane

  !> C(my >= 0, mx) = C + coef * sum_{a} FA(a) FB(m - a), a over the dealiased modes
  SUBROUTINE conv_add(FA, FB, coef, C)
    COMPLEX(xp), INTENT(IN)    :: FA(-My:My,-Mx:Mx), FB(-My:My,-Mx:Mx)
    REAL(xp),    INTENT(IN)    :: coef
    COMPLEX(xp), INTENT(INOUT) :: C(0:My,-Mx:Mx)
    INTEGER :: m_y, m_x, a_y, a_x
    COMPLEX(xp) :: acc
    DO m_x = -Mx,Mx
      DO m_y = 0,My
        acc = 0._xp
        DO a_x = MAX(-Mx,m_x-Mx),MIN(Mx,m_x+Mx)
          DO a_y = MAX(-My,m_y-My),MIN(My,m_y+My)
            acc = acc + FA(a_y,a_x)*FB(m_y-a_y,m_x-a_x)
          ENDDO
        ENDDO
        C(m_y,m_x) = C(m_y,m_x) + coef*acc
      ENDDO
    ENDDO
  END SUBROUTINE conv_add

  !> G^f_n of the header on the interior plane iz, for f = phi or psi
  SUBROUTINE gradpar_Kn(f, ia, in, iz, out)
    COMPLEX(xp), INTENT(IN)  :: f(:,:,:)
    INTEGER,     INTENT(IN)  :: ia, in, iz
    COMPLEX(xp), INTENT(OUT) :: out(:,:)
    COMPLEX(xp) :: line(local_nz+ngz), dline(local_nz)
    INTEGER  :: iky, ikx, ini, izi
    REAL(xp) :: n_xp
    ini = in + ngj_o2; izi = iz + ngz_o2; n_xp = REAL(in-1,xp)
    DO ikx = 1,local_nkx
      DO iky = 1,local_nky
        line = kernel(ia,ini,iky,ikx,:,ieven)*f(iky,ikx,:)
        CALL grad_z(0, local_nz, ngz, inv_deltaz, line, dline)
        out(iky,ikx) = gradz_coeff(izi,ieven)*( dline(iz) + dlnBdz(izi,ieven) &
                      *(n_xp*kernel(ia,ini,iky,ikx,izi,ieven) - (n_xp+1._xp)*kernel(ia,ini+1,iky,ikx,izi,ieven)) &
                      *f(iky,ikx,izi) )
      ENDDO
    ENDDO
  END SUBROUTINE gradpar_Kn

  !> D^{ps} of the header on the interior plane iz (ghosted indices ipi, isi)
  SUBROUTINE gradpar_mom(ia, ipi, isi, iz, out)
    INTEGER,     INTENT(IN)  :: ia, ipi, isi, iz
    COMPLEX(xp), INTENT(OUT) :: out(:,:)
    COMPLEX(xp) :: line(local_nz+ngz), dline(local_nz)
    INTEGER  :: iky, ikx, izi
    REAL(xp) :: s_xp
    izi = iz + ngz_o2; s_xp = REAL(isi-ngj_o2-1,xp)
    DO ikx = 1,local_nkx
      DO iky = 1,local_nky
        line = moments(ia,ipi,isi,iky,ikx,:,1)
        CALL grad_z(0, local_nz, ngz, inv_deltaz, line, dline)
        out(iky,ikx) = gradz_coeff(izi,ieven)*( dline(iz) - dlnBdz(izi,ieven) &
                      *((s_xp+1._xp)*moments(ia,ipi,isi,iky,ikx,izi,1) - s_xp*moments(ia,ipi,isi-1,iky,ikx,izi,1)) )
      ENDDO
    ENDDO
  END SUBROUTINE gradpar_mom

  !> Sapj of the parallel nonlinearity for the moment (ia,ip,ij) on the plane
  !! iz, from the formula of the header, by direct convolution.
  SUBROUTINE expected_plane(ia, ip, ij, iz, C)
    INTEGER,     INTENT(IN)  :: ia, ip, ij, iz
    COMPLEX(xp), INTENT(OUT) :: C(0:My,-Mx:Mx)
    COMPLEX(xp) :: half(local_nky,local_nkx), FA(-My:My,-Mx:Mx), FB(-My:My,-Mx:Mx), FS(-My:My,-Mx:Mx)
    INTEGER  :: in, is, isi, ipi, izi, p
    REAL(xp) :: p_xp, cphi, cpsi
    ipi = ip + ngp_o2; izi = iz + ngz_o2
    p = parray(ipi); p_xp = REAL(p,xp)
    C = 0._xp
    IF (elec_only .AND. (q(ia) .GT. 0._xp)) RETURN
    cphi = rho_star*q_o_sqrt_tau_sigma(ia)
    cpsi = rho_star*q_o_sqrt_tau_sigma(ia)*sqrt_tau_o_sigma(ia)
    DO in = 1,nmaxarray(ij)+1
      ! phi part: + c_phi sqrt(p) G^phi_n # sum_s d_njs N^{p-1,s}
      IF (p .GE. 1) THEN
        CALL gradpar_Kn(phi, ia, in, iz, half); CALL full_plane(half, FA)
        FB = 0._xp
        DO is = 1,smaxarray(in,ij)+1
          isi = is + ngj_o2
          CALL full_plane(moments(ia,ipi-1,isi,:,:,izi,1), FS)
          FB = FB + dnjs(in,ij,is)*FS
        ENDDO
        CALL conv_add(FA, FB, cphi*SQRT(p_xp), C)
      ENDIF
      IF (with_psi) THEN
        ! - c_psi G^psi_n # sum_s d_njs [ (p+1) N^{p,s} + sqrt(p(p-1)) N^{p-2,s} ]
        CALL gradpar_Kn(psi, ia, in, iz, half); CALL full_plane(half, FA)
        FB = 0._xp
        DO is = 1,smaxarray(in,ij)+1
          isi = is + ngj_o2
          CALL full_plane(moments(ia,ipi,isi,:,:,izi,1), FS)
          FB = FB + dnjs(in,ij,is)*(p_xp+1._xp)*FS
          IF (p .GE. 2) THEN
            CALL full_plane(moments(ia,ipi-2,isi,:,:,izi,1), FS)
            FB = FB + dnjs(in,ij,is)*SQRT(p_xp*(p_xp-1._xp))*FS
          ENDIF
        ENDDO
        CALL conv_add(FA, FB, -cpsi, C)
        ! - c_psi K_n psi # sum_s d_njs D^{p,s}
        half = kernel(ia,in+ngj_o2,:,:,izi,ieven)*psi(:,:,izi); CALL full_plane(half, FA)
        FB = 0._xp
        DO is = 1,smaxarray(in,ij)+1
          isi = is + ngj_o2
          CALL gradpar_mom(ia, ipi, isi, iz, half); CALL full_plane(half, FS)
          FB = FB + dnjs(in,ij,is)*FS
        ENDDO
        CALL conv_add(FA, FB, -cpsi, C)
      ENDIF
    ENDDO
  END SUBROUTINE expected_plane

  !> Feed the namelists through a scratch file so nothing is left on disk.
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
    WRITE(lu_in,'(A)')       "  LINEARITY = 'nonlinear'"
    WRITE(lu_in,'(A)')       '  Na      = 2'
    WRITE(lu_in,'(A)')       '  ADIAB_E = .false.'
    WRITE(lu_in,'(A,F6.3)')  '  beta    = ', beta_in
    WRITE(lu_in,'(A)')       '  MHD_PD  = .false.'
    WRITE(lu_in,'(A)')       '  nu      = 0.0'
    ! no drifts and no gradients: the linear RHS of the fields is the
    ! parallel force alone
    WRITE(lu_in,'(A)')       '  k_cB    = 0.0'
    WRITE(lu_in,'(A)')       '  k_gB    = 0.0'
    WRITE(lu_in,'(A)')       "  PARNL   = '"//TRIM(parnl_in)//"'"
    WRITE(lu_in,'(A,F8.4)')  '  rho_star = ', T_RHOSTAR
    IF (elec_only) &
      WRITE(lu_in,'(A)')     '  PARNL_ELEC_ONLY = .true.'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&CLOSURE'
    WRITE(lu_in,'(A)')       "  hierarchy_closure = 'truncation'"
    WRITE(lu_in,'(A)')       "  nonlinear_closure = 'full_sum'"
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

END PROGRAM test_parnl
