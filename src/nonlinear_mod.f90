MODULE nonlinear
  USE array,       ONLY : dnjs, Sapj, kernel, kernel_dB
  USE fourier,     ONLY : bracket_sum_r, bracket_sum_c, planf,&
                          apply_inv_ExB_NL_factor, kxky_to_real, real_data_f,&
                          prepare_bracket_potential, poisson_bracket_cached
  USE fields,      ONLY : phi, psi, dBpar, moments
  USE grid,        ONLY : local_na, &
                         local_np,ngp_o2,parray,pmax,&
                         local_nj,ngj_o2,jarray,jmax, local_nj_offset,&
                         kyarray, AA_y, local_nky, inv_Ny,&
                         total_nkx,kxarray, AA_x, inv_Nx,local_nx, Ny, &
                         local_nz,ngz_o2,zarray,nzgrid, deltakx, deltaky, iky0, contains_kx0, contains_ky0,&
                         ieven, inv_deltaz, zweights_SR
  USE model,       ONLY : LINEARITY, EM, BPAR, ikxZF, ZFrate, ZF_ONLY, ExB_NL_CORRECTION,&
                          PARNL, rho_star, PARNL_ELEC_ONLY
  USE closure,     ONLY : evolve_mom, nmaxarray, smaxarray
  USE prec_const,  ONLY : xp, imagu, c_xp_r, mpi_xp_r
  USE species,     ONLY : sqrt_tau_o_sigma, tau_q, q_o_sqrt_tau_sigma, q
  USE geometry,    ONLY : gradz_coeff, dlnBdz, Jacobian, iInt_Jacobian
  USE calculus,    ONLY : dz_usu
  USE time_integration, ONLY : moment_tlevel
  USE ExB_shear_flow,   ONLY : ExB_NL_factor, inv_ExB_NL_factor
  use, intrinsic :: iso_c_binding

  IMPLICIT NONE

  INCLUDE 'fftw3-mpi.f03'

  COMPLEX(xp), DIMENSION(:,:), ALLOCATABLE :: F_cmpx, G_cmpx
  ! Only one z plane is cached; refreshed on each RHS evaluation.
  REAL(xp), ALLOCATABLE, PRIVATE :: potential_dx(:,:,:,:,:,:), potential_dy(:,:,:,:,:,:)
  LOGICAL, ALLOCATABLE, PRIVATE :: potential_ready(:,:,:)
  INTEGER :: in, is, p_int, j_int, n_int
  INTEGER :: smax
  REAL(xp):: sqrt_p, sqrt_pp1, inv_kx_ZF
  ! Parallel nonlinearity (PARNL input, see parnl_add_products)
  LOGICAL :: parnl_on     = .FALSE. ! the term is active
  LOGICAL :: parnl_psi    = .FALSE. ! with its psi part (PARNL = 'full')
  LOGICAL :: skip_bracket = .FALSE. ! leave the Poisson bracket out (compute_Sapj_parnl)
  INTEGER :: parnl_nmax   = 0       ! largest degree n of the gyroaverage sums
  LOGICAL,  DIMENSION(:), ALLOCATABLE :: parnl_species                  ! species it applies to
  REAL(xp), DIMENSION(:), ALLOCATABLE :: parnl_phi_coef, parnl_psi_coef ! rho* q/(sigma sqrt(tau)), rho* q/sigma^2, over NxNy
  ! real space factors of its products, (y, local x): moment side, and field
  ! side on the current z plane for each (n, species)
  REAL(c_xp_r), DIMENSION(:,:),     ALLOCATABLE :: mom_r
  REAL(c_xp_r), DIMENSION(:,:,:,:), ALLOCATABLE :: gphi_r, gpsi_r, kpsi_r
  ! its budget in sum |N|^2 of each species (compute_parnl_budget)
  REAL(xp), DIMENSION(:), ALLOCATABLE, PUBLIC, PROTECTED :: parnl_W, parnl_dWdt
  PUBLIC  :: compute_Sapj, nonlinear_init, compute_Sapj_parnl, compute_parnl_budget

CONTAINS

SUBROUTINE nonlinear_init
  IMPLICIT NONE
  INTEGER :: ia, ny_r, nx_r
  ALLOCATE( F_cmpx(local_nky,total_nkx))
  ALLOCATE( G_cmpx(local_nky,total_nkx))
  IF (LINEARITY == 'nonlinear') THEN
    ALLOCATE(potential_dx(Ny,local_nx,MAXVAL(nmaxarray)+1,nzgrid,local_na,1+MERGE(1,0,EM)))
    ALLOCATE(potential_dy, MOLD=potential_dx)
    ALLOCATE(potential_ready(MAXVAL(nmaxarray)+1,nzgrid,local_na))
  ENDIF
  inv_kx_ZF = ikxZF/deltakx
  ! Parallel nonlinearity (model_readinputs sets PARNL to 'none' in linear runs)
  parnl_on  = (TRIM(PARNL) .EQ. 'phi') .OR. (TRIM(PARNL) .EQ. 'full')
  parnl_psi = (TRIM(PARNL) .EQ. 'full')
  IF(parnl_on) THEN
    parnl_nmax = MAXVAL(nmaxarray)
    ALLOCATE(parnl_species(local_na), parnl_phi_coef(local_na), parnl_psi_coef(local_na))
    DO ia = 1,local_na
      parnl_species(ia)  = (.NOT. PARNL_ELEC_ONLY) .OR. (q(ia) .LT. 0._xp)
      ! the 1/NxNy of the real space products is carried by the coefficients
      parnl_phi_coef(ia) = rho_star*q_o_sqrt_tau_sigma(ia)*inv_Nx*inv_Ny
      parnl_psi_coef(ia) = rho_star*q_o_sqrt_tau_sigma(ia)*sqrt_tau_o_sigma(ia)*inv_Nx*inv_Ny
    ENDDO
    ny_r = SIZE(real_data_f,1)
    nx_r = SIZE(real_data_f,2)
    ALLOCATE(mom_r(ny_r,nx_r))
    ALLOCATE(gphi_r(ny_r,nx_r,parnl_nmax+1,local_na))
    IF(parnl_psi) THEN
      ALLOCATE(gpsi_r(ny_r,nx_r,parnl_nmax+1,local_na))
      ALLOCATE(kpsi_r(ny_r,nx_r,parnl_nmax+1,local_na))
    ENDIF
    ALLOCATE(parnl_W(local_na), parnl_dWdt(local_na))
    parnl_W = 0._xp; parnl_dWdt = 0._xp
  ENDIF
END SUBROUTINE nonlinear_init

SUBROUTINE compute_Sapj
  IMPLICIT NONE
  ! This routine is meant to compute the non linear term for each specie and degree
  !! In real space Sapj ~ b*(grad(phi) x grad(g)) which in moments in fourier becomes
  !! Sapj = Sum_n (ikx Kn phi)#(iky Sum_s d_njs Naps) - (iky Kn phi)#(ikx Sum_s d_njs Naps)
  !! where # denotes the convolution. The bounds of the n and s sums are set by the
  !! nonlinear closure (nmaxarray, smaxarray in closure_mod).
  !! With PARNL, Sapj also holds the parallel nonlinearity (parnl_add_products).
  SELECT CASE(LINEARITY)
    CASE ('nonlinear')
      CALL compute_nonlinear
    CASE ('linear')
      Sapj = 0._xp
    CASE DEFAULT
      ERROR STOP '>> ERROR << Linearity not recognized '
  END SELECT
END SUBROUTINE compute_Sapj

SUBROUTINE compute_Sapj_parnl
  IMPLICIT NONE
  ! Sapj with the parallel nonlinearity alone, the Poisson bracket left out,
  !! i.e. minus what the term adds to the RHS of the current state. Zero without
  !! PARNL. Meant for diagnostics and tests: the next compute_Sapj rebuilds Sapj
  !! in full, as every RHS evaluation does.
  IF((TRIM(LINEARITY) .EQ. 'nonlinear') .AND. parnl_on) THEN
    skip_bracket = .TRUE.
    CALL compute_nonlinear
    skip_bracket = .FALSE.
  ELSE
    Sapj = 0._xp
  ENDIF
END SUBROUTINE compute_Sapj_parnl

SUBROUTINE compute_parnl_budget
  USE mpi
  IMPLICIT NONE
  ! Budget of the parallel nonlinearity in W_a = < sum_{p,j,k} |N_a^{pj}|^2 >_z of
  !! each species (Jacobian weighted z average, both signs of ky):
  !!   parnl_W    = W_a
  !!   parnl_dWdt = dW_a/dt due to the term = -2 < sum_{p,j,k} Re(conj(N) S_par) >_z
  !! so that parnl_dWdt/(2 W) is the rate at which it makes the fluctuation
  !! amplitude of the species grow (> 0) or decay (< 0). Unlike the Poisson
  !! bracket, the term has no quadratic invariant: this is not zero.
  !! One evaluation of the term; overwrites Sapj (see compute_Sapj_parnl).
  !! Collective over all ranks. Needs PARNL (nothing is allocated otherwise).
  INTEGER  :: iz,izi,ia,ip,ipi,ij,iji,ikx,iky,ierr
  REAL(xp) :: wz, w
  REAL(xp), DIMENSION(2,local_na) :: loc, glob
  COMPLEX(xp) :: Nk
  IF(.NOT. parnl_on) RETURN
  CALL compute_Sapj_parnl
  loc = 0._xp
  DO iz = 1,local_nz
    izi = iz + ngz_o2
    wz  = zweights_SR(iz)*Jacobian(izi,ieven)
    DO ikx = 1,total_nkx
      DO iky = 1,local_nky
        w = 2._xp*wz ! the ky < 0 half of the spectrum
        IF(kyarray(iky) .EQ. 0._xp) w = wz
        DO ij = 1,local_nj
          iji = ij + ngj_o2
          DO ip = 1,local_np
            ipi = ip + ngp_o2
            DO ia = 1,local_na
              Nk = moments(ia,ipi,iji,iky,ikx,izi,moment_tlevel)
              loc(1,ia) = loc(1,ia) + w*REAL(CONJG(Nk)*Nk,xp)
              loc(2,ia) = loc(2,ia) - 2._xp*w*REAL(CONJG(Nk)*Sapj(ia,ip,ij,iky,ikx,iz),xp)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  CALL MPI_ALLREDUCE(loc, glob, 2*local_na, mpi_xp_r, MPI_SUM, MPI_COMM_WORLD, ierr)
  parnl_W    = glob(1,:)*REAL(iInt_Jacobian,xp)
  parnl_dWdt = glob(2,:)*REAL(iInt_Jacobian,xp)
END SUBROUTINE compute_parnl_budget

! Compute the poisson bracket {F,G}
SUBROUTINE compute_nonlinear
  IMPLICIT NONE
  INTEGER :: iz,ij,ip,eo,ia,ikx,iky,izi,ipi,iji,ini,isi
  INTEGER :: ikxExBp, ikxExBn ! Negative and positive ExB flow indices
  ! COMPLEX(xp), DIMENSION(Ny/2+1,local_nx) :: invinvfactor ! TEST
  z:DO iz = 1,local_nz
    izi = iz + ngz_o2
    potential_ready = .FALSE.
    ! Field side of the parallel nonlinearity on this plane, shared by all (p,j)
    IF(parnl_on) CALL parnl_field_planes(izi)
    j:DO ij = 1,local_nj ! Loop over Laguerre moments
      iji = ij + ngj_o2
      j_int=jarray(iji)
      p:DO ip = 1,local_np ! Loop over Hermite moments
        ipi = ip + ngp_o2
        IF(evolve_mom(ipi,iji)) THEN !compute for every moments except for closure 1
        p_int    = parray(ipi)
        sqrt_p   = SQRT(REAL(p_int,xp))
        sqrt_pp1 = SQRT(REAL(p_int,xp) + 1._xp)
        eo       = min(nzgrid,MODULO(parray(ipi),2)+1)
        a:DO ia = 1,local_na
            ! Set non linear sum truncation
            bracket_sum_r = 0._xp ! initialize sum over real nonlinear term
            n:DO in = 1,nmaxarray(ij)+1 ! Loop over laguerre for the sum
              ini = in+ngj_o2
              IF(.NOT. skip_bracket) THEN
  !-----------!! ELECTROSTATIC CONTRIBUTION
              IF (.NOT. potential_ready(in,eo,ia)) THEN
                ! First convolution terms
                DO ikx = 1,total_nkx
                  DO iky = 1,local_nky
                    F_cmpx(iky,ikx) = phi(iky,ikx,izi) * kernel(ia,ini,iky,ikx,izi,eo)
                  ENDDO
                ENDDO
                ! delta B_par part of the gyrokinetic potential, (tau/q) x 2J1/l dBpar,
                ! has the same velocity structure (p = 0, Laguerre sum) as phi, so it
                ! rides on the same bracket: F -> K_n phi + (tau/q) K'_n dBpar.
                IF(BPAR) THEN
                  DO ikx = 1,total_nkx
                    DO iky = 1,local_nky
                      F_cmpx(iky,ikx) = F_cmpx(iky,ikx) &
                        + tau_q(ia)*dBpar(iky,ikx,izi) * kernel_dB(ia,ini,iky,ikx,izi,eo)
                    ENDDO
                  ENDDO
                ENDIF
                ! ExB shearing as a additional zonal mode in the ES potential
                IF(abs(ZFrate) .GT. 0) THEN
                  ikxExBp = ikxZF + 1
                  ikxExBn = total_nkx - (ikxExBp - 2)
                  IF(ZF_ONLY) F_cmpx = 0._xp
                  IF(contains_kx0 .AND. contains_ky0) THEN
                    F_cmpx(iky0,ikxExBp) = F_cmpx(iky0,ikxExBp) + 8._xp*ZFrate*inv_kx_ZF * kernel(ia,ini,iky0,ikxExBp,izi,eo)
                    F_cmpx(iky0,ikxExBn) = F_cmpx(iky0,ikxExBn) + 8._xp*ZFrate*inv_kx_ZF * kernel(ia,ini,iky0,ikxExBn,izi,eo)
                  ENDIF
                ENDIF
                CALL prepare_bracket_potential(kyarray,kxarray,AA_y,AA_x,F_cmpx, &
                  ExB_NL_CORRECTION,ExB_NL_factor,potential_dx(:,:,in,eo,ia,1),potential_dy(:,:,in,eo,ia,1))
                IF (EM) THEN
                  F_cmpx(:,:) = -sqrt_tau_o_sigma(ia) * psi(:,:,izi) * kernel(ia,ini,:,:,izi,eo)
                  CALL prepare_bracket_potential(kyarray,kxarray,AA_y,AA_x,F_cmpx, &
                    ExB_NL_CORRECTION,ExB_NL_factor,potential_dx(:,:,in,eo,ia,2),potential_dy(:,:,in,eo,ia,2))
                ENDIF
                potential_ready(in,eo,ia) = .TRUE.
              ENDIF
              ! Second convolution terms
              G_cmpx = 0._xp ! initialization of the sum
              ! Upper bound of the sum over s for this (n,j), set by the nonlinear closure
              smax   = smaxarray(in,ij)
              s1:DO is = 1, smax+1 ! sum truncation on number of moments
                IF (dnjs(in,ij,is) == 0._xp) CYCLE
                isi = is + ngj_o2
                G_cmpx(:,:) = G_cmpx(:,:) + &
                  dnjs(in,ij,is) * moments(ia,ipi,isi,:,:,izi,moment_tlevel)
              ENDDO s1
              ! this function adds its result to bracket_sum_r
                CALL poisson_bracket_cached(kyarray,kxarray,inv_Ny,inv_Nx,AA_y,AA_x,G_cmpx, &
                  ExB_NL_CORRECTION,ExB_NL_factor,potential_dx(:,:,in,eo,ia,1), &
                  potential_dy(:,:,in,eo,ia,1),bracket_sum_r)
  !-----------!! ELECTROMAGNETIC CONTRIBUTION -sqrt(tau)/sigma*{Sum_s dnjs [sqrt(p+1)Nap+1s + sqrt(p)Nap-1s], Kernel psi}
              IF(EM) THEN
                ! Second convolution terms
                G_cmpx = 0._xp ! initialization of the sum
                s2:DO is = 1, smax+1 ! sum truncation on number of moments
                  IF (dnjs(in,ij,is) == 0._xp) CYCLE
                  isi = is + ngj_o2
                  G_cmpx(:,:)  = G_cmpx(:,:) + &
                    dnjs(in,ij,is) * (sqrt_pp1*moments(ia,ipi+1,isi,:,:,izi,moment_tlevel)&
                                    +sqrt_p  *moments(ia,ipi-1,isi,:,:,izi,moment_tlevel))
                ENDDO s2
                ! this function adds its result to bracket_sum_r
                CALL poisson_bracket_cached(kyarray,kxarray,inv_Ny,inv_Nx,AA_y,AA_x,G_cmpx, &
                  ExB_NL_CORRECTION,ExB_NL_factor,potential_dx(:,:,in,eo,ia,2), &
                  potential_dy(:,:,in,eo,ia,2),bracket_sum_r)
              ENDIF
              ENDIF ! skip_bracket
  !-----------!! PARALLEL NONLINEARITY, products without perpendicular derivative
              IF(parnl_on) THEN
                IF(parnl_species(ia)) CALL parnl_add_products(ia,ipi,ij,in,izi)
              ENDIF
            ENDDO n
            ! Apply the ExB shearing rate factor before going back to k-space
            IF (ExB_NL_CORRECTION) THEN
              CALL apply_inv_ExB_NL_factor(bracket_sum_r,inv_ExB_NL_factor)
            ENDIF
            ! Put the real nonlinear product back into k-space
#ifdef SINGLE_PRECISION
            call fftwf_mpi_execute_dft_r2c(planf, bracket_sum_r, bracket_sum_c)
#else
            call  fftw_mpi_execute_dft_r2c(planf, bracket_sum_r, bracket_sum_c)
#endif
            ! Retrieve convolution in input format and apply anti aliasing
            DO ikx = 1,total_nkx
              DO iky = 1,local_nky
                Sapj(ia,ip,ij,iky,ikx,iz) = bracket_sum_c(ikx,iky)*AA_x(ikx)*AA_y(iky)
              ENDDO
            ENDDO
          ENDDO a
          ELSE
            Sapj(:,ip,ij,:,:,iz) = 0._xp
          ENDIF
      ENDDO p
    ENDDO j
  ENDDO z
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
END SUBROUTINE compute_nonlinear
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!------------------------- PARALLEL NONLINEARITY -------------------------
! The moments are those of g in the p_par formulation (no d(psi)/dt in the
! RHS, generalized potential chi = phi - v_par psi in the bracket). Besides the
! drift b x grad<chi>, the perturbed Hamiltonian q<chi> also gives
!   a parallel force    -(q/m) b.grad<chi> dg/dv_par
!   a parallel velocity -(q/m) <psi> b.grad g
! which are one order higher in rho* = rho_s/L_ref than the bracket and are
! dropped by the usual ordering. With the gyroaverage <f> = sum_n K_n L_n f,
! L_n L_s = sum_j d_njs L_j, and in the units of the code, they add to the
! RHS of N^{pj}
!   rho* sum_{n,s} d_njs {
!     - q/(sigma sqrt(tau)) sqrt(p) G^phi_n # N^{p-1,s}
!     + q/sigma^2 G^psi_n # [ (p+1) N^{p,s} + sqrt(p(p-1)) N^{p-2,s} ]
!     + q/sigma^2 (K_n psi) # D^{p,s} }
! where # is the convolution in (kx,ky), local in z, and with the parallel
! gradients taken at fixed mu (the basis L_j(mu B/T) varies along the field line)
!   G^f_n  = gradz_coeff [ dz(K_n f)  + dlnBdz (n K_n - (n+1) K_{n+1}) f ]
!   D^{ps} = gradz_coeff [ dz N^{ps} - dlnBdz ((s+1) N^{ps} - s N^{p,s-1}) ]
! Replacing g by the Maxwellian (N^{00} = 1/rho* at k = 0) gives back the
! linear parallel force of phi and psi (Landau, mirror and trapping terms of
! the non adiabatic part), which unit/test_parnl checks. The n and s sums have
! the bounds of the bracket. Only the b.grad part of b* is kept, the curvature
! part being k_perp rho_a smaller, and delta B_par does not enter.
! Collocated z grid only (N^p and N^{p-1} are on opposite staggered grids).

!> Field side of the products on the z plane izi, in real space, for every
!! species the term applies to and every degree n of the gyroaverage:
!!   gphi_r = G^phi_n, gpsi_r = G^psi_n, kpsi_r = K_n psi.
!! They do not depend on (p,j), hence one evaluation per plane.
SUBROUTINE parnl_field_planes(izi)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: izi
  INTEGER :: ia, in
  DO ia = 1,local_na
    IF(.NOT. parnl_species(ia)) CYCLE
    DO in = 1,parnl_nmax+1
      CALL gradpar_Kn_field(phi,ia,in,izi,F_cmpx)
      CALL kxky_to_real(AA_y,AA_x,local_nky,total_nkx,F_cmpx,&
                        ExB_NL_CORRECTION,ExB_NL_factor,gphi_r(:,:,in,ia))
      IF(parnl_psi) THEN
        CALL gradpar_Kn_field(psi,ia,in,izi,F_cmpx)
        CALL kxky_to_real(AA_y,AA_x,local_nky,total_nkx,F_cmpx,&
                          ExB_NL_CORRECTION,ExB_NL_factor,gpsi_r(:,:,in,ia))
        F_cmpx(:,:) = kernel(ia,in+ngj_o2,:,:,izi,ieven)*psi(:,:,izi)
        CALL kxky_to_real(AA_y,AA_x,local_nky,total_nkx,F_cmpx,&
                          ExB_NL_CORRECTION,ExB_NL_factor,kpsi_r(:,:,in,ia))
      ENDIF
    ENDDO
  ENDDO
END SUBROUTINE parnl_field_planes

!> G^f_n on the plane izi for the field f (phi or psi, with its z ghosts).
!! Same centered stencil and ghost cells as the gradient of the non adiabatic
!! moments (compute_gradients_z), which holds K_n f at p = 0 and p = 1.
SUBROUTINE gradpar_Kn_field(f,ia,in,izi,out)
  IMPLICIT NONE
  COMPLEX(xp), DIMENSION(:,:,:), INTENT(IN)  :: f
  INTEGER,                       INTENT(IN)  :: ia, in, izi
  COMPLEX(xp), DIMENSION(:,:),   INTENT(OUT) :: out
  INTEGER  :: ini, k
  REAL(xp) :: n_xp
  ini  = in + ngj_o2
  n_xp = REAL(in-1,xp)
  out  = 0._xp
  DO k = -2,2
    IF(k .EQ. 0) CYCLE ! no central point in the first derivative
    out(:,:) = out(:,:) + dz_usu(k)*kernel(ia,ini,:,:,izi+k,ieven)*f(:,:,izi+k)
  ENDDO
  out(:,:) = gradz_coeff(izi,ieven)*( inv_deltaz*out(:,:) &
           + dlnBdz(izi,ieven)*(         n_xp *kernel(ia,ini  ,:,:,izi,ieven)  &
                                -(n_xp+1._xp)*kernel(ia,ini+1,:,:,izi,ieven))*f(:,:,izi) )
END SUBROUTINE gradpar_Kn_field

!> Adds to bracket_sum_r the real space products of the parallel nonlinearity
!! of the moment (ia,p,j) for the degree n of the gyroaverage. With the sign of
!! Sapj (the RHS takes -Sapj) and c = parnl_*_coef:
!!   + c_phi sqrt(p) G^phi_n x sum_s d_njs N^{p-1,s}
!!   - c_psi G^psi_n x sum_s d_njs [ (p+1) N^{p,s} + sqrt(p(p-1)) N^{p-2,s} ]
!!   - c_psi K_n psi x sum_s d_njs D^{p,s}
!! The index steps ipi-1 and ipi-2 are p-1 and p-2: every Hermite degree is
!! evolved when there is a parallel direction.
SUBROUTINE parnl_add_products(ia,ipi,ij,in,izi)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: ia, ipi, ij, in, izi
  INTEGER  :: is, isi, k, smax
  REAL(xp) :: p_xp, s_xp
  p_xp = REAL(parray(ipi),xp)
  smax = smaxarray(in,ij)
  ! Force of phi: dg/dv_par lowers the Hermite degree, nothing at p = 0
  IF(parray(ipi) .GE. 1) THEN
    G_cmpx = 0._xp
    DO is = 1,smax+1
      isi = is + ngj_o2
      G_cmpx(:,:) = G_cmpx(:,:) + dnjs(in,ij,is)*moments(ia,ipi-1,isi,:,:,izi,moment_tlevel)
    ENDDO
    CALL kxky_to_real(AA_y,AA_x,local_nky,total_nkx,G_cmpx,&
                      ExB_NL_CORRECTION,ExB_NL_factor,mom_r)
    bracket_sum_r = bracket_sum_r + (parnl_phi_coef(ia)*SQRT(p_xp))*gphi_r(:,:,in,ia)*mom_r
  ENDIF
  IF(parnl_psi) THEN
    ! Force of psi: v_par dg/dv_par
    G_cmpx = 0._xp
    DO is = 1,smax+1
      isi = is + ngj_o2
      G_cmpx(:,:) = G_cmpx(:,:) + dnjs(in,ij,is)*( &
                 (p_xp+1._xp)             *moments(ia,ipi  ,isi,:,:,izi,moment_tlevel) &
                +SQRT(p_xp*ABS(p_xp-1._xp))*moments(ia,ipi-2,isi,:,:,izi,moment_tlevel))
    ENDDO
    CALL kxky_to_real(AA_y,AA_x,local_nky,total_nkx,G_cmpx,&
                      ExB_NL_CORRECTION,ExB_NL_factor,mom_r)
    bracket_sum_r = bracket_sum_r - parnl_psi_coef(ia)*gpsi_r(:,:,in,ia)*mom_r
    ! Nonlinear streaming: parallel gradient of g at fixed mu
    G_cmpx = 0._xp
    DO is = 1,smax+1
      isi  = is + ngj_o2
      s_xp = REAL(is-1,xp)
      DO k = -2,2
        IF(k .EQ. 0) CYCLE ! no central point in the first derivative
        G_cmpx(:,:) = G_cmpx(:,:) + (dnjs(in,ij,is)*inv_deltaz*dz_usu(k)) &
                                    *moments(ia,ipi,isi,:,:,izi+k,moment_tlevel)
      ENDDO
      G_cmpx(:,:) = G_cmpx(:,:) - (dnjs(in,ij,is)*dlnBdz(izi,ieven))*( &
                 (s_xp+1._xp)*moments(ia,ipi,isi  ,:,:,izi,moment_tlevel) &
                        -s_xp*moments(ia,ipi,isi-1,:,:,izi,moment_tlevel))
    ENDDO
    G_cmpx = gradz_coeff(izi,ieven)*G_cmpx
    CALL kxky_to_real(AA_y,AA_x,local_nky,total_nkx,G_cmpx,&
                      ExB_NL_CORRECTION,ExB_NL_factor,mom_r)
    bracket_sum_r = bracket_sum_r - parnl_psi_coef(ia)*kpsi_r(:,:,in,ia)*mom_r
  ENDIF
END SUBROUTINE parnl_add_products

END MODULE nonlinear
