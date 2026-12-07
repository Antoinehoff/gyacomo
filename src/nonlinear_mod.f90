MODULE nonlinear
  USE array,       ONLY : dnjs, Sapj, kernel, kernel_dB
  USE fourier,     ONLY : bracket_sum_r, bracket_sum_c, planf,&
                          apply_inv_ExB_NL_factor, prepare_bracket_potential, poisson_bracket_cached
  USE fields,      ONLY : phi, psi, dBpar, moments
  USE grid,        ONLY : local_na, &
                         local_np,ngp_o2,parray,pmax,&
                         local_nj,ngj_o2,jarray,jmax, local_nj_offset,&
                         kyarray, AA_y, local_nky, inv_Ny,&
                         total_nkx,kxarray, AA_x, inv_Nx,local_nx, Ny, &
                         local_nz,ngz_o2,zarray,nzgrid, deltakx, deltaky, iky0, contains_kx0, contains_ky0
  USE model,       ONLY : LINEARITY, EM, BPAR, ikxZF, ZFrate, ZF_ONLY, ExB_NL_CORRECTION
  USE closure,     ONLY : evolve_mom, nmaxarray, smaxarray
  USE prec_const,  ONLY : xp, imagu
  USE species,     ONLY : sqrt_tau_o_sigma, tau_q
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
  PUBLIC  :: compute_Sapj, nonlinear_init

CONTAINS

SUBROUTINE nonlinear_init
  IMPLICIT NONE
  ALLOCATE( F_cmpx(local_nky,total_nkx))
  ALLOCATE( G_cmpx(local_nky,total_nkx))
  IF (LINEARITY == 'nonlinear') THEN
    ALLOCATE(potential_dx(Ny,local_nx,MAXVAL(nmaxarray)+1,nzgrid,local_na,1+MERGE(1,0,EM)))
    ALLOCATE(potential_dy, MOLD=potential_dx)
    ALLOCATE(potential_ready(MAXVAL(nmaxarray)+1,nzgrid,local_na))
  ENDIF
  inv_kx_ZF = ikxZF/deltakx
END SUBROUTINE nonlinear_init

SUBROUTINE compute_Sapj
  IMPLICIT NONE
  ! This routine is meant to compute the non linear term for each specie and degree
  !! In real space Sapj ~ b*(grad(phi) x grad(g)) which in moments in fourier becomes
  !! Sapj = Sum_n (ikx Kn phi)#(iky Sum_s d_njs Naps) - (iky Kn phi)#(ikx Sum_s d_njs Naps)
  !! where # denotes the convolution. The bounds of the n and s sums are set by the
  !! nonlinear closure (nmaxarray, smaxarray in closure_mod).
  SELECT CASE(LINEARITY)
    CASE ('nonlinear')
      CALL compute_nonlinear
    CASE ('linear')
      Sapj = 0._xp
    CASE DEFAULT
      ERROR STOP '>> ERROR << Linearity not recognized '
  END SELECT
END SUBROUTINE compute_Sapj

! Compute the poisson bracket {F,G}
SUBROUTINE compute_nonlinear
  IMPLICIT NONE
  INTEGER :: iz,ij,ip,eo,ia,ikx,iky,izi,ipi,iji,ini,isi
  INTEGER :: ikxExBp, ikxExBn ! Negative and positive ExB flow indices
  ! COMPLEX(xp), DIMENSION(Ny/2+1,local_nx) :: invinvfactor ! TEST
  z:DO iz = 1,local_nz
    izi = iz + ngz_o2
    potential_ready = .FALSE.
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

END MODULE nonlinear
