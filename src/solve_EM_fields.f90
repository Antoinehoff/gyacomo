SUBROUTINE solve_EM_fields
  ! Solve Poisson and Ampere equations
  USE model, ONLY : beta, BPAR
  USE basic
  USE prec_const
  IMPLICIT NONE

  IF(BPAR) THEN
    CALL poisson_bpar ! phi and dBpar together (coupled through the kernels)
  ELSE
    CALL poisson
  ENDIF

  IF(beta .GT. 0._xp) &
  CALL ampere

CONTAINS

  SUBROUTINE poisson
    ! Solve poisson equation to get phi
    USE time_integration, ONLY: moment_tlevel
    USE array,            ONLY: kernel, inv_poisson_op, inv_poisson_op_fsa
    USE fields,           ONLY: phi, moments
    USE grid,             ONLY: local_na, local_nky, local_nkx, local_nz,ngz,ngz_o2, SOLVE_POISSON,&
                                kyarray, contains_kx0, contains_ky0,ikx0,iky0, zweights_SR, ieven,&
                                ip0, total_nj, ngj_o2
    USE calculus,         ONLY: simpson_rule_z
    USE parallel,         ONLY: manual_3D_bcast
    USE model,            ONLY: ADIAB_E, ADIAB_I, q_i, tau_i
    use species,          ONLY: q
    USE processing,       ONLY: compute_density
    USE geometry,         ONLY: iInt_Jacobian, Jacobian
    IMPLICIT NONE

    INTEGER     :: ij, ia, ikx, iky, iz, izi, iji
    COMPLEX(xp) :: fsa_phi, intf_   ! flux surface averaged phi of the mode
    COMPLEX(xp), DIMENSION(local_nz) :: rho, integrant  ! charge density q_a n_a and aux var
    !! Poisson can be solved only for process containng p=0
    IF ( SOLVE_POISSON ) THEN
        x:DO ikx = 1,local_nkx
          y:DO iky = 1,local_nky
            !!!!!!!!!!!!!!! Compute particle charge density q_a n_a for each evolved species
            DO iz = 1,local_nz
              izi = iz+ngz_o2
              rho(iz) = 0._xp
              DO ij = 1,total_nj
                iji = ij+ngj_o2
                DO ia = 1,local_na
                  rho(iz) = rho(iz) + q(ia)*kernel(ia,iji,iky,ikx,izi,ieven)&
                              *moments(ia,ip0,iji,iky,ikx,izi,moment_tlevel)
                END DO
              END DO
            END DO
            !!!!!!!!!!!!!!! adiabatic ion model
            ! Candy et al. 2007, rho_i = -q_i/tau_i phi
            IF (ADIAB_I) THEN
              ! No ion contribution
            ENDIF

            !!!!!!!!!!!!!!! Inverting the poisson equation
            ! Quasineutrality reads rho = P phi (+ phi - <phi> with adiabatic
            ! electrons), P the polarisation and <.> the flux surface average.
            ! inv_poisson_op = 1/(P+1) carries the +1 of the adiabatic electrons.
            IF (ADIAB_E .AND. (kyarray(iky).EQ.0._xp)) THEN
              ! The ky = 0 modes are the only ones with <phi> /= 0. The exact
              ! solution of (P+1) phi = rho + <phi> is phi = phi0 + <phi>/(P+1)
              ! with phi0 = rho/(P+1), and averaging gives the closed form
              !   <phi> = <phi0> / (1 - <1/(P+1)>)       (<1/(P+1)> = inv_poisson_op_fsa)
              ! so that no iteration is needed. (The old <phi> = <rho/P> was
              ! exact only for a z-independent polarisation.)
              DO iz = 1,local_nz
                izi = iz+ngz_o2
                phi(iky,ikx,izi) = inv_poisson_op(iky,ikx,iz)*rho(iz)
                integrant(iz)    = Jacobian(izi,ieven)*phi(iky,ikx,izi)
              ENDDO
              CALL simpson_rule_z(local_nz,zweights_SR,integrant,intf_)
              fsa_phi = intf_*iInt_Jacobian/(1._xp - inv_poisson_op_fsa(ikx))
              DO iz = 1,local_nz
                izi = iz+ngz_o2
                phi(iky,ikx,izi) = phi(iky,ikx,izi) + fsa_phi*inv_poisson_op(iky,ikx,iz)
              ENDDO
            ELSE
              DO iz = 1,local_nz
                izi = iz+ngz_o2
                phi(iky,ikx,izi) = inv_poisson_op(iky,ikx,iz)*rho(iz)
              ENDDO
            ENDIF
          ENDDO y
        ENDDO x
      ! Cancel origin singularity
      IF (contains_kx0 .AND. contains_ky0) phi(iky0,ikx0,:) = 0._xp
    ENDIF
    ! Transfer phi to all the others process along p
    CALL manual_3D_bcast(phi,local_nky,local_nkx,local_nz+ngz)
  END SUBROUTINE poisson

  SUBROUTINE poisson_bpar
    ! Solve the coupled quasineutrality / perpendicular pressure balance
    ! system for phi and dBpar (see evaluate_bpar_op for the operator):
    !   phi   = bp_phi_rho*rho + bp_xcoupl*pperp
    !   dBpar = bp_xcoupl*rho  + bp_dB_pp*pperp
    ! with rho = sum_a q_a sum_j K_j N_a^{0j}, pperp = sum_a tau_a sum_j K'_j N_a^{0j}.
    ! Both sources need p = 0 only, so like Poisson it is solved where
    ! SOLVE_POISSON holds and broadcast along p. The adiabatic electron model is
    ! refused with BPAR (model_readinputs); adiabatic ions have no h, hence no
    ! pressure, and sit in the operator only.
    USE time_integration, ONLY: moment_tlevel
    USE array,            ONLY: kernel, kernel_dB, bp_phi_rho, bp_xcoupl, bp_dB_pp
    USE fields,           ONLY: phi, dBpar, moments
    USE grid,             ONLY: local_na, local_nky, local_nkx, local_nz,ngz,ngz_o2, SOLVE_POISSON,&
                                contains_kx0, contains_ky0,ikx0,iky0, ieven,&
                                ip0, total_nj, ngj_o2
    USE parallel,         ONLY: manual_3D_bcast
    USE species,          ONLY: q, tau
    IMPLICIT NONE
    INTEGER     :: ij, ia, ikx, iky, iz, izi, iji
    COMPLEX(xp) :: rho, pperp, Napj
    IF ( SOLVE_POISSON ) THEN
      z:DO iz = 1,local_nz
        izi = iz+ngz_o2
        x:DO ikx = 1,local_nkx
          y:DO iky = 1,local_nky
            rho = 0._xp; pperp = 0._xp
            DO ij = 1,total_nj
              iji = ij+ngj_o2
              DO ia = 1,local_na
                Napj  = moments(ia,ip0,iji,iky,ikx,izi,moment_tlevel)
                rho   = rho   +   q(ia)*kernel   (ia,iji,iky,ikx,izi,ieven)*Napj
                pperp = pperp + tau(ia)*kernel_dB(ia,iji,iky,ikx,izi,ieven)*Napj
              ENDDO
            ENDDO
            phi  (iky,ikx,izi) = bp_phi_rho(iky,ikx,iz)*rho + bp_xcoupl(iky,ikx,iz)*pperp
            dBpar(iky,ikx,izi) = bp_xcoupl (iky,ikx,iz)*rho + bp_dB_pp (iky,ikx,iz)*pperp
          ENDDO y
        ENDDO x
      ENDDO z
      ! Cancel origin singularity
      IF (contains_kx0 .AND. contains_ky0) THEN
        phi  (iky0,ikx0,:) = 0._xp
        dBpar(iky0,ikx0,:) = 0._xp
      ENDIF
    ENDIF
    ! Transfer the fields to all the others process along p
    CALL manual_3D_bcast(phi,  local_nky,local_nkx,local_nz+ngz)
    CALL manual_3D_bcast(dBpar,local_nky,local_nkx,local_nz+ngz)
  END SUBROUTINE poisson_bpar

  SUBROUTINE ampere
    ! Solve ampere equation to get psi
    USE time_integration, ONLY: moment_tlevel
    USE array,            ONLY: kernel, inv_ampere_op
    USE fields,           ONLY: moments, psi
    USE grid,             ONLY: local_na, local_nky, local_nkx, local_nz,ngz,ngz_o2, SOLVE_AMPERE,&
                                contains_kx0, contains_ky0,ikx0,iky0, iodd,&
                                ip1, total_nj, ngj_o2
    USE parallel,         ONLY: manual_3D_bcast
    use species,          ONLY: sqrt_tau_o_sigma, q
    use model,            ONLY: beta
    IMPLICIT NONE
    COMPLEX(xp) :: j_a ! current density
    INTEGER     :: ij, ia, ikx, iky, iz, iji, izi
    !! Ampere can be solved only with beta > 0 and for process containng p=1 moments
    IF ( SOLVE_AMPERE ) THEN
      z:DO iz = 1,local_nz
      izi = iz+ngz_o2
        x:DO ikx = 1,local_nkx
          y:DO iky = 1,local_nky
          !!!!!!!!!!!!!!! compute current density contribution "j_a = q_a u_a" for each species
          j_a = 0._xp
          n:DO ij=1,total_nj
          iji = ij+ngj_o2
            a:DO ia = 1,local_na
            j_a = j_a &
              +q(ia)*sqrt_tau_o_sigma(ia)*kernel(ia,iji,iky,ikx,izi,iodd)*moments(ia,ip1,iji,iky,ikx,izi,moment_tlevel)
            ENDDO a
          ENDDO n
          !!!!!!!!!!!!!!! Inverting the Ampere equation
          psi(iky,ikx,iz+ngz_o2) = beta*inv_ampere_op(iky,ikx,iz)*j_a
          ENDDO y
        ENDDO x
      ENDDO z
    ENDIF
    ! Cancel origin singularity
    IF (contains_kx0 .AND. contains_ky0) psi(iky0,ikx0,:) = 0._xp
    ! Transfer phi to all the others process along p
    CALL manual_3D_bcast(psi,local_nky,local_nkx,local_nz+ngz)
  END SUBROUTINE ampere

END SUBROUTINE solve_EM_fields
