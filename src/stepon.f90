MODULE stepper
   ! One full Runge-Kutta step of the moment hierarchy, and the two building
   ! blocks it is made of (RHS assembly and the closure/ghosts/field update
   ! that brings a state back to consistency). The building blocks are public
   ! so that the adaptive time step module can apply the linear operator of
   ! the code, matrix free, through exactly the same code path as a time step.
   USE prec_const, ONLY: xp, sp
   IMPLICIT NONE
   PRIVATE

   PUBLIC :: stepon, assemble_RHS, close_and_solve_fields

CONTAINS

SUBROUTINE stepon
   !   Advance one time step, (num_step=4 for Runge Kutta 4 scheme)
   USE advance_field_routine, ONLY: advance_time_level, advance_moments
   USE basic,                 ONLY: nlend, chrono_advf, chrono_chck,&
      start_chrono, stop_chrono
   use mpi,                   ONLY: MPI_COMM_WORLD
   USE time_integration,      ONLY: ntimelevel
#ifdef TEST_SVD
   USE CLA,                  ONLY: test_svd,filter_sv_moments_ky_pj
#endif
   USE ExB_shear_flow, ONLY: Update_ExB_shear_flow
   IMPLICIT NONE

   INTEGER :: num_step, ierr

   SUBSTEPS:DO num_step=1,ntimelevel ! eg RK4 compute successively k1, k2, k3, k4
!----- TEST !-----
      ! ! Update the ExB shear flow for the next step
      ! ! This call includes :
      ! !  - the ExB shear value (s(ky)) update for the next time step
      ! !  - the kx grid update
      ! !  - the ExB NL correction factor update (exp(+/- ixkySdts))
      ! !  - (optional) the kernel, poisson op. and ampere op update
      ! CALL Update_ExB_shear_flow(num_step)
!-----END TEST !-----
      !----- BEFORE: All fields+ghosts are updated for step = n
      ! Compute right hand side from current fields
      ! N_rhs(N_n, nadia_n, phi_n, S_n, Tcoll_n)
      CALL assemble_RHS

      ! ---- step n -> n+1 transition
      ! Advance from updatetlevel to updatetlevel+1 (according to num. scheme)
      CALL advance_time_level
      ! ----

      ! Update moments with the hierarchy RHS (step by step)
      ! N_n+1 = N_n + N_rhs(n)
      CALL start_chrono(chrono_advf)
        CALL advance_moments
      CALL stop_chrono(chrono_advf)

      ! Filters of N_n+1 (2/3 rule of nonlinear runs, kx symmetry), before its
      ! closure, ghosts and fields: the z ghosts of a kept mode are copied
      ! (parallel boundary) from another kx, which may be one the filter
      ! zeroes, so filtering afterwards would leave them, and the fields,
      ! those of the unfiltered state (and a restart from the filtered state
      ! would not reproduce the run)
      CALL start_chrono(chrono_chck)
        CALL filter_moments
      CALL stop_chrono(chrono_chck)

      ! Closure, ghosts, fields and EM ghosts of N_n+1
      CALL close_and_solve_fields

      !-  Check before next step
      CALL start_chrono(chrono_chck)
        CALL checkfield_all()
      CALL stop_chrono(chrono_chck)

      !! TEST SINGULAR VALUE DECOMPOSITION
#ifdef TEST_SVD
      ! CALL test_svd
      CALL filter_sv_moments_ky_pj
#endif
      
      IF( nlend ) EXIT ! exit do loop

      ! checkfield_all already reduces the stop flag on every rank.
      ! Subsequent ghost exchanges/FFTs provide their required synchronization.
      !----- AFTER: All fields are updated for step = n+1

   END DO SUBSTEPS

CONTAINS

   !> The filters of the state just advanced (moment_tlevel): the 2/3 rule
   !! of nonlinear runs and the kx symmetry of FORCE_SYMMETRY. Called before
   !! close_and_solve_fields, so that closure, ghosts and fields are those of
   !! the filtered state.
   SUBROUTINE filter_moments
      USE model, ONLY: LINEARITY, FORCE_SYMMETRY
      IMPLICIT NONE
      IF(LINEARITY .NE. 'linear') CALL anti_aliasing    ! ensure 0 mode for 2/3 rule
      IF(FORCE_SYMMETRY)          CALL enforce_symmetry ! Enforcing symmetry on kx = 0 (looks useless)
   END SUBROUTINE filter_moments

   SUBROUTINE checkfield_all ! Check all the fields for inf or nan
      USE utility,ONLY: is_nan, is_inf
      USE fields, ONLY: phi
      USE basic,  ONLY: nlend
      USE MPI
      IMPLICIT NONE
      LOGICAL :: checkf_, mlend
      REAL(sp):: sum_
      INTEGER :: ierr

      mlend=.FALSE.
      IF(.NOT.nlend) THEN
         sum_    = REAL(SUM(ABS(phi)),sp)
         checkf_ = (is_nan(sum_,'phi') .OR. is_inf(sum_,'phi'))
         mlend   = (mlend .or. checkf_)
         CALL MPI_ALLREDUCE(mlend, nlend, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
      ENDIF
   END SUBROUTINE checkfield_all

   SUBROUTINE anti_aliasing
      USE fields, ONLY: moments
      USE time_integration, ONLY: moment_tlevel
      USE grid,   ONLY: local_na,local_np,local_nj,local_nky,local_nkx,local_nz,&
         ngp,ngj,ngz, AA_x, AA_y
      IMPLICIT NONE
      INTEGER :: ia, ip, ij, iky, ikx, iz
      z: DO iz = 1,local_nz+ngz
         kx:DO ikx= 1,local_nkx
            ky:DO iky=1,local_nky
               IF (AA_x(ikx)*AA_y(iky) == 1._xp) CYCLE ky
               j: DO ij=1,local_nj+ngj
                  p: DO ip=1,local_np+ngp
                     a: DO ia=1,local_na
                        moments(ia,ip,ij,iky,ikx,iz,moment_tlevel) =&
                           AA_x(ikx)* AA_y(iky) * moments(ia,ip,ij,iky,ikx,iz,moment_tlevel)
                     ENDDO a
                  ENDDO p
               ENDDO j
            ENDDO ky
         ENDDO kx
      ENDDO z
   END SUBROUTINE anti_aliasing

   SUBROUTINE enforce_symmetry ! Force X(k) = X(N-k)* complex conjugate symmetry
      USE fields, ONLY: phi, psi, dBpar, moments
      USE time_integration, ONLY: moment_tlevel
      USE grid,   ONLY: total_nkx, ikx0,iky0, contains_ky0
      IMPLICIT NONE
      INTEGER :: ikx
      IF ( contains_ky0 ) THEN
         ! moments
         ! z: DO iz = 1,local_nz+ngz
         ! j: DO ij=1,local_nj+ngj
         ! p: DO ip=1,local_np+ngp
         ! a: DO ia=1,local_na
         DO ikx=2,total_nkx/2 !symmetry at ky = 0
            moments(:,:,:,iky0,ikx,:,moment_tlevel) = &
               CONJG(moments(:,:,:,iky0,total_nkx+2-ikx,:,moment_tlevel))
         END DO
         ! must be real at origin and top right
         moments(:,:,:, iky0,ikx0,:,moment_tlevel) = &
            REAL(moments(:,:,:, iky0,ikx0,:,moment_tlevel),xp)
         ! ENDDO a
         ! ENDDO p
         ! ENDDO j
         ! ENDDO z
         ! Phi
         DO ikx=2,total_nkx/2 !symmetry at ky = 0
            phi(iky0,ikx,:) = CONJG(phi(iky0,total_nkx+2-ikx,:))
         END DO
         ! must be real at origin
         phi(iky0,ikx0,:) = REAL(phi(iky0,ikx0,:),xp)
         ! Psi
         DO ikx=2,total_nkx/2 !symmetry at ky = 0
            psi(iky0,ikx,:) = CONJG(psi(iky0,total_nkx+2-ikx,:))
         END DO
         ! must be real at origin
         psi(iky0,ikx0,:) = REAL(psi(iky0,ikx0,:),xp)
         ! dBpar (identically zero when BPAR is off)
         DO ikx=2,total_nkx/2 !symmetry at ky = 0
            dBpar(iky0,ikx,:) = CONJG(dBpar(iky0,total_nkx+2-ikx,:))
         END DO
         dBpar(iky0,ikx0,:) = REAL(dBpar(iky0,ikx0,:),xp)
      ENDIF
   END SUBROUTINE enforce_symmetry

END SUBROUTINE stepon

!!!! Basic structure to simplify stepon
   !> Assemble the right hand side of the moment hierarchy from the state held
   !! in the current time level: moments_rhs(...,updatetlevel) = RHS(N, phi, ...).
   !! With skip_nonlinear the Poisson bracket is left out (Sapj = 0), which
   !! turns the routine into the linear operator of the run whatever LINEARITY
   !! says. Everything else (closure drives, collisions, hyperdiffusion, fields
   !! entering through the non adiabatic moments) stays in.
   SUBROUTINE assemble_RHS(skip_nonlinear)
      USE basic,          ONLY: chrono_mrhs, chrono_sapj, chrono_coll, chrono_grad, chrono_napj, start_chrono, stop_chrono
      USE array,          ONLY: Sapj
      USE moments_eq_rhs, ONLY: compute_moments_eq_rhs
      USE collision,      ONLY: compute_Capj
      USE nonlinear,      ONLY: compute_Sapj
      USE processing,     ONLY: compute_nadiab_moments, compute_interp_z, compute_gradients_z
      IMPLICIT NONE
      LOGICAL, OPTIONAL, INTENT(IN) :: skip_nonlinear
      LOGICAL :: skip_nl
      skip_nl = .FALSE.
      IF (PRESENT(skip_nonlinear)) skip_nl = skip_nonlinear
      ! compute auxiliary non adiabatic moments array
      CALL start_chrono(chrono_napj)
        CALL compute_nadiab_moments
      CALL stop_chrono(chrono_napj)

      ! compute gradients and interp
      CALL start_chrono(chrono_grad)
        CALL compute_gradients_z
        CALL compute_interp_z
      CALL stop_chrono(chrono_grad)

      ! compute nonlinear term ("if linear" is included inside)
      CALL start_chrono(chrono_sapj)
        IF (skip_nl) THEN
          Sapj = 0._xp
        ELSE
          CALL compute_Sapj
        ENDIF
      CALL stop_chrono(chrono_sapj)

      ! compute collision term ("if coll, if nu >0" is included inside)
      CALL start_chrono(chrono_coll)
        CALL compute_Capj
      CALL stop_chrono(chrono_coll)

      ! compute the moments equation rhs
      CALL start_chrono(chrono_mrhs)
        CALL compute_moments_eq_rhs
      CALL stop_chrono(chrono_mrhs)
   END SUBROUTINE assemble_RHS

   !> Bring the current time level to a consistent state: closure of the non
   !! evolved moments, ghost exchange, field solve and EM ghosts. This is what
   !! follows every RK stage update, and what a state must go through before
   !! its RHS can be assembled.
   SUBROUTINE close_and_solve_fields
      USE basic,   ONLY: chrono_pois, chrono_clos, chrono_ghst, start_chrono, stop_chrono
      USE closure, ONLY: apply_closure_model, apply_landau_fluid_closure, hierarchy_closure
      USE ghosts,  ONLY: update_ghosts_moments, update_ghosts_EM
      IMPLICIT NONE
      ! Closure enforcement of moments
      CALL start_chrono(chrono_clos)
        CALL apply_closure_model
      CALL stop_chrono(chrono_clos)

      ! Exchanges the ghosts values of N_n+1
      CALL start_chrono(chrono_ghst)
        CALL update_ghosts_moments
      CALL stop_chrono(chrono_ghst)

      ! Update electrostatic potential phi_n = phi(N_n+1) and potential vect psi
      CALL start_chrono(chrono_pois)
        CALL solve_EM_fields
      CALL stop_chrono(chrono_pois)
      ! Update EM ghosts
      CALL start_chrono(chrono_ghst)
        CALL update_ghosts_EM
      CALL stop_chrono(chrono_ghst)

      ! Landau-fluid closure: the ghost moments are built from the non adiabatic
      ! moments of the new state, hence after the field solve, and need their
      ! own ghost exchange
      IF (hierarchy_closure .EQ. 'landau_fluid') THEN
        CALL start_chrono(chrono_clos)
          CALL apply_landau_fluid_closure
        CALL stop_chrono(chrono_clos)
        CALL start_chrono(chrono_ghst)
          CALL update_ghosts_moments
        CALL stop_chrono(chrono_ghst)
      ENDIF
   END SUBROUTINE close_and_solve_fields

END MODULE stepper
