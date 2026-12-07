MODULE processing
   USE prec_const,  ONLY: xp, imagu, SQRT2, SQRT3, onetwelfth, twothird
   USE grid,        ONLY: &
      local_na, local_np, local_nj, local_nky, local_nkx, local_nz, &
      ngz, ngj, ngp, ngz_o2, ngp_o2, ngj_o2, nzgrid, &
      parray,pmax,ip0, iodd, ieven, total_nz, &
      CONTAINSp0,ip1,CONTAINSp1,ip2,CONTAINSp2,ip3,CONTAINSp3,&
      jarray,jmax,ij0,&
      kyarray, AA_y,&
      kxarray, AA_x,&
      zarray, zweights_SR, ieven, iodd, inv_deltaz,&
      kroneck_p0, kroneck_p1
   USE fields,           ONLY: moments, phi, psi, dBpar
   USE array,            ONLY : kernel, kernel_dB, nadiab_moments, &
      ddz_napj, ddzND_Napj, interp_napj, gk_moms
   USE geometry,         ONLY: Jacobian, iInt_Jacobian, hatB, dlnBdz
   USE time_integration, ONLY: moment_tlevel
   USE calculus,         ONLY: simpson_rule_z, grad_z, grad_z_5D, grad_z2, grad_z4, grad_z4_5D, grad_z2_5D, interp_z
   USE model,            ONLY: EM, beta, BPAR, HDz_h, N_HDz, CONS_DZ
   USE species,          ONLY: tau,q_tau,tau_q,q_o_sqrt_tau_sigma,sqrt_tau_o_sigma
   USE parallel,         ONLY: num_procs_ky, rank_ky, comm_ky
   USE mpi
   implicit none

   REAL(xp), PUBLIC, ALLOCATABLE, DIMENSION(:), PROTECTED :: pflux_x, gflux_x
   REAL(xp), PUBLIC, ALLOCATABLE, DIMENSION(:), PROTECTED :: hflux_x
   INTEGER :: ierr
   ! Weights of the free energy conserving z derivative (CONS_DZ), see compute_gradients_z
   REAL(xp), ALLOCATABLE, DIMENSION(:) :: cdz_inv_sqrtB   ! 1/sqrt(hatB), z ghosts included
   REAL(xp), ALLOCATABLE, DIMENSION(:) :: cdz_sqrtB       ! sqrt(hatB), interior points
   REAL(xp), ALLOCATABLE, DIMENSION(:) :: cdz_half_dlnBdz ! dlnBdz/2,   interior points
   COMPLEX(xp), ALLOCATABLE, DIMENSION(:,:,:,:,:,:) :: cdz_scaled ! nadiab_moments/sqrt(hatB), collocated fast path
   PUBLIC :: init_process
   PUBLIC :: compute_nadiab_moments, compute_gradients_z, compute_interp_z
   PUBLIC :: compute_gk_moments
   !> Components of gk_moms(ia, :, ky, kx, z): Gkeyll's gk moments of species ia
   INTEGER, PARAMETER, PUBLIC :: GKM_M0 = 1, GKM_M1 = 2, GKM_M2PAR = 3, GKM_M2PERP = 4, &
                                 GKM_M3PAR = 5, GKM_M3PERP = 6, GKM_N = 6
   PUBLIC :: compute_radial_transport
   PUBLIC :: compute_radial_heatflux
   PUBLIC :: compute_Napjz_spectrum
CONTAINS

   SUBROUTINE init_process
      USE grid,       ONLY: local_na
      IMPLICIT NONE
      ALLOCATE( pflux_x(local_na))
      ALLOCATE( gflux_x(local_na))
      ALLOCATE( hflux_x(local_na))
   END SUBROUTINE init_process
   
!------------------------------ HIGH FREQUENCY ROUTINES -------------
! The following routines (nadiab computing, interp and grads) must be
! as fast as possible since they are called every RK step
   ! evaluate the non-adiabatique ion moments
   !
   ! n_{pi} = N^{pj} + q/tau kernel(j) phi delta_p0 + kernel_dB(j) dBpar delta_p0
   !                 - q/(sqrt(tau) sigma) kernel(j) psi delta_p1
   !
   SUBROUTINE compute_nadiab_moments
      IMPLICIT NONE
      INTEGER :: ia,ij
      !non adiab moments
      ! default : same as moments
      nadiab_moments(:,:,:,:,:,:) = moments(:,:,:,:,:,:,moment_tlevel)
      ! add phi and psi contribution
      IF (CONTAINSp0) THEN
         DO ij=1,local_nj+ngj
         DO ia = 1,local_na
            nadiab_moments(ia,ip0,ij,:,:,:) = moments(ia,ip0,ij,:,:,:,moment_tlevel) &
            +q_tau(ia)*kernel(ia,ij,:,:,:,ieven)*phi(:,:,:)
         ENDDO
         ENDDO
         ! delta B_par: (q/tau)(tau/q) x 2J1/l dBpar -> no species factor
         IF (BPAR) THEN
            DO ij=1,local_nj+ngj
            DO ia = 1,local_na
               nadiab_moments(ia,ip0,ij,:,:,:) = nadiab_moments(ia,ip0,ij,:,:,:) &
               +kernel_dB(ia,ij,:,:,:,ieven)*dBpar(:,:,:)
            ENDDO
            ENDDO
         ENDIF
      ENDIF
      IF (CONTAINSp1 .AND. (beta .GT. 0)) THEN
         DO ij=1,local_nj+ngj
         DO ia = 1,local_na
            nadiab_moments(ia,ip1,ij,:,:,:) = moments(ia,ip1,ij,:,:,:,moment_tlevel) &
               -q_o_sqrt_tau_sigma(ia)*kernel(ia,ij,:,:,:,iodd)*psi(:,:,:)
         ENDDO 
         ENDDO
      ENDIF
   END SUBROUTINE compute_nadiab_moments

   ! ! z grid gradients
   !
   ! Parallel streaming and mirror force must cancel in the free energy budget:
   ! with w = J gradz_coeff = 1/hatB, sum_z w n^p* dz n^{p+1} + c.c. has to be
   ! minus sum_z w dlnBdz n^p* n^{p+1}, the on-site term the mirror and trapping
   ! coefficients leave. A centred difference gives that only for parallel
   ! scales it resolves: near the grid scale the product rule fails, the two no
   ! longer cancel and the linear operator, though it has no drive, grows modes
   ! (seen at ky = 0 and large kx, where the magnetic drift localises them in z).
   ! With CONS_DZ the derivative is taken as
   !   dz n = sqrt(hatB) dz( n/sqrt(hatB) ) + (1/2) dlnBdz n,
   ! the same operator to the order of the stencil, whose first part is exactly
   ! antisymmetric in the w weighted sum and whose second part is on-site like
   ! the mirror term, so the cancellation holds at every parallel wavelength
   ! (exactly when hatB is periodic along the flux tube). Collocated grid only.
   SUBROUTINE compute_gradients_z
      IMPLICIT NONE
      INTEGER :: eo, p_int, ia,ip,ij,iky,ikx,iz
      COMPLEX(xp), DIMENSION(local_nz+ngz) :: f_in
      COMPLEX(xp), DIMENSION(local_nz)     :: f_out
   IF(CONS_DZ .AND. (.NOT. ALLOCATED(cdz_sqrtB))) THEN
      ALLOCATE(cdz_inv_sqrtB(local_nz+ngz), cdz_sqrtB(local_nz), cdz_half_dlnBdz(local_nz))
      cdz_inv_sqrtB   = 1._xp/SQRT(hatB(:,ieven))
      cdz_sqrtB       = SQRT(hatB((1+ngz_o2):(local_nz+ngz_o2),ieven))
      cdz_half_dlnBdz = 0.5_xp*dlnBdz((1+ngz_o2):(local_nz+ngz_o2),ieven)
   ENDIF
   IF(total_nz .GT. 4 .AND. nzgrid == 1) THEN
      ! Stream through contiguous (species,p,j,ky,kx) planes instead of
      ! gathering and scattering a strided z column for every moment.
      ! Same operations, in the same order, as the column loop below.
      IF (CONS_DZ) THEN
         IF (.NOT. ALLOCATED(cdz_scaled)) ALLOCATE(cdz_scaled, MOLD=nadiab_moments)
         DO iz = 1,local_nz+ngz
            cdz_scaled(:,:,:,:,:,iz) = nadiab_moments(:,:,:,:,:,iz)*cdz_inv_sqrtB(iz)
         ENDDO
         CALL grad_z_5D(local_nz,ngz,inv_deltaz,cdz_scaled,ddz_napj)
         DO iz = 1,local_nz
            ddz_napj(:,:,:,:,:,iz) = cdz_sqrtB(iz)*ddz_napj(:,:,:,:,:,iz) &
               + cdz_half_dlnBdz(iz)*nadiab_moments(:,:,:,:,:,iz+ngz_o2)
         ENDDO
      ELSE
         CALL grad_z_5D(local_nz,ngz,inv_deltaz,nadiab_moments,ddz_napj)
      ENDIF
      IF (HDz_h) THEN
         IF (N_HDz == 2) CALL grad_z2_5D(local_nz,ngz,inv_deltaz,nadiab_moments,ddzND_napj)
         IF (N_HDz == 4) CALL grad_z4_5D(local_nz,ngz,inv_deltaz,nadiab_moments,ddzND_napj)
      ELSE
         IF (N_HDz == 2) CALL grad_z2_5D(local_nz,ngz,inv_deltaz,moments(:,:,:,:,:,:,moment_tlevel),ddzND_napj)
         IF (N_HDz == 4) CALL grad_z4_5D(local_nz,ngz,inv_deltaz,moments(:,:,:,:,:,:,moment_tlevel),ddzND_napj)
      ENDIF
   ELSEIF(total_nz .GT. 4) THEN
      DO ikx = 1,local_nkx
      DO iky = 1,local_nky
      DO ij = 1,local_nj+ngj
      DO ip = 1,local_np+ngp
      DO ia = 1,local_na
         IF(nzgrid .GT. 1) THEN
            p_int = parray(ip)
            eo    = MODULO(p_int,2)+1 ! Indicates if we are on even or odd z grid
         ELSE
            eo = 0
         ENDIF
         ! Compute z first derivative
         IF (CONS_DZ) THEN
            f_in = nadiab_moments(ia,ip,ij,iky,ikx,:)*cdz_inv_sqrtB
            CALL   grad_z(eo,local_nz,ngz,inv_deltaz,f_in,f_out)
            ddz_napj(ia,ip,ij,iky,ikx,:) = cdz_sqrtB*f_out &
               + cdz_half_dlnBdz*nadiab_moments(ia,ip,ij,iky,ikx,(1+ngz_o2):(local_nz+ngz_o2))
         ELSE
            f_in = nadiab_moments(ia,ip,ij,iky,ikx,:)
            CALL   grad_z(eo,local_nz,ngz,inv_deltaz,f_in,f_out)
            ddz_napj(ia,ip,ij,iky,ikx,:) = f_out
         ENDIF
         ! Parallel numerical diffusion
         IF (HDz_h) THEN ! Do we apply diffusion on f or h ?
            f_in = nadiab_moments(ia,ip,ij,iky,ikx,:)
         ELSE
            f_in = moments(ia,ip,ij,iky,ikx,:,moment_tlevel)
         ENDIF
         SELECT CASE(N_HDz) ! order of diffusion
         CASE(2)
            CALL  grad_z2(local_nz,ngz,inv_deltaz,f_in,f_out)
         CASE(4)
            CALL  grad_z4(local_nz,ngz,inv_deltaz,f_in,f_out)
         END SELECT
         ! get output
         ddzND_Napj(ia,ip,ij,iky,ikx,:) = f_out
      ENDDO
      ENDDO
      ENDDO
      ENDDO
      ENDDO
   ELSE ! 2D Z-pinch
      ddz_napj   = 0._xp
      ddzND_Napj = 0._xp
   ENDIF
   END SUBROUTINE compute_gradients_z

      ! z grid interpolation
   SUBROUTINE compute_interp_z
      IMPLICIT NONE
      INTEGER :: eo, p_int, ia,ip,ij,iky,ikx,iz
      COMPLEX(xp), DIMENSION(local_nz+ngz) :: f_in
      COMPLEX(xp), DIMENSION(local_nz)     :: f_out
      IF(nzgrid .GT. 1) THEN
         DO ikx = 1,local_nkx
         DO iky = 1,local_nky
         DO ij = 1,local_nj+ngj
         DO ip = 1,local_np+ngp
         DO ia = 1,local_na
            p_int = parray(ip)
            eo    = MODULO(p_int,2)+1 ! same direction as the z derivative in compute_gradients_z
            ! Compute even odd grids interpolation
            f_in = nadiab_moments(ia,ip,ij,iky,ikx,:)
            CALL interp_z(eo,local_nz,ngz,f_in,f_out)
            DO iz = 1,local_nz
               interp_napj(ia,ip,ij,iky,ikx,iz) = f_out(iz)
            ENDDO
         ENDDO
         ENDDO
         ENDDO
         ENDDO
         ENDDO
      ! For nzgrid=1, memory associates interp_napj with the interior of nadiab_moments.
      ENDIF
   END SUBROUTINE compute_interp_z

   !--------------------- LOW FREQUENCY PROCESSING ROUTINES -------------------!
   ! The following routines are called by the diagnose routine every nsave3D steps 
   ! (does not need to be optimized)
   ! 1D diagnostic to compute the average radial particle transport <n_a v_ExB_x>_xyz
   SUBROUTINE compute_radial_transport
      IMPLICIT NONE
      COMPLEX(xp) :: pflux_local, gflux_local, integral
      REAL(xp)    :: buffer(2)
      INTEGER     :: i_, root, iky, ikx, ia, iz, in, izi, ini
      COMPLEX(xp), DIMENSION(local_nz) :: integrant
      DO ia = 1,local_na
         pflux_local = 0._xp ! particle flux
         gflux_local = 0._xp ! gyrocenter flux
         integrant   = 0._xp ! auxiliary variable for z integration
         !!---------- Gyro center flux (drift kinetic) ------------
         ! Electrostatic part
         IF(CONTAINSp0) THEN
            DO iz = 1,local_nz
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
               integrant(iz) = integrant(iz) &
               +Jacobian(izi,ieven)*moments(ia,ip0,ij0,iky,ikx,izi,moment_tlevel)&
               *imagu*kyarray(iky)*CONJG(phi(iky,ikx,izi))
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         ! Electromagnetic part
         IF( EM .AND. CONTAINSp1 ) THEN
            DO iz = 1,local_nz ! we take interior points only
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
               integrant(iz) = integrant(iz)&
                  -Jacobian(izi,iodd)*sqrt_tau_o_sigma(ia)*moments(ia,ip1,ij0,iky,ikx,izi,moment_tlevel)&
                  *imagu*kyarray(iky)*CONJG(psi(iky,ikx,izi))
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         ! delta B_par part: drift from (tau/q) x dBpar with x = L_0 - L_1 (drift kinetic)
         IF( BPAR .AND. CONTAINSp0 ) THEN
            DO iz = 1,local_nz
            izi = iz + ngz_o2
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
               integrant(iz) = integrant(iz) &
               +Jacobian(izi,ieven)*tau_q(ia)*(moments(ia,ip0,ij0  ,iky,ikx,izi,moment_tlevel)&
                                              -moments(ia,ip0,ij0+1,iky,ikx,izi,moment_tlevel))&
               *imagu*kyarray(iky)*CONJG(dBpar(iky,ikx,izi))
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         ! Integrate over z
         call simpson_rule_z(local_nz,zweights_SR,integrant,integral)
         ! Get process local gyrocenter flux with a factor two to account for the negative ky modes
         gflux_local = 2._xp*integral*iInt_Jacobian
         !
         !!---------- Particle flux (gyrokinetic) ------------
         integrant   = 0._xp ! reset auxiliary variable
         ! Electrostatic part
         IF(CONTAINSp0) THEN
            DO iz = 1,local_nz ! we take interior points only
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
            DO in = 1, local_nj
            ini = in + ngj_o2 !interior index for ghosted arrays
               integrant(iz) = integrant(iz)+ &
                  Jacobian(izi,ieven)*moments(ia,ip0,ini,iky,ikx,izi,moment_tlevel)&
                  *imagu*kyarray(iky)*kernel(ia,ini,iky,ikx,izi,ieven)*CONJG(phi(iky,ikx,izi))
            ENDDO
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         ! Electromagnetic part
         IF( EM .AND. CONTAINSp1 ) THEN
            DO iz = 1,local_nz ! we take interior points only
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
            DO in = 1, local_nj
            ini = in + ngj_o2 !interior index for ghosted arrays
                  integrant(iz) = integrant(iz) - &
                  Jacobian(izi,iodd)*sqrt_tau_o_sigma(ia)*moments(ia,ip1,ini,iky,ikx,izi,moment_tlevel)&
                  *imagu*kyarray(iky)*kernel(ia,ini,iky,ikx,izi,iodd)*CONJG(psi(iky,ikx,izi))
            ENDDO
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         ! delta B_par part: drift from (tau/q) x 2J1/l dBpar = (tau/q) sum_j K'_j L_j dBpar
         IF( BPAR .AND. CONTAINSp0 ) THEN
            DO iz = 1,local_nz ! we take interior points only
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
            DO in = 1, local_nj
            ini = in + ngj_o2 !interior index for ghosted arrays
               integrant(iz) = integrant(iz) + &
                  Jacobian(izi,ieven)*tau_q(ia)*moments(ia,ip0,ini,iky,ikx,izi,moment_tlevel)&
                  *imagu*kyarray(iky)*kernel_dB(ia,ini,iky,ikx,izi,ieven)*CONJG(dBpar(iky,ikx,izi))
            ENDDO
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         ! Integrate over z
         call simpson_rule_z(local_nz,zweights_SR,integrant,integral)
         ! Get process local particle flux with a factor two to account for the negative ky modes
         pflux_local = 2._xp*integral*iInt_Jacobian
         !!!!---------- Sum over all processes ----------
         buffer(1) = REAL(gflux_local,xp)
         buffer(2) = REAL(pflux_local,xp)
         root = 0
         !Gather manually among the rank_p=0 processes and perform the sum
         gflux_x(ia) = 0
         pflux_x(ia) = 0
         IF (num_procs_ky .GT. 1) THEN
            !! Everyone sends its local_sum to root = 0
            IF (rank_ky .NE. root) THEN
               CALL MPI_SEND(buffer, 2 , MPI_DOUBLE_PRECISION, root, 1234, comm_ky, ierr)
            ELSE
               ! Recieve from all the other processes
               DO i_ = 0,num_procs_ky-1
                  IF (i_ .NE. rank_ky) &
                     CALL MPI_RECV(buffer, 2 , MPI_DOUBLE_PRECISION, i_, 1234, comm_ky, MPI_STATUS_IGNORE, ierr)
                  gflux_x(ia) = gflux_x(ia) + buffer(1)
                  pflux_x(ia) = pflux_x(ia) + buffer(2)
               ENDDO
            ENDIF
         ELSE
            gflux_x(ia) = REAL(gflux_local,xp)
            pflux_x(ia) = REAL(pflux_local,xp)
         ENDIF
      ENDDO
   END SUBROUTINE compute_radial_transport

! 1D diagnostic to compute the average radial particle heatflux <T_i v_ExB_x>_xyz
   SUBROUTINE compute_radial_heatflux
      IMPLICIT NONE
      COMPLEX(xp) :: hflux_local, integral
      REAL(xp)    :: buffer(2), n_xp
      INTEGER     :: i_, root, in, ia, iky, ikx, iz, izi, ini
      COMPLEX(xp), DIMENSION(local_nz) :: integrant        ! charge density q_a n_a
      DO ia = 1,local_na
         hflux_local = 0._xp ! heat flux
         integrant   = 0._xp ! z integration auxiliary variable
         !!----------------ELECTROSTATIC CONTRIBUTION---------------------------
         IF(CONTAINSp0 .AND. CONTAINSp2) THEN
            ! Loop to compute gamma_kx = sum_ky sum_j -i k_z Kernel_j Na00 * phi
            DO iz = 1,local_nz ! we take interior points only
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
            DO in = 1, local_nj
            ini  = in+ngj_o2 !interior index for ghosted arrays
            n_xp = jarray(ini)
               integrant(iz) = integrant(iz) &
                  -Jacobian(izi,ieven)*tau(ia)*imagu*kyarray(iky)*phi(iky,ikx,izi)&
                  *kernel(ia,ini,iky,ikx,izi,ieven)*CONJG(&
                              0.5_xp*SQRT2*moments(ia,ip2,ini  ,iky,ikx,izi,moment_tlevel)&
                    +(2._xp*n_xp + 1.5_xp)*moments(ia,ip0,ini  ,iky,ikx,izi,moment_tlevel)&
                             -(n_xp+1._xp)*moments(ia,ip0,ini+1,iky,ikx,izi,moment_tlevel)&
                                     -n_xp*moments(ia,ip0,ini-1,iky,ikx,izi,moment_tlevel))
            ENDDO
            ENDDO
            ENDDO
            ENDDO
         ELSEIF(CONTAINSp0) THEN
            ERROR STOP "Degrees p=0 and p=2 should be owned by the same process"
         ENDIF
         !!----------------DELTA B_PAR CONTRIBUTION-----------------------------
         ! same as the electrostatic block with phi K_j -> (tau/q) dBpar K'_j
         IF(BPAR .AND. CONTAINSp0 .AND. CONTAINSp2) THEN
            DO iz = 1,local_nz ! we take interior points only
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
            DO in = 1, local_nj
            ini  = in+ngj_o2 !interior index for ghosted arrays
            n_xp = jarray(ini)
               integrant(iz) = integrant(iz) &
                  -Jacobian(izi,ieven)*tau(ia)*imagu*kyarray(iky)*tau_q(ia)*dBpar(iky,ikx,izi)&
                  *kernel_dB(ia,ini,iky,ikx,izi,ieven)*CONJG(&
                              0.5_xp*SQRT2*moments(ia,ip2,ini  ,iky,ikx,izi,moment_tlevel)&
                    +(2._xp*n_xp + 1.5_xp)*moments(ia,ip0,ini  ,iky,ikx,izi,moment_tlevel)&
                             -(n_xp+1._xp)*moments(ia,ip0,ini+1,iky,ikx,izi,moment_tlevel)&
                                     -n_xp*moments(ia,ip0,ini-1,iky,ikx,izi,moment_tlevel))
            ENDDO
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         IF(EM .AND. CONTAINSp1 .AND. CONTAINSp3) THEN
            !!----------------ELECTROMAGNETIC CONTRIBUTION--------------------
            DO iz  = 1,local_nz
            izi = iz + ngz_o2 !interior index for ghosted arrays
            DO ikx = 1,local_nkx
            DO iky = 1,local_nky
            DO in = 1, local_nj
            ini = in + ngj_o2 !interior index for ghosted arrays
            n_xp = jarray(ini)
               integrant(iz) = integrant(iz) &
                     +Jacobian(izi,iodd)*tau(ia)*sqrt_tau_o_sigma(ia)*imagu*kyarray(iky)*CONJG(psi(iky,ikx,izi))&
                  *kernel(ia,ini,iky,ikx,izi,iodd)*(&
                   0.5_xp*SQRT2*SQRT3*moments(ia,ip3,ini  ,iky,ikx,izi,moment_tlevel)&
                              +1.5_xp*moments(ia,ip1,ini  ,iky,ikx,izi,moment_tlevel)&
                  +(2._xp*n_xp+1._xp)*moments(ia,ip1,ini  ,iky,ikx,izi,moment_tlevel)&
                        -(n_xp+1._xp)*moments(ia,ip1,ini+1,iky,ikx,izi,moment_tlevel)&
                                -n_xp*moments(ia,ip1,ini-1,iky,ikx,izi,moment_tlevel))
            ENDDO
            ENDDO
            ENDDO
            ENDDO
         ENDIF
         ! Add polarisation contribution
         ! integrant(iz) = integrant(iz) + tau_i*imagu*ky_&
         ! *CONJG(phi(iky,ikx,iz))*phi(iky,ikx,iz) * HF_phi_correction_operator(iky,ikx,iz)
         ! Integrate over z
         call simpson_rule_z(local_nz,zweights_SR,integrant,integral)
         ! Double it for taking into account the other half plane
         hflux_local = 2._xp*integral*iInt_Jacobian
         buffer(2)   = REAL(hflux_local,xp)
         root = 0
         !Gather manually among the rank_p=0 processes and perform the sum
         hflux_x(ia) = 0
         IF (num_procs_ky .GT. 1) THEN
            !! Everyone sends its local_sum to root = 0
            IF (rank_ky .NE. root) THEN
               CALL MPI_SEND(buffer, 2 , MPI_DOUBLE_PRECISION, root, 1234, comm_ky, ierr)
            ELSE
               ! Recieve from all the other processes
               DO i_ = 0,num_procs_ky-1
                  IF (i_ .NE. rank_ky) &
                     CALL MPI_RECV(buffer, 2 , MPI_DOUBLE_PRECISION, i_, 1234, comm_ky, MPI_STATUS_IGNORE, ierr)
                  hflux_x(ia) = hflux_x(ia) + buffer(2)
               ENDDO
            ENDIF
         ELSE
            hflux_x(ia) = REAL(hflux_local,xp)
         ENDIF
      ENDDO
   END SUBROUTINE compute_radial_heatflux

   SUBROUTINE compute_Napjz_spectrum
      USE fields, ONLY : moments
      USE array,  ONLY : Napjz
      USE time_integration, ONLY : moment_tlevel
      IMPLICIT NONE
      REAL(xp), DIMENSION(local_np,local_nj,local_nz) :: local_sum, global_sum, buffer
      INTEGER  :: i_, root, count, ia, ip, ij, iky, ikx, iz
      root = 0
      DO ia=1,local_na
         ! z-moment spectrum
         ! build local sum
         local_sum = 0._xp
         DO iz  = 1,local_nz
         DO ikx = 1,local_nkx
         DO iky = 1,local_nky
         DO ij  = 1,local_nj
         DO ip  = 1,local_np
            local_sum(ip,ij,iz)  = local_sum(ip,ij,iz)  + &
               REAL(moments(ia,ip+ngp_o2,ij+ngj_o2,iky,ikx,iz+ngz_o2,moment_tlevel) &
               * CONJG(moments(ia,ip+ngp_o2,ij+ngj_o2,iky,ikx,iz+ngz_o2,moment_tlevel)),xp)
         ENDDO
         ENDDO
         ENDDO
         ENDDO
         ENDDO
         ! sum reduction
         buffer     = local_sum
         global_sum = 0._xp
         count = local_np*local_nj*local_nz
         IF (num_procs_ky .GT. 1) THEN
            !! Everyone sends its local_sum to root = 0
            IF (rank_ky .NE. root) THEN
               CALL MPI_SEND(buffer, count , MPI_DOUBLE_PRECISION, root, 5678, comm_ky, ierr)
            ELSE
               ! Recieve from all the other processes
               DO i_ = 0,num_procs_ky-1
                  IF (i_ .NE. rank_ky) &
                     CALL MPI_RECV(buffer, count , MPI_DOUBLE_PRECISION, i_, 5678, comm_ky, MPI_STATUS_IGNORE, ierr)
                  global_sum = global_sum + buffer
               ENDDO
            ENDIF
         ELSE
            global_sum = local_sum
         ENDIF
         Napjz(ia,:,:,:) = global_sum
      ENDDO
   END SUBROUTINE compute_Napjz_spectrum

!_____________________________________________________________________________!
!!!!! GYROKINETIC MOMENTS (Gkeyll's gk moments) !!!!!
! Moments of the gyrocenter distribution f of each species, as the gk moments
! of Gkeyll (gyrokinetic/zero/gkyl_mom_gyrokinetic_priv.h): integrals over
! velocity space at the gyrocenter position, without gyroaverage, here the
! Fourier coefficients of the fluctuation. In the normalised Hermite-Laguerre
! basis, with v = v_th,a/c_s = sqrt(tau_a)/sigma_a (v_par He_p = v (sqrt(p+1)
! He_p+1 + sqrt(p) He_p-1)) and x = mu B/T_a = L_0 - L_1,
!   M0     = int f                = N^00
!   M1     = int v_par f          = v   N^10
!   M2par  = int v_par^2 f        = v^2 (sqrt2 N^20 + N^00)
!   M2perp = int 2 mu B/m f       = 2 v^2 (N^00 - N^01)
!   M3par  = int v_par^3 f        = v^3 (sqrt6 N^30 + 3 N^10)
!   M3perp = int v_par 2 mu B/m f = 2 v^3 (N^10 - N^11)
! (M2 = M2par + M2perp, M3 = M3par + M3perp). The evolved N^1j are the
! moments of g = f + q v_par <A_par> F_M/T: those of f are
! N^1j - q/(sqrt(tau) sigma) K_j psi (as in compute_nadiab_moments).
! Each rank adds the p it holds (interior points only) and the sum over the p
! ranks is put on p rank 0, from where the diagnostics gather.
   SUBROUTINE compute_gk_moments
      USE grid,     ONLY: ij1
      USE parallel, ONLY: num_procs_p, rank_p, comm_p
      USE prec_const, ONLY: mpi_xp_c
      IMPLICIT NONE
      INTEGER     :: ia, ip, iz, izi, iky, ikx, ierr
      REAL(xp)    :: v, v2, v3
      COMPLEX(xp) :: n0, n1, f0, f1
      gk_moms = 0._xp
      DO ia = 1,local_na
         v = sqrt_tau_o_sigma(ia); v2 = v*v; v3 = v2*v
         DO ip = 1+ngp_o2, local_np+ngp_o2
            SELECT CASE (parray(ip))
            CASE (0)
               DO iz = 1,local_nz
               izi = iz + ngz_o2
               DO ikx = 1,local_nkx
               DO iky = 1,local_nky
                  n0 = moments(ia,ip,ij0,iky,ikx,izi,moment_tlevel)
                  n1 = 0._xp
                  IF (jmax .GE. 1) n1 = moments(ia,ip,ij1,iky,ikx,izi,moment_tlevel)
                  gk_moms(ia,GKM_M0,    iky,ikx,iz) = gk_moms(ia,GKM_M0,    iky,ikx,iz) + n0
                  gk_moms(ia,GKM_M2PAR, iky,ikx,iz) = gk_moms(ia,GKM_M2PAR, iky,ikx,iz) + v2*n0
                  gk_moms(ia,GKM_M2PERP,iky,ikx,iz) = gk_moms(ia,GKM_M2PERP,iky,ikx,iz) + 2._xp*v2*(n0 - n1)
               ENDDO
               ENDDO
               ENDDO
            CASE (1)
               DO iz = 1,local_nz
               izi = iz + ngz_o2
               DO ikx = 1,local_nkx
               DO iky = 1,local_nky
                  f0 = moments(ia,ip,ij0,iky,ikx,izi,moment_tlevel)
                  f1 = 0._xp
                  IF (jmax .GE. 1) f1 = moments(ia,ip,ij1,iky,ikx,izi,moment_tlevel)
                  IF (EM) THEN ! moments of f, not of g
                     f0 = f0 - q_o_sqrt_tau_sigma(ia)*kernel(ia,ij0,iky,ikx,izi,iodd)*psi(iky,ikx,izi)
                     IF (jmax .GE. 1) &
                     f1 = f1 - q_o_sqrt_tau_sigma(ia)*kernel(ia,ij1,iky,ikx,izi,iodd)*psi(iky,ikx,izi)
                  ENDIF
                  gk_moms(ia,GKM_M1,    iky,ikx,iz) = gk_moms(ia,GKM_M1,    iky,ikx,iz) + v*f0
                  gk_moms(ia,GKM_M3PAR, iky,ikx,iz) = gk_moms(ia,GKM_M3PAR, iky,ikx,iz) + 3._xp*v3*f0
                  gk_moms(ia,GKM_M3PERP,iky,ikx,iz) = gk_moms(ia,GKM_M3PERP,iky,ikx,iz) + 2._xp*v3*(f0 - f1)
               ENDDO
               ENDDO
               ENDDO
            CASE (2)
               DO iz = 1,local_nz
               izi = iz + ngz_o2
               DO ikx = 1,local_nkx
               DO iky = 1,local_nky
                  gk_moms(ia,GKM_M2PAR,iky,ikx,iz) = gk_moms(ia,GKM_M2PAR,iky,ikx,iz) &
                     + v2*SQRT2*moments(ia,ip,ij0,iky,ikx,izi,moment_tlevel)
               ENDDO
               ENDDO
               ENDDO
            CASE (3)
               DO iz = 1,local_nz
               izi = iz + ngz_o2
               DO ikx = 1,local_nkx
               DO iky = 1,local_nky
                  gk_moms(ia,GKM_M3PAR,iky,ikx,iz) = gk_moms(ia,GKM_M3PAR,iky,ikx,iz) &
                     + v3*SQRT(6._xp)*moments(ia,ip,ij0,iky,ikx,izi,moment_tlevel)
               ENDDO
               ENDDO
               ENDDO
            END SELECT
         ENDDO
      ENDDO
      ! sum over the p ranks, on p rank 0
      IF (num_procs_p .GT. 1) THEN
         IF (rank_p .EQ. 0) THEN
            CALL MPI_REDUCE(MPI_IN_PLACE, gk_moms, SIZE(gk_moms), mpi_xp_c, MPI_SUM, 0, comm_p, ierr)
         ELSE
            CALL MPI_REDUCE(gk_moms, gk_moms, SIZE(gk_moms), mpi_xp_c, MPI_SUM, 0, comm_p, ierr)
         ENDIF
      ENDIF
   END SUBROUTINE compute_gk_moments

END MODULE processing
