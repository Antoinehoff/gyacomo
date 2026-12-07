MODULE array

  use prec_const
  implicit none

  ! Arrays to store the rhs, for time integration (ia,ip,ij,iky,ikx,iz)
  COMPLEX(xp), DIMENSION(:,:,:,:,:,:,:), ALLOCATABLE :: moments_rhs

  ! Arrays of non-adiabatique moments
  COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE, TARGET :: nadiab_moments

  ! Derivatives and interpolated moments
  COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: ddz_napj
  COMPLEX(xp), DIMENSION(:,:,:,:,:,:), POINTER, CONTIGUOUS :: interp_napj => NULL()
  COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: ddzND_Napj

  ! Non linear term array (ip,ij,iky,ikx,iz)
  COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: Sapj ! electron

  ! a-a collision matrix (ia,ip,ij,iky,ikx,iz)
  REAL(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: Caa
  ! Test and field collision matrices (ia,ib,ip,ij,iky,ikx,iz)
  REAL(xp), DIMENSION(:,:,:,:,:,:,:), ALLOCATABLE :: Cab_F, Cab_T
  ! nu x self collision matrix nuCself = nuaa*Caa + sum_b_neq_a nu_ab Cab_T
  REAL(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: nuCself

  ! Collision term (ip,ij,iky,ikx,iz)
  COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: Capj
  COMPLEX(xp), DIMENSION(:,:,:,:,:), ALLOCATABLE   :: TColl_e_local, TColl_i_local

  ! dnjs coefficient storage (in, ij, is)
  COMPLEX(xp), DIMENSION(:,:,:), ALLOCATABLE :: dnjs

  ! Hermite fourth derivative coeff storage 4*sqrt(p!/(p-4)!)
  COMPLEX(xp), DIMENSION(:), ALLOCATABLE :: dv4_Hp_coeff

  ! lin rhs p,j coefficient storage (ip,ij)
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: xnapj
  REAL(xp), DIMENSION(:,:),   ALLOCATABLE :: xnapp1j, xnapp2j,   xnapm1j, xnapm2j, xnapjp1, xnapjm1
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: ynapp1j, ynapm1j,   ynapp1jm1, ynapm1jm1 ! mirror lin coeff for non adiab mom
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: zNapm1j, zNapm1jp1, zNapm1jm1            ! mirror lin coeff for adiab mom
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: xphij, xphijp1, xphijm1
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: xpsij, xpsijp1, xpsijm1
  ! Kernel function evaluation (ia,ij,iky,ikx,iz,odd/even p)
  REAL(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: kernel
  ! delta B_par kernel K'_j = K_j - K_{j-1} = -dK_j/dy: Laguerre coefficients
  ! of x 2J1(l)/l, the gyroaverage of the mu delta B_par term (same shape)
  REAL(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: kernel_dB

  ! Poisson operator (iky,ikx,iz)
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: inv_poisson_op
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: inv_ampere_op
  ! Flux surface average <1/(P+1)> of inv_poisson_op on the ky = 0 row (ikx),
  ! the adiabatic electron closure <phi> = <phi0>/(1 - <1/(P+1)>) of poisson
  REAL(xp), DIMENSION(:),     ALLOCATABLE :: inv_poisson_op_fsa
  ! Inverse of the coupled Poisson/pressure balance operator (BPAR) (iky,ikx,iz)
  !   phi   = bp_phi_rho*rho + bp_xcoupl*pperp
  !   dBpar = bp_xcoupl*rho  + bp_dB_pp*pperp
  REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: bp_phi_rho, bp_xcoupl, bp_dB_pp
  ! REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: HF_phi_correction_operator

  ! Kinetic spectrum sum_kx,ky(|Napj(z)|^2), (ia,ip,ij,iz) (should be real)
  COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: Napjz

  ! particle density for electron and ions (iky,ikx,iz)
  COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: dens

  ! particle fluid velocity for electron and ions (iky,ikx,iz)
  COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: upar
  COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: uper

  ! particle temperature for electron and ions (iky,ikx,iz)
  COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: Tpar
  COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: Tper
  COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: temp

END MODULE array
