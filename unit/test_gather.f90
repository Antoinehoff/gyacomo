PROGRAM test_gather
  ! Multi-rank check of the gather_* routines of parallel_mod.
  !
  ! Every rank fills its local block of a (ky,kx,z), (a,p,j,z) or
  ! (a,p,j,ky,kx,z) field with a value that encodes the global indices, the
  ! field is gathered on rank 0 and compared element by element with the same
  ! encoding. A wrong block order, a wrong displacement or a transposed index
  ! all show up as mismatches.
  !
  ! Run through mpirun on p x ky x z ranks ("make check" does it for the
  ! decompositions in GATHER_DIMS):
  !   mpirun -np 8 test_gather 1 4 2
  ! The product of the three arguments must be the number of ranks; without
  ! arguments ppinit uses 1 x nranks x 1. (The gyacomo executable takes them as
  ! --dp --dy --dz; this test passes them to ppinit through cli_set_decomposition.) The sizes below do not divide the
  ! rank counts used by "make check" (7 over 2, 4 or 8; 6 over 4 or 8), so
  ! uneven and even empty local blocks are exercised.
  USE prec_const, ONLY: xp
  USE mpi
  USE parallel,   ONLY: ppinit, init_parallel_var, gather_xyz, gather_xyz_real, gather_pjz, gather_pjxyz, &
                        my_id, num_procs, num_procs_p, num_procs_ky, num_procs_z, rank_p, rank_ky, rank_z
  USE utility,    ONLY: decomp1D
  USE cli,        ONLY: cli_set_decomposition
  USE test_harness
  IMPLICIT NONE

  INTEGER, PARAMETER :: NA = 2, NP = 7, NJ = 3, NKY = 7, NKX = 5, NZ = 6

  INTEGER :: ips, ipe, np_loc, ikys, ikye, nky_loc, izs, ize, nz_loc
  INTEGER :: ia, ip, ij, iy, ix, iz, ierr, nbad
  COMPLEX(xp), ALLOCATABLE :: f3_loc(:,:,:),       f3_tot(:,:,:)
  REAL(xp),    ALLOCATABLE :: r3_loc(:,:,:),       r3_tot(:,:,:)
  COMPLEX(xp), ALLOCATABLE :: f4_loc(:,:,:,:),     f4_tot(:,:,:,:)
  COMPLEX(xp), ALLOCATABLE :: f6_loc(:,:,:,:,:,:), f6_tot(:,:,:,:,:,:)
  CHARACTER(len=32) :: label
  CHARACTER(len=16) :: arg
  INTEGER :: dims(3), k

  IF (COMMAND_ARGUMENT_COUNT() .GE. 3) THEN
    DO k = 1, 3
      CALL GET_COMMAND_ARGUMENT(k, arg)
      READ(arg,*) dims(k)
    ENDDO
    CALL cli_set_decomposition(dims(1), dims(2), dims(3))
  ENDIF
  CALL ppinit
  ! the same splitting as grid_mod (rank order along each direction)
  CALL decomp1D(NP,  num_procs_p,  rank_p,  ips,  ipe );  np_loc  = ipe  - ips  + 1
  CALL decomp1D(NKY, num_procs_ky, rank_ky, ikys, ikye);  nky_loc = ikye - ikys + 1
  CALL decomp1D(NZ,  num_procs_z,  rank_z,  izs,  ize );  nz_loc  = ize  - izs  + 1
  CALL init_parallel_var(np_loc, NP, nky_loc, NKY, nz_loc)

  ALLOCATE(f3_loc(nky_loc,NKX,nz_loc), f3_tot(NKY,NKX,NZ))
  ALLOCATE(r3_loc(nky_loc,NKX,nz_loc), r3_tot(NKY,NKX,NZ))
  ALLOCATE(f4_loc(NA,np_loc,NJ,nz_loc), f4_tot(NA,NP,NJ,NZ))
  ALLOCATE(f6_loc(NA,np_loc,NJ,nky_loc,NKX,nz_loc), f6_tot(NA,NP,NJ,NKY,NKX,NZ))
  DO iz = 1,nz_loc
    DO ix = 1,NKX
      DO iy = 1,nky_loc
        f3_loc(iy,ix,iz) = enc(0, 0, 0, ikys-1+iy, ix, izs-1+iz)
        r3_loc(iy,ix,iz) = REAL(f3_loc(iy,ix,iz), xp)
        DO ij = 1,NJ
          DO ip = 1,np_loc
            DO ia = 1,NA
              f6_loc(ia,ip,ij,iy,ix,iz) = enc(ia, ips-1+ip, ij, ikys-1+iy, ix, izs-1+iz)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    DO ij = 1,NJ
      DO ip = 1,np_loc
        DO ia = 1,NA
          f4_loc(ia,ip,ij,iz) = enc(ia, ips-1+ip, ij, 0, 0, izs-1+iz)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  ! sentinels: an element the gather does not write stays negative
  f3_tot = -1._xp; r3_tot = -1._xp; f4_tot = -1._xp; f6_tot = -1._xp

  CALL gather_xyz     (f3_loc, f3_tot, nky_loc, NKY, NKX, nz_loc, NZ)
  CALL gather_xyz_real(r3_loc, r3_tot, nky_loc, NKY, NKX, nz_loc, NZ)
  CALL gather_pjz     (f4_loc, f4_tot, NA, np_loc, NP, NJ, nz_loc, NZ)
  CALL gather_pjxyz   (f6_loc, f6_tot, NA, np_loc, NP, NJ, nky_loc, NKY, NKX, nz_loc, NZ)

  IF (my_id .EQ. 0) THEN
    WRITE(label,'(A,I0,A,I0,A,I0,A)') 'gather [', num_procs_p, 'x', num_procs_ky, 'x', num_procs_z, ']'
    CALL start_suite(TRIM(label))
    CALL section('decomposition')
    CALL check_int('ranks are p x ky x z', num_procs, num_procs_p*num_procs_ky*num_procs_z)

    CALL section('gather_xyz: every element is the encoded global index')
    nbad = 0
    DO iz = 1,NZ; DO ix = 1,NKX; DO iy = 1,NKY
      IF (f3_tot(iy,ix,iz) .NE. enc(0,0,0,iy,ix,iz)) nbad = nbad + 1
    ENDDO; ENDDO; ENDDO
    CALL check_int('mismatches', nbad, 0)

    CALL section('gather_xyz_real: every element is the encoded global index')
    nbad = 0
    DO iz = 1,NZ; DO ix = 1,NKX; DO iy = 1,NKY
      IF (r3_tot(iy,ix,iz) .NE. REAL(enc(0,0,0,iy,ix,iz),xp)) nbad = nbad + 1
    ENDDO; ENDDO; ENDDO
    CALL check_int('mismatches', nbad, 0)

    CALL section('gather_pjz: every element is the encoded global index')
    nbad = 0
    DO iz = 1,NZ; DO ij = 1,NJ; DO ip = 1,NP; DO ia = 1,NA
      IF (f4_tot(ia,ip,ij,iz) .NE. enc(ia,ip,ij,0,0,iz)) nbad = nbad + 1
    ENDDO; ENDDO; ENDDO; ENDDO
    CALL check_int('mismatches', nbad, 0)

    CALL section('gather_pjxyz: every element is the encoded global index')
    nbad = 0
    DO iz = 1,NZ; DO ix = 1,NKX; DO iy = 1,NKY; DO ij = 1,NJ; DO ip = 1,NP; DO ia = 1,NA
      IF (f6_tot(ia,ip,ij,iy,ix,iz) .NE. enc(ia,ip,ij,iy,ix,iz)) nbad = nbad + 1
    ENDDO; ENDDO; ENDDO; ENDDO; ENDDO; ENDDO
    CALL check_int('mismatches', nbad, 0)

    CALL finish_suite
  ELSE
    CALL MPI_FINALIZE(ierr)
  ENDIF

CONTAINS

  !> A value that is distinct for every combination of global indices
  COMPLEX(xp) FUNCTION enc(ia, ip, ij, iy, ix, iz)
    INTEGER, INTENT(IN) :: ia, ip, ij, iy, ix, iz
    enc = CMPLX(REAL(ia*100000 + ip*10000 + ij*1000 + iy*100 + ix*10 + iz, xp), &
                REAL(-(iz*1000 + iy*10 + ix), xp), xp)
  END FUNCTION enc

END PROGRAM test_gather
