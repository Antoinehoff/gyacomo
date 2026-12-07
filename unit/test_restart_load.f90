PROGRAM test_restart_load
  ! Multi-rank check of load_moments (restarts_mod). Rank 0 reads the
  ! checkpoint frame and scatters to every rank the block it owns, so each rank
  ! must end up with its part of the file whatever the p x ky x z decomposition
  ! and whether the run has more or fewer Hermite/Laguerre moments than the
  ! file.
  !
  !   mpirun -np <n> test_restart_load <np> <nky> <nz> <mode>
  !
  ! The fourth argument doubles as the index of the input file the program
  ! writes for itself (params_<mode>.in, read by basic_data), one per process
  ! since readinputs runs once:
  !   01  write:        (4,2) run; rank 0 writes the checkpoint with the
  !                     writer of the code (out_put_moments): one file per
  !                     species, outputs/gyacomo-ion_0.h5 and gyacomo-elc_0.h5,
  !                     in which every element encodes its global
  !                     (a,p,j,ky,kx,z) index
  !   02  read:         (4,2) run restarted from it (-r 0): every element must match
  !   03  read_bigger:  (6,3) run: match for p <= 4, j <= 2, zero above
  !   04  read_smaller: (2,1) run: match everywhere
  ! "make check" runs 01 on one rank, then 02-04 on the decompositions of
  ! RESTART_DIMS, in the test object directory. The decomposition arguments
  ! reach ppinit through cli_set_decomposition (the gyacomo executable takes
  ! them as --dp --dy --dz), the input file through cli_set_input.
  USE prec_const, ONLY: xp
  USE basic,      ONLY: basic_data, time, cstep, set_basic_cp
  USE parallel,   ONLY: ppinit, my_id, num_procs, num_procs_p, num_procs_ky, num_procs_z
  USE grid,       ONLY: total_na, total_np, total_nj, total_nky, total_nkx, total_nz, &
                        local_na, local_np, local_nj, local_nky, local_nkx, local_nz, &
                        local_na_offset, local_np_offset, local_nj_offset, &
                        local_nky_offset, local_nkx_offset, local_nz_offset, &
                        ngp, ngj, ngz, deltap, kyarray_full, kxarray_full, zarray_full, &
                        parray_full, jarray_full
  USE species,    ONLY: name
  USE fields,     ONLY: moments
  USE restarts,   ONLY: load_moments
  USE output,     ONLY: out_set_grids, out_frame_begin, out_put_moments
  USE cli,        ONLY: cli_set_decomposition, cli_set_input, cli_set_restart
  USE output_io,  ONLY: io_mkdir
  USE mpi
  USE test_harness
  IMPLICIT NONE

  ! the file is written by a (4,2) run on a 16 x 16 x 8 grid
  INTEGER,  PARAMETER :: F_PMAX = 4, F_JMAX = 2, F_NP = F_PMAX+1, F_NJ = F_JMAX+1
  INTEGER,  PARAMETER :: T_NX = 16, T_NY = 16, T_NZ = 8
  INTEGER,  PARAMETER :: F_CSTEP = 1234
  REAL(xp), PARAMETER :: F_TIME  = 5.25_xp

  CHARACTER(len=8)  :: mode
  CHARACTER(len=32) :: label
  INTEGER  :: pmax_in, jmax_in, l, ierr
  INTEGER  :: ia, ip, ij, iy, ix, iz, ga, gp, gj, gy, gx, gz
  INTEGER  :: nbad, nbad_tot, nread, nread_tot
  REAL(xp) :: tol
  COMPLEX(xp) :: got, want
  COMPLEX(xp), ALLOCATABLE :: full(:,:,:,:,:,:)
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
  IF (COMMAND_ARGUMENT_COUNT() .LT. 4) THEN
    IF (my_id .EQ. 0) WRITE(*,'(A)') 'usage: test_restart_load <np> <nky> <nz> <01|02|03|04>'
    CALL MPI_ABORT(MPI_COMM_WORLD, 2, ierr)
  ENDIF
  CALL GET_COMMAND_ARGUMENT(4, mode, l, ierr)
  SELECT CASE (TRIM(mode))
  CASE ('01'); pmax_in = F_PMAX; jmax_in = F_JMAX ! write
  CASE ('02'); pmax_in = F_PMAX; jmax_in = F_JMAX ! read
  CASE ('03'); pmax_in = 6;      jmax_in = 3      ! read_bigger
  CASE ('04'); pmax_in = 2;      jmax_in = 1      ! read_smaller
  CASE DEFAULT
    IF (my_id .EQ. 0) WRITE(*,'(A)') 'unknown mode "'//TRIM(mode)//'"'
    CALL MPI_ABORT(MPI_COMM_WORLD, 2, ierr)
  END SELECT

  ! basic_data opens params_<mode>.in
  IF (my_id .EQ. 0) CALL write_input_deck('params_'//TRIM(mode)//'.in')
  CALL cli_set_input('params_'//TRIM(mode)//'.in')
  CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
  CALL basic_data
  CALL readinputs
  CALL auxval
  tol = tol_of(1.0e3_xp)

  IF (TRIM(mode) .EQ. '01') THEN
    !------------------------------------------------------- write the checkpoint
    IF (my_id .EQ. 0) THEN
      ALLOCATE(full(total_na,total_np,total_nj,total_nky,total_nkx,total_nz))
      DO iz = 1,total_nz; DO ix = 1,total_nkx; DO iy = 1,total_nky
        DO ij = 1,total_nj; DO ip = 1,total_np; DO ia = 1,total_na
          full(ia,ip,ij,iy,ix,iz) = enc(ia,ip,ij,iy,ix,iz)
        ENDDO; ENDDO; ENDDO
      ENDDO; ENDDO; ENDDO
      ! the checkpoint, written by the writer of the code (output_mod)
      CALL io_mkdir('outputs')
      CALL out_set_grids(kxarray_full, kyarray_full, zarray_full, REAL(parray_full,xp), &
                         REAL(jarray_full,xp), name, deltap)
      CALL set_basic_cp(F_CSTEP, F_TIME, 0)
      CALL out_frame_begin(5)
      CALL out_put_moments(full, 'params_01.in')
      DEALLOCATE(full)
      CALL start_suite('restart load [write]')
      CALL section('a (4,2) checkpoint was written')
      CALL check_int('Np in the file', total_np, F_NP)
      CALL check_int('Nj in the file', total_nj, F_NJ)
      CALL finish_suite
    ELSE
      CALL MPI_FINALIZE(ierr)
    ENDIF
  ELSE
    !-------------------------------------------------------- read it back
    moments = CMPLX(-7._xp, 7._xp, xp) ! anything the loader must overwrite
    CALL cli_set_restart('0')
    CALL load_moments
    nbad  = 0
    nread = 0
    DO iz = 1,local_nz
      gz = iz + local_nz_offset
      DO ix = 1,local_nkx
        gx = ix + local_nkx_offset
        DO iy = 1,local_nky
          gy = iy + local_nky_offset
          DO ij = 1,local_nj
            gj = ij + local_nj_offset
            DO ip = 1,local_np
              gp = ip + local_np_offset
              DO ia = 1,local_na
                ga  = ia + local_na_offset
                got = moments(ia, ip+ngp/2, ij+ngj/2, iy, ix, iz+ngz/2, 1)
                IF ((gp .LE. F_NP) .AND. (gj .LE. F_NJ)) THEN
                  want  = enc(ga,gp,gj,gy,gx,gz)
                  nread = nread + 1
                ELSE
                  want  = 0._xp
                ENDIF
                IF (ABS(got-want) .GT. tol*MAX(1._xp,ABS(want))) nbad = nbad + 1
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    CALL MPI_REDUCE(nbad,  nbad_tot,  1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_REDUCE(nread, nread_tot, 1, MPI_INTEGER, MPI_SUM, 0, MPI_COMM_WORLD, ierr)
    IF (my_id .EQ. 0) THEN
      WRITE(label,'(A,A,A,I0,A,I0,A,I0,A)') 'restart load [', mode(1:2), ' ', num_procs_p, 'x', num_procs_ky, 'x', num_procs_z, ']'
      CALL start_suite(TRIM(label))
      CALL section('decomposition')
      CALL check_int('ranks are p x ky x z', num_procs, num_procs_p*num_procs_ky*num_procs_z)
      CALL section('time attributes of the frame')
      CALL check_real('time',  time, F_TIME, tol)
      CALL check_int ('cstep', cstep, F_CSTEP)
      CALL section('every element is the encoded global index of the file (zero beyond it)')
      CALL check_int('elements covered by the file', nread_tot, &
                     total_na*MIN(total_np,F_NP)*MIN(total_nj,F_NJ)*total_nky*total_nkx*total_nz)
      CALL check_int('mismatches', nbad_tot, 0)
      CALL finish_suite
    ELSE
      CALL MPI_FINALIZE(ierr)
    ENDIF
  ENDIF

CONTAINS

  !> A value that is distinct for every combination of global indices
  !! (radix large enough for a <= 7, p <= 7, j <= 7, ky <= 15, kx <= 31, z <= 15).
  COMPLEX(xp) FUNCTION enc(ia, ip, ij, iy, ix, iz)
    INTEGER, INTENT(IN) :: ia, ip, ij, iy, ix, iz
    enc = CMPLX(REAL(((((ia*8 + ip)*8 + ij)*16 + iy)*32 + ix)*16 + iz, xp), &
                REAL(-((iz*16 + iy)*32 + ix), xp), xp)
  END FUNCTION enc

  SUBROUTINE write_input_deck(fname)
    CHARACTER(len=*), INTENT(IN) :: fname
    INTEGER, PARAMETER :: lu = 93
    OPEN(UNIT=lu, FILE=fname, STATUS='REPLACE', ACTION='WRITE', FORM='FORMATTED')
    WRITE(lu,'(A)')       '&TIME_STEPPING'
    WRITE(lu,'(A)')       '  t_end        = 1'
    WRITE(lu,'(A)')       '  dt           = 0.01'
    WRITE(lu,'(A)')       "  time_stepper = 'RK4'"
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&GRID'
    WRITE(lu,'(A,I0)')    '  pmax = ', pmax_in
    WRITE(lu,'(A,I0)')    '  jmax = ', jmax_in
    WRITE(lu,'(A,I0)')    '  Nx   = ', T_NX
    WRITE(lu,'(A)')       '  Lx   = 40.0'
    WRITE(lu,'(A,I0)')    '  Ny   = ', T_NY
    WRITE(lu,'(A)')       '  Ly   = 40.0'
    WRITE(lu,'(A,I0)')    '  Nz   = ', T_NZ
    WRITE(lu,'(A)')       '  SG   = .false.'
    WRITE(lu,'(A)')       '  Nexc = 1'
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&GEOMETRY'
    WRITE(lu,'(A)')       "  geom = 's-alpha'"
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&DIAGNOSTICS'
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&MODEL'
    WRITE(lu,'(A)')       "  LINEARITY = 'linear'"
    WRITE(lu,'(A)')       '  Na      = 2'
    WRITE(lu,'(A)')       '  ADIAB_E = .false.'
    WRITE(lu,'(A)')       '  beta    = 0.0'
    WRITE(lu,'(A)')       '  nu      = 0.0'
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&CLOSURE'
    WRITE(lu,'(A)')       "  hierarchy_closure = 'truncation'"
    WRITE(lu,'(A)')       "  nonlinear_closure = 'truncation'"
    WRITE(lu,'(A)')       '  nmax = -1'
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&SPECIES'
    WRITE(lu,'(A)')       "  name_  = 'ion'"
    WRITE(lu,'(A)')       '  tau_   = 1.0'
    WRITE(lu,'(A)')       '  sigma_ = 1.0'
    WRITE(lu,'(A)')       '  q_     = 1.0'
    WRITE(lu,'(A)')       '  k_N_   = 2.0'
    WRITE(lu,'(A)')       '  k_T_   = 0.4'
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&SPECIES'
    WRITE(lu,'(A)')       "  name_  = 'elc'"
    WRITE(lu,'(A)')       '  tau_   = 1.0'
    WRITE(lu,'(A)')       '  sigma_ = 0.2'
    WRITE(lu,'(A)')       '  q_     = -1.0'
    WRITE(lu,'(A)')       '  k_N_   = 2.0'
    WRITE(lu,'(A)')       '  k_T_   = 1.5'
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&COLLISION'
    WRITE(lu,'(A)')       "  collision_model = 'DG'"
    WRITE(lu,'(A)')       '  GK_CO           = .true.'
    WRITE(lu,'(A)')       '/'
    WRITE(lu,'(A)')       '&INITIAL'
    WRITE(lu,'(A)')       "  INIT_OPT = 'phi'"
    WRITE(lu,'(A)')       '/'
    CLOSE(lu)
  END SUBROUTINE write_input_deck

END PROGRAM test_restart_load
