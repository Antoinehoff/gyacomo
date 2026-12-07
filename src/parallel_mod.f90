MODULE parallel
  use prec_const, ONLY : xp, mpi_xp_c, mpi_xp_r
  USE mpi
  IMPLICIT NONE
  ! Auxiliary variables
  INTEGER, PUBLIC, PROTECTED  :: comm0                 ! Default communicator with a topology
  INTEGER, PUBLIC, PROTECTED  :: group0                ! Default group with a topology
  INTEGER, PUBLIC, PROTECTED  :: rank_0                ! Ranks in comm0
  ! Communicators for 1-dim cartesian subgrids of comm0
  INTEGER, PUBLIC, PROTECTED  :: comm_p, comm_ky, comm_z
  INTEGER, PUBLIC, PROTECTED  :: rank_p, rank_ky, rank_z! Ranks
  INTEGER, PUBLIC, PROTECTED  :: comm_pz,  rank_pz      ! 2D comm for N_a(p,j,z) ouptut (mspfile)
  INTEGER, PUBLIC, PROTECTED  :: comm_kyz, rank_kyz     ! 2D comm for N_a(p,j,z) ouptut (mspfile)
  INTEGER, PUBLIC, PROTECTED  :: comm_ky0, rank_ky0     ! comm along ky with p=0
  INTEGER, PUBLIC, PROTECTED  :: comm_z0,  rank_z0      ! comm along z  with p=0
  INTEGER, PUBLIC, PROTECTED  :: group_ky0, group_z0
  INTEGER, PUBLIC, PROTECTED  :: ierr                  ! flag for MPI error
  INTEGER, PUBLIC, PROTECTED  :: my_id                 ! Rank in COMM_WORLD
  INTEGER, PUBLIC, PROTECTED  :: num_procs             ! number of MPI processes
  INTEGER, PUBLIC, PROTECTED  :: num_procs_p           ! Number of processes in p
  INTEGER, PUBLIC, PROTECTED  :: num_procs_ky          ! Number of processes in r
  INTEGER, PUBLIC, PROTECTED  :: num_procs_z           ! Number of processes in z
  INTEGER, PUBLIC, PROTECTED  :: num_procs_pz          ! Number of processes in pz comm
  INTEGER, PUBLIC, PROTECTED  :: num_procs_kyz         ! Number of processes in kyz comm
  INTEGER, PUBLIC, PROTECTED  :: nbr_L, nbr_R          ! Left and right neighbours (along p)
  INTEGER, PUBLIC, PROTECTED  :: nbr_T, nbr_B          ! Top and bottom neighbours (along kx)
  INTEGER, PUBLIC, PROTECTED  :: nbr_U, nbr_D          ! Upstream and downstream neighbours (along z)


  ! recieve and displacement counts for gatherv
  INTEGER, DIMENSION(:), ALLOCATABLE :: rcv_p, dsp_p
  INTEGER, DIMENSION(:), ALLOCATABLE :: rcv_y, dsp_y
  INTEGER, DIMENSION(:), ALLOCATABLE :: rcv_z, dsp_z
  INTEGER, DIMENSION(:), ALLOCATABLE :: rcv_zy, dsp_zy
  INTEGER, DIMENSION(:), ALLOCATABLE :: rcv_zp,  dsp_zp
  INTEGER, DIMENSION(:), ALLOCATABLE :: rcv_yp,  dsp_yp
  INTEGER, DIMENSION(:), ALLOCATABLE :: rcv_zyp, dsp_zyp

  PUBLIC :: ppinit, manual_0D_bcast, manual_3D_bcast, init_parallel_var, &
            gather_xyz, gather_xyz_real, gather_pjz, gather_pjxyz, exchange_ghosts_1D, &
            parallel_outputinputs

CONTAINS

  SUBROUTINE ppinit
    ! Init the parallel environment
    USE cli, ONLY: cli_error, cli_help, cli_version, cli_dp, cli_dy, cli_dz, &
                   cli_print_usage, cli_print_version
    USE, INTRINSIC :: iso_fortran_env, ONLY: OUTPUT_UNIT
    IMPLICIT NONE
    ! Variables for cartesian domain decomposition
    INTEGER, PARAMETER :: ndims=3 ! p, kx and z
    INTEGER, DIMENSION(ndims) :: dims=0, coords=0
    LOGICAL :: periods(ndims) = .FALSE., reorder=.FALSE.
    CALL MPI_INIT(ierr)
    CALL MPI_COMM_RANK (MPI_COMM_WORLD,     my_id, ierr)
    CALL MPI_COMM_SIZE (MPI_COMM_WORLD, num_procs, ierr)
    ! Act on the command line (parsed by cli_parse before MPI was started)
    IF (LEN_TRIM(cli_error) .GT. 0) THEN
      IF (my_id .EQ. 0) THEN
        CALL cli_print_usage(OUTPUT_UNIT)
        WRITE(*,'(A)') ''
        WRITE(*,'(A)') 'error: '//TRIM(cli_error)
      ENDIF
      CALL MPI_ABORT(MPI_COMM_WORLD, 2, ierr)
    ENDIF
    IF (cli_help .OR. cli_version) THEN
      IF (my_id .EQ. 0) THEN
        IF (cli_version) CALL cli_print_version(OUTPUT_UNIT)
        IF (cli_help)    CALL cli_print_usage(OUTPUT_UNIT)
      ENDIF
      CALL MPI_FINALIZE(ierr)
      RETURN ! the caller (control) stops here too
    ENDIF
    ! MPI decomposition p x ky x z (--dp/--dy/--dz, the ones not given are
    ! 1 along p and z and whatever is left along ky)
    dims(1) = MAX(cli_dp,1)
    dims(3) = MAX(cli_dz,1)
    IF (cli_dy .GT. 0) THEN
      dims(2) = cli_dy
    ELSE
      dims(2) = num_procs/(dims(1)*dims(3))
    ENDIF
    IF( PRODUCT(dims) .NE. num_procs ) THEN
      IF(my_id .EQ. 0) THEN
        CALL cli_print_usage(OUTPUT_UNIT)
        WRITE(*,'(A)') ''
        WRITE(*,'(a,i0,a,i0,a,i0,a,i0,a)') 'error: the decomposition --dp ',dims(1),' --dy ',dims(2),&
          ' --dz ',dims(3),' does not match the ', num_procs,' MPI processes'
      ENDIF
      CALL MPI_ABORT(MPI_COMM_WORLD, 2, ierr)
    END IF
    num_procs_p  = dims(1) ! Number of processes along p
    num_procs_ky = dims(2) ! Number of processes along kx
    num_procs_z  = dims(3) ! Number of processes along z
    !
    !periodiciyt in p
    periods(1)=.FALSE.
    !periodiciyt in ky
    periods(2)=.FALSE.
    !periodiciyt in z
    periods(3)=.TRUE.
    CALL MPI_CART_CREATE(MPI_COMM_WORLD, ndims, dims, periods, reorder, comm0, ierr)
    CALL MPI_COMM_GROUP(comm0,group0, ierr)
    CALL MPI_COMM_RANK(comm0, rank_0,  ierr)
    CALL MPI_CART_COORDS(comm0,rank_0,ndims,coords,ierr)
    !
    !  Partitions 3-dim cartesian topology of comm0 into 1-dim cartesian subgrids
    !
    CALL MPI_CART_SUB (comm0, (/.TRUE.,.FALSE.,.FALSE./),  comm_p, ierr)
    CALL MPI_CART_SUB (comm0, (/.FALSE.,.TRUE.,.FALSE./), comm_ky, ierr)
    CALL MPI_CART_SUB (comm0, (/.FALSE.,.FALSE.,.TRUE./),  comm_z, ierr)
    ! Find id inside the 1d-sub communicators
    CALL MPI_COMM_RANK(comm_p,  rank_p,  ierr)
    CALL MPI_COMM_RANK(comm_ky, rank_ky, ierr)
    CALL MPI_COMM_RANK(comm_z,  rank_z,  ierr)
    ! 2D communicator
    CALL MPI_CART_SUB (comm0, (/.TRUE.,.FALSE.,.TRUE./),  comm_pz,  ierr)
    CALL MPI_CART_SUB (comm0, (/.FALSE.,.TRUE.,.TRUE./),  comm_kyz, ierr)
    ! Count the number of processes in 2D comms
    CALL MPI_COMM_SIZE(comm_pz, num_procs_pz, ierr)
    CALL MPI_COMM_SIZE(comm_kyz,num_procs_kyz,ierr)
    ! Find id inside the 1d-sub communicators
    CALL MPI_COMM_RANK(comm_pz,  rank_pz,   ierr)
    CALL MPI_COMM_RANK(comm_kyz, rank_kyz,  ierr)
    ! Find neighbours
    CALL MPI_CART_SHIFT(comm0, 0, 1, nbr_L, nbr_R, ierr) !left   right neighbours
    CALL MPI_CART_SHIFT(comm0, 1, 1, nbr_B, nbr_T, ierr) !bottom top   neighbours
    CALL MPI_CART_SHIFT(comm0, 2, 1, nbr_D, nbr_U, ierr) !down   up    neighbours
  END SUBROUTINE ppinit

  ! Here we intialize arrays that describes the data parallelization for each processes. These are used then in gather calls
  SUBROUTINE init_parallel_var(np_loc,np_tot,nky_loc,nky_tot,nz_loc)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: np_loc,np_tot,nky_loc,nky_tot,nz_loc
    INTEGER :: i_
    ! P reduction at constant x,y,z,j
    ALLOCATE(rcv_p(num_procs_p),dsp_p(num_procs_p)) !Displacement sizes for balance diagnostic
    CALL MPI_ALLGATHER(np_loc,1,MPI_INTEGER,rcv_p,1,MPI_INTEGER,comm_p,ierr)
    dsp_p(1)=0
    DO i_=2,num_procs_p
       dsp_p(i_) =dsp_p(i_-1) + rcv_p(i_-1)
    END DO
    !!!!!! XYZ gather variables
    ! y reduction at constant x,y,z,j
    ALLOCATE(rcv_y(num_procs_ky),dsp_y(num_procs_ky)) !Displacement sizes for balance diagnostic
    CALL MPI_ALLGATHER(nky_loc,1,MPI_INTEGER,rcv_y,1,MPI_INTEGER,comm_ky,ierr)
    dsp_y(1)=0
    DO i_=2,num_procs_ky
       dsp_y(i_) =dsp_y(i_-1) + rcv_y(i_-1)
    END DO
    ! z reduction at constant x,y,z,j
    ALLOCATE(rcv_z(num_procs_z),dsp_z(num_procs_z)) !Displacement sizes for balance diagnostic
    CALL MPI_ALLGATHER(nz_loc,1,MPI_INTEGER,rcv_z,1,MPI_INTEGER,comm_z,ierr)
    dsp_z(1)=0
    DO i_=2,num_procs_z
       dsp_z(i_) =dsp_z(i_-1) + rcv_z(i_-1)
    END DO
    !! Z reduction for full slices of y data but constant x
    ALLOCATE(rcv_zy(num_procs_z),dsp_zy(num_procs_z)) !Displacement sizes for balance diagnostic
    CALL MPI_ALLGATHER(nz_loc*nky_tot,1,MPI_INTEGER,rcv_zy,1,MPI_INTEGER,comm_z,ierr)
    dsp_zy(1)=0
    DO i_=2,num_procs_z
       dsp_zy(i_) =dsp_zy(i_-1) + rcv_zy(i_-1)
    END DO
    !!!!! PJZ gather variables
    ALLOCATE(rcv_zp(num_procs_z),dsp_zp(num_procs_z)) !Displacement sizes for balance diagnostic
    CALL MPI_ALLGATHER(nz_loc*np_tot,1,MPI_INTEGER,rcv_zp,1,MPI_INTEGER,comm_z,ierr)
    dsp_zp(1)=0
    DO i_=2,num_procs_z
       dsp_zp(i_) =dsp_zp(i_-1) + rcv_zp(i_-1)
    END DO
    !!!!! PJXYZ gather variables
    !! Y reduction for full slices of p data but constant j
    ALLOCATE(rcv_yp(num_procs_ky),dsp_yp(num_procs_ky)) !Displacement sizes for balance diagnostic
    CALL MPI_ALLGATHER(nky_loc*np_tot,1,MPI_INTEGER,rcv_yp,1,MPI_INTEGER,comm_ky,ierr)
    dsp_yp(1)=0
    DO i_=2,num_procs_ky
       dsp_yp(i_) =dsp_yp(i_-1) + rcv_yp(i_-1)
    END DO
    !! Z reduction for full slices of py data but constant j
    ALLOCATE(rcv_zyp(num_procs_z),dsp_zyp(num_procs_z)) !Displacement sizes for balance diagnostic
    CALL MPI_ALLGATHER(nz_loc*np_tot*nky_tot,1,MPI_INTEGER,rcv_zyp,1,MPI_INTEGER,comm_z,ierr)
    dsp_zyp(1)=0
    DO i_=2,num_procs_z
       dsp_zyp(i_) =dsp_zyp(i_-1) + rcv_zyp(i_-1)
    END DO
  END SUBROUTINE init_parallel_var

  SUBROUTINE parallel_ouptutinputs(fid)
    !
    !    Write the input parameters to the results_xx.h5 file
    !
    USE futils, ONLY: attach, creatd
    IMPLICIT NONE
    INTEGER, INTENT(in) :: fid
    CHARACTER(len=256)  :: str
    WRITE(str,'(a)') '/data/input/parallel'
    CALL creatd(fid, 0,(/0/),TRIM(str),'Parallel Input')
    CALL attach(fid, TRIM(str),       "Nproc",   num_procs)
    CALL attach(fid, TRIM(str),       "Np_p" , num_procs_p)
    CALL attach(fid, TRIM(str),       "Np_kx",num_procs_ky)
    CALL attach(fid, TRIM(str),        "Np_z", num_procs_z)
  END SUBROUTINE parallel_ouptutinputs

    !!!! Gather a field in z coordinates on rank 0 !!!!!
  SUBROUTINE gather_z(field_loc,field_tot,nz_loc,nz_tot)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nz_loc,nz_tot
    REAL(xp), DIMENSION(nz_loc), INTENT(IN)  :: field_loc
    REAL(xp), DIMENSION(nz_tot), INTENT(OUT) :: field_tot
    REAL(xp), DIMENSION(nz_loc) :: buffer_zl !full  y, local z
    REAL(xp), DIMENSION(nz_tot) :: buffer_zt !full  z
    INTEGER :: snd_z, root_z

    snd_z     = nz_loc ! Number of points to send along z (full y)
    root_z    = 0
    buffer_zl = field_loc
    if(num_procs_z .GT. 1) THEN
      CALL MPI_GATHERV(buffer_zl, snd_z,          mpi_xp_r, &
                       buffer_zt, rcv_z,   dsp_z, mpi_xp_r, &
                       root_z, comm_z, ierr)
      ! ID 0 (the one who output) rebuild the whole array
    IF(my_id .EQ. 0) &
      field_tot(1:nz_tot) = buffer_zt(1:nz_tot)
    ELSE
      field_tot = field_loc
    ENDIF
  END SUBROUTINE gather_z

  !!!! Gather a field in spatial coordinates on rank 0 !!!!!
   !!!!! Gather distributed fields on rank 0 !!!!!
  ! Every gather below uses one MPI_Gatherv per distributed dimension: each
  ! rank sends its whole local block, the stage root unpacks the blocks (they
  ! arrive concatenated, each in column-major order) into the layout of the
  ! next stage, and the last stage lands directly in field_tot because z is
  ! the slowest index.

  !!!!! (ky,kx,z) complex field, distributed in ky and z !!!!!
  SUBROUTINE gather_xyz(field_loc,field_tot,nky_loc,nky_tot,nkx_tot,nz_loc,nz_tot)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nky_loc,nky_tot,nkx_tot,nz_loc,nz_tot
    COMPLEX(xp), DIMENSION(:,:,:), INTENT(IN)  :: field_loc ! (nky_loc,nkx_tot,nz_loc)
    COMPLEX(xp), DIMENSION(:,:,:), INTENT(OUT) :: field_tot ! (nky_tot,nkx_tot,nz_tot) on rank 0
    COMPLEX(xp), DIMENSION(:),     ALLOCATABLE :: sendbuf, recv_y
    COMPLEX(xp), DIMENSION(:,:,:), ALLOCATABLE :: buff_yt_zl ! (nky_tot,nkx_tot,nz_loc) on the ky roots
    INTEGER, DIMENSION(num_procs_ky) :: cnt_y, dsp_cy
    INTEGER, DIMENSION(num_procs_z)  :: cnt_z, dsp_cz
    INTEGER :: i_, k_, iy, ix, iz, root_p, root_z, root_ky
    root_p = 0; root_z = 0; root_ky = 0
    IF(rank_p .NE. root_p) RETURN
    !---- stage 1: along ky, every rank sends its local block
    ALLOCATE(sendbuf(nky_loc*nkx_tot*nz_loc))
    sendbuf = RESHAPE(field_loc(1:nky_loc,1:nkx_tot,1:nz_loc), SHAPE(sendbuf))
    cnt_y  = rcv_y*nkx_tot*nz_loc
    dsp_cy = dsp_y*nkx_tot*nz_loc
    IF(rank_ky .EQ. root_ky) THEN
      ALLOCATE(recv_y(nky_tot*nkx_tot*nz_loc))
    ELSE
      ALLOCATE(recv_y(1))
    ENDIF
    CALL MPI_GATHERV(sendbuf, nky_loc*nkx_tot*nz_loc, mpi_xp_c, &
                     recv_y, cnt_y, dsp_cy,           mpi_xp_c, root_ky, comm_ky, ierr)
    IF(rank_ky .NE. root_ky) RETURN
    !---- unpack: block i_ is (rcv_y(i_),nkx_tot,nz_loc), ky rows dsp_y(i_)+1..
    ALLOCATE(buff_yt_zl(nky_tot,nkx_tot,nz_loc))
    DO i_ = 1,num_procs_ky
      k_ = dsp_cy(i_)
      DO iz = 1,nz_loc
        DO ix = 1,nkx_tot
          DO iy = 1,rcv_y(i_)
            k_ = k_ + 1
            buff_yt_zl(dsp_y(i_)+iy,ix,iz) = recv_y(k_)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    !---- stage 2: along z, the z blocks are contiguous in field_tot
    cnt_z  = rcv_z*nky_tot*nkx_tot
    dsp_cz = dsp_z*nky_tot*nkx_tot
    IF(rank_z .EQ. root_z) THEN
      CALL MPI_GATHERV(buff_yt_zl, nky_tot*nkx_tot*nz_loc, mpi_xp_c, &
                       field_tot,  cnt_z, dsp_cz,           mpi_xp_c, root_z, comm_z, ierr)
    ELSE
      CALL MPI_GATHERV(buff_yt_zl, nky_tot*nkx_tot*nz_loc, mpi_xp_c, &
                       buff_yt_zl, cnt_z, dsp_cz,           mpi_xp_c, root_z, comm_z, ierr)
    ENDIF
  END SUBROUTINE gather_xyz

  !!!!! (ky,kx,z) real field, distributed in ky and z !!!!!
  SUBROUTINE gather_xyz_real(field_loc,field_tot,nky_loc,nky_tot,nkx_tot,nz_loc,nz_tot)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nky_loc,nky_tot,nkx_tot,nz_loc,nz_tot
    REAL(xp), DIMENSION(:,:,:), INTENT(IN)  :: field_loc ! (nky_loc,nkx_tot,nz_loc)
    REAL(xp), DIMENSION(:,:,:), INTENT(OUT) :: field_tot ! (nky_tot,nkx_tot,nz_tot) on rank 0
    REAL(xp), DIMENSION(:),     ALLOCATABLE :: sendbuf, recv_y
    REAL(xp), DIMENSION(:,:,:), ALLOCATABLE :: buff_yt_zl
    INTEGER, DIMENSION(num_procs_ky) :: cnt_y, dsp_cy
    INTEGER, DIMENSION(num_procs_z)  :: cnt_z, dsp_cz
    INTEGER :: i_, k_, iy, ix, iz, root_p, root_z, root_ky
    root_p = 0; root_z = 0; root_ky = 0
    IF(rank_p .NE. root_p) RETURN
    ALLOCATE(sendbuf(nky_loc*nkx_tot*nz_loc))
    sendbuf = RESHAPE(field_loc(1:nky_loc,1:nkx_tot,1:nz_loc), SHAPE(sendbuf))
    cnt_y  = rcv_y*nkx_tot*nz_loc
    dsp_cy = dsp_y*nkx_tot*nz_loc
    IF(rank_ky .EQ. root_ky) THEN
      ALLOCATE(recv_y(nky_tot*nkx_tot*nz_loc))
    ELSE
      ALLOCATE(recv_y(1))
    ENDIF
    CALL MPI_GATHERV(sendbuf, nky_loc*nkx_tot*nz_loc, mpi_xp_r, &
                     recv_y, cnt_y, dsp_cy,           mpi_xp_r, root_ky, comm_ky, ierr)
    IF(rank_ky .NE. root_ky) RETURN
    ALLOCATE(buff_yt_zl(nky_tot,nkx_tot,nz_loc))
    DO i_ = 1,num_procs_ky
      k_ = dsp_cy(i_)
      DO iz = 1,nz_loc
        DO ix = 1,nkx_tot
          DO iy = 1,rcv_y(i_)
            k_ = k_ + 1
            buff_yt_zl(dsp_y(i_)+iy,ix,iz) = recv_y(k_)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    cnt_z  = rcv_z*nky_tot*nkx_tot
    dsp_cz = dsp_z*nky_tot*nkx_tot
    IF(rank_z .EQ. root_z) THEN
      CALL MPI_GATHERV(buff_yt_zl, nky_tot*nkx_tot*nz_loc, mpi_xp_r, &
                       field_tot,  cnt_z, dsp_cz,           mpi_xp_r, root_z, comm_z, ierr)
    ELSE
      CALL MPI_GATHERV(buff_yt_zl, nky_tot*nkx_tot*nz_loc, mpi_xp_r, &
                       buff_yt_zl, cnt_z, dsp_cz,           mpi_xp_r, root_z, comm_z, ierr)
    ENDIF
  END SUBROUTINE gather_xyz_real

  !!!!! (a,p,j,z) field, distributed in p and z, held by the ky roots !!!!!
  SUBROUTINE gather_pjz(field_loc,field_tot,na_tot,np_loc,np_tot,nj_tot,nz_loc,nz_tot)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: na_tot,np_loc,np_tot, nj_tot, nz_loc,nz_tot
    COMPLEX(xp), DIMENSION(:,:,:,:), INTENT(IN)  :: field_loc ! (na,np_loc,nj,nz_loc)
    COMPLEX(xp), DIMENSION(:,:,:,:), INTENT(OUT) :: field_tot ! (na,np_tot,nj,nz_tot) on rank 0
    COMPLEX(xp), DIMENSION(:),       ALLOCATABLE :: sendbuf, recv_p
    COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE :: buff_pt_zl ! (na,np_tot,nj,nz_loc) on the p roots
    INTEGER, DIMENSION(num_procs_p) :: cnt_p, dsp_cp
    INTEGER, DIMENSION(num_procs_z) :: cnt_z, dsp_cz
    INTEGER :: i_, k_, ia, ip, ij, iz, root_p, root_z, root_ky
    root_p = 0; root_z = 0; root_ky = 0
    IF(rank_ky .NE. root_ky) RETURN
    !---- stage 1: along p
    ALLOCATE(sendbuf(na_tot*np_loc*nj_tot*nz_loc))
    sendbuf = RESHAPE(field_loc(1:na_tot,1:np_loc,1:nj_tot,1:nz_loc), SHAPE(sendbuf))
    cnt_p  = rcv_p*na_tot*nj_tot*nz_loc
    dsp_cp = dsp_p*na_tot*nj_tot*nz_loc
    IF(rank_p .EQ. root_p) THEN
      ALLOCATE(recv_p(na_tot*np_tot*nj_tot*nz_loc))
    ELSE
      ALLOCATE(recv_p(1))
    ENDIF
    CALL MPI_GATHERV(sendbuf, na_tot*np_loc*nj_tot*nz_loc, mpi_xp_c, &
                     recv_p, cnt_p, dsp_cp,                mpi_xp_c, root_p, comm_p, ierr)
    IF(rank_p .NE. root_p) RETURN
    !---- unpack: block i_ is (na,rcv_p(i_),nj,nz_loc), p rows dsp_p(i_)+1..
    ALLOCATE(buff_pt_zl(na_tot,np_tot,nj_tot,nz_loc))
    DO i_ = 1,num_procs_p
      k_ = dsp_cp(i_)
      DO iz = 1,nz_loc
        DO ij = 1,nj_tot
          DO ip = 1,rcv_p(i_)
            DO ia = 1,na_tot
              k_ = k_ + 1
              buff_pt_zl(ia,dsp_p(i_)+ip,ij,iz) = recv_p(k_)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    !---- stage 2: along z
    cnt_z  = rcv_z*na_tot*np_tot*nj_tot
    dsp_cz = dsp_z*na_tot*np_tot*nj_tot
    IF(rank_z .EQ. root_z) THEN
      CALL MPI_GATHERV(buff_pt_zl, na_tot*np_tot*nj_tot*nz_loc, mpi_xp_c, &
                       field_tot,  cnt_z, dsp_cz,               mpi_xp_c, root_z, comm_z, ierr)
    ELSE
      CALL MPI_GATHERV(buff_pt_zl, na_tot*np_tot*nj_tot*nz_loc, mpi_xp_c, &
                       buff_pt_zl, cnt_z, dsp_cz,               mpi_xp_c, root_z, comm_z, ierr)
    ENDIF
  END SUBROUTINE gather_pjz

  !!!!! (a,p,j,ky,kx,z) field, distributed in p, ky and z !!!!!
  SUBROUTINE gather_pjxyz(field_loc,field_tot,na_tot,np_loc,np_tot,nj_tot,nky_loc,nky_tot,nkx_tot,nz_loc,nz_tot)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: na_tot,np_loc,np_tot,nj_tot,nky_loc,nky_tot,nkx_tot,nz_loc,nz_tot
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:), INTENT(IN)  :: field_loc ! (na,np_loc,nj,nky_loc,nkx_tot,nz_loc)
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:), INTENT(OUT) :: field_tot ! (na,np_tot,nj,nky_tot,nkx_tot,nz_tot) on rank 0
    COMPLEX(xp), DIMENSION(:),           ALLOCATABLE :: sendbuf, recv_p, recv_y
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: buff_pt    ! (na,np_tot,nj,nky_loc,nkx_tot,nz_loc) p roots
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: buff_pt_yt ! (na,np_tot,nj,nky_tot,nkx_tot,nz_loc) ky roots
    INTEGER, DIMENSION(num_procs_p)  :: cnt_p, dsp_cp
    INTEGER, DIMENSION(num_procs_ky) :: cnt_y, dsp_cy
    INTEGER, DIMENSION(num_procs_z)  :: cnt_z, dsp_cz
    INTEGER :: i_, k_, ia, ip, ij, iy, ix, iz, nblk, root_p, root_z, root_ky
    root_p = 0; root_z = 0; root_ky = 0
    !---- stage 1: along p, every rank sends its local block
    nblk = na_tot*nj_tot*nky_loc*nkx_tot*nz_loc ! elements per p index
    ALLOCATE(sendbuf(np_loc*nblk))
    sendbuf = RESHAPE(field_loc(1:na_tot,1:np_loc,1:nj_tot,1:nky_loc,1:nkx_tot,1:nz_loc), SHAPE(sendbuf))
    cnt_p  = rcv_p*nblk
    dsp_cp = dsp_p*nblk
    IF(rank_p .EQ. root_p) THEN
      ALLOCATE(recv_p(np_tot*nblk))
    ELSE
      ALLOCATE(recv_p(1))
    ENDIF
    CALL MPI_GATHERV(sendbuf, np_loc*nblk,   mpi_xp_c, &
                     recv_p, cnt_p, dsp_cp, mpi_xp_c, root_p, comm_p, ierr)
    DEALLOCATE(sendbuf)
    IF(rank_p .NE. root_p) RETURN
    !---- unpack: block i_ is (na,rcv_p(i_),nj,nky_loc,nkx_tot,nz_loc), p rows dsp_p(i_)+1..
    ALLOCATE(buff_pt(na_tot,np_tot,nj_tot,nky_loc,nkx_tot,nz_loc))
    DO i_ = 1,num_procs_p
      k_ = dsp_cp(i_)
      DO iz = 1,nz_loc
        DO ix = 1,nkx_tot
          DO iy = 1,nky_loc
            DO ij = 1,nj_tot
              DO ip = 1,rcv_p(i_)
                DO ia = 1,na_tot
                  k_ = k_ + 1
                  buff_pt(ia,dsp_p(i_)+ip,ij,iy,ix,iz) = recv_p(k_)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    DEALLOCATE(recv_p)
    !---- stage 2: along ky
    nblk = na_tot*np_tot*nj_tot*nkx_tot*nz_loc ! elements per ky index
    cnt_y  = rcv_y*nblk
    dsp_cy = dsp_y*nblk
    IF(rank_ky .EQ. root_ky) THEN
      ALLOCATE(recv_y(nky_tot*nblk))
    ELSE
      ALLOCATE(recv_y(1))
    ENDIF
    CALL MPI_GATHERV(buff_pt, nky_loc*nblk,  mpi_xp_c, &
                     recv_y, cnt_y, dsp_cy, mpi_xp_c, root_ky, comm_ky, ierr)
    DEALLOCATE(buff_pt)
    IF(rank_ky .NE. root_ky) RETURN
    !---- unpack: block i_ is (na,np_tot,nj,rcv_y(i_),nkx_tot,nz_loc), ky rows dsp_y(i_)+1..
    ALLOCATE(buff_pt_yt(na_tot,np_tot,nj_tot,nky_tot,nkx_tot,nz_loc))
    DO i_ = 1,num_procs_ky
      k_ = dsp_cy(i_)
      DO iz = 1,nz_loc
        DO ix = 1,nkx_tot
          DO iy = 1,rcv_y(i_)
            DO ij = 1,nj_tot
              DO ip = 1,np_tot
                DO ia = 1,na_tot
                  k_ = k_ + 1
                  buff_pt_yt(ia,ip,ij,dsp_y(i_)+iy,ix,iz) = recv_y(k_)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    DEALLOCATE(recv_y)
    !---- stage 3: along z, contiguous in field_tot
    nblk = na_tot*np_tot*nj_tot*nky_tot*nkx_tot ! elements per z index
    cnt_z  = rcv_z*nblk
    dsp_cz = dsp_z*nblk
    IF(rank_z .EQ. root_z) THEN
      CALL MPI_GATHERV(buff_pt_yt, nz_loc*nblk,   mpi_xp_c, &
                       field_tot,  cnt_z, dsp_cz, mpi_xp_c, root_z, comm_z, ierr)
    ELSE
      CALL MPI_GATHERV(buff_pt_yt, nz_loc*nblk,   mpi_xp_c, &
                       buff_pt_yt, cnt_z, dsp_cz, mpi_xp_c, root_z, comm_z, ierr)
    ENDIF
  END SUBROUTINE gather_pjxyz

  !!!!! This is a manual way to do MPI_BCAST !!!!!!!!!!!
  SUBROUTINE manual_3D_bcast(field_,n1,n2,n3)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n1,n2,n3
    COMPLEX(xp), DIMENSION(n1,n2,n3), INTENT(INOUT) :: field_
    COMPLEX(xp) :: buffer(n1,n2,n3)
    INTEGER     :: i_, root, count, i1,i2,i3
    root = 0
    count = n1*n2*n3
    IF (num_procs_p .GT. 1) THEN
      !! Broadcast phi to the other processes on the same k range (communicator along p)
      IF (rank_p .EQ. root) THEN
        ! Fill the buffer
        DO i3 = 1,n3
          DO i2 = 1,n2
            DO i1 = 1,n1
                buffer(i1,i2,i3) = field_(i1,i2,i3)
              ENDDO
          ENDDO
        ENDDO
        ! Send it to all the other processes
        DO i_ = 0,num_procs_p-1
          IF (i_ .NE. rank_p) &
          CALL MPI_SEND(buffer, count, mpi_xp_c, i_, 0, comm_p, ierr)
        ENDDO
      ELSE
        ! Recieve buffer from root
        CALL MPI_RECV(buffer, count, mpi_xp_c, root, 0, comm_p, MPI_STATUS_IGNORE, ierr)
        ! Write it in phi
        DO i3 = 1,n3
          DO i2 = 1,n2
            DO i1 = 1,n1
              field_(i1,i2,i3) = buffer(i1,i2,i3)
            ENDDO
          ENDDO
        ENDDO
      ENDIF
    ENDIF
  END SUBROUTINE manual_3D_bcast

  !!!!! This is a manual way to do MPI_BCAST !!!!!!!!!!!
  SUBROUTINE manual_0D_bcast(v)
    IMPLICIT NONE
    COMPLEX(xp), INTENT(INOUT) :: v
    COMPLEX(xp) :: buffer
    INTEGER     :: i_, root, count
    root = 0;
    count = 1;
    IF (num_procs_z .GT. 1) THEN
      !! Broadcast phi to the other processes on the same k range (communicator along p)
      IF (rank_z .EQ. root) THEN
        ! Fill the buffer
        buffer = v
        ! Send it to all the other processes
        DO i_ = 0,num_procs_z-1
          IF (i_ .NE. rank_z) &
          CALL MPI_SEND(buffer, count, mpi_xp_c, i_, 0, comm_z, ierr)
        ENDDO
      ELSE
        ! Recieve buffer from root
        CALL MPI_RECV(buffer, count, mpi_xp_c, root, 0, comm_z, MPI_STATUS_IGNORE, ierr)
        ! Write it in phi
        v = buffer
      ENDIF
    ENDIF
  END SUBROUTINE manual_0D_bcast

  ! Routine that exchange ghosts on one dimension
  SUBROUTINE exchange_ghosts_1D(f,nbr_L,nbr_R,np,ng)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: np,ng, nbr_L, nbr_R
    COMPLEX(xp), DIMENSION(:), INTENT(INOUT) :: f
    INTEGER :: ierr, first, last, ig
    first = 1 + ng/2
    last  = np + ng/2
    !!!!!!!!!!! Send ghost to right neighbour !!!!!!!!!!!!!!!!!!!!!!
    DO ig = 1,ng/2
      CALL mpi_sendrecv(f(last-(ig-1)), 1, mpi_xp_c, nbr_R, 14+ig, &
                           f(first-ig), 1, mpi_xp_c, nbr_L, 14+ig, &
                        comm0, MPI_STATUS_IGNORE, ierr)
    ENDDO
    !!!!!!!!!!! Send ghost to left neighbour !!!!!!!!!!!!!!!!!!!!!!
    DO ig = 1,ng/2
    CALL mpi_sendrecv(f(first+(ig-1)), 1, mpi_xp_c, nbr_L, 16+ig, &
                           f(last+ig), 1, mpi_xp_c, nbr_R, 16+ig, &
                      comm0, MPI_STATUS_IGNORE, ierr)
    ENDDO
  END SUBROUTINE exchange_ghosts_1D


  SUBROUTINE parallel_outputinputs(fid)
    ! Write the input parameters to the results_xx.h5 file
    USE futils, ONLY: attach, creatd
    IMPLICIT NONE
    INTEGER, INTENT(in) :: fid
    CHARACTER(len=256)  :: str
    WRITE(str,'(a)') '/data/input/parallel'
    CALL creatd(fid, 0,(/0/),TRIM(str),'MPI parallelization')
    CALL attach(fid, TRIM(str),    "num_procs",    num_procs)
    CALL attach(fid, TRIM(str),  "num_procs_p",  num_procs_p)
    CALL attach(fid, TRIM(str), "num_procs_ky", num_procs_ky)
    CALL attach(fid, TRIM(str),  "num_procs_z",  num_procs_z)
  END SUBROUTINE parallel_outputinputs

END MODULE parallel
