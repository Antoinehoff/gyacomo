MODULE restarts
USE basic
USE futils,          ONLY: openf, closef, getarr, getatt, isgroup,&
                           isdataset, getarrnd, putarrnd
USE grid, ONLY: local_Na,local_Na_offset,local_np,local_np_offset,&
  local_nj,local_nj_offset,local_nky,local_nky_offset,local_nkx,local_nkx_offset,&
  local_nz,local_nz_offset,ngp,ngj,ngz, deltap,&
  total_Na,total_Np,total_Nj,total_Nky,total_Nkx,total_Nz,ieven,&
  kyarray_full,kxarray_full,zarray, zarray_full, local_zmin, local_zmax ! for z interp
USE fields,          ONLY: moments, phi, psi
!USE time_integration
USE prec_const,      ONLY : xp,dp,PI, mpi_xp_c
USE output,          ONLY : out_restart_source, out_set_restarted, out_split_file
USE MPI
IMPLICIT NONE

CHARACTER(len=512), PUBLIC :: rstfile ! restart result file
INTEGER, PUBLIC            :: fidrst  ! FID for restart file
! The adaptive step controller at the checkpoint (adaptive_dt_init restores it):
! the step that produced the state, the failure threshold and the failure count
LOGICAL,  PUBLIC, PROTECTED :: cp_has_adt     = .FALSE.
REAL(xp), PUBLIC, PROTECTED :: cp_dt          = 0._xp
REAL(xp), PUBLIC, PROTECTED :: cp_dt_min      = 0._xp
INTEGER,  PUBLIC, PROTECTED :: cp_n_failures  = 0

PUBLIC :: load_moments!, write_restart

CONTAINS

  !******************************************************************************!
  !!!!!!! Fill initial moments value using the final state of a previous simulation
  !! The checkpoint is the frame n of -r: one file per species,
  !! <sim>-<species>_<n>.h5 (out_put_moments), N_a^{pj} as a legacy Gkeyll
  !! frame (re/im, j, p, z, ky, kx) with kx increasing; grid/kx_fft_index gives
  !! the FFT order of the code.
  !******************************************************************************!
  SUBROUTINE load_moments
    USE parallel, ONLY: comm0, rank_0, num_procs
    USE species,  ONLY: name
    IMPLICIT NONE
    CHARACTER(LEN=256) :: dset_name
    INTEGER :: nframe
    INTEGER,  DIMENSION(:), ALLOCATABLE :: kxi_cp
    REAL(dp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: w_cp
    REAL(xp):: time_cp
    INTEGER :: cstep_cp, jobnum_cp
    INTEGER :: deltap_cp
    INTEGER :: Np_cp, Nj_cp, Nkx_cp, Nky_cp, Nz_cp, Na_cp
    INTEGER :: ia,ip,ij,iky,ikx,iz, ierr
    INTEGER :: ia0,na_rd, ip0,np_rd, ij0,nj_rd, iy0,nky_rd, ix0,nkx_rd, ir, ncount
    INTEGER :: myblk(10), blk(10)
    INTEGER,     DIMENSION(:,:), ALLOCATABLE :: allblk
    COMPLEX(xp), DIMENSION(:),   ALLOCATABLE :: sendbuf
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: moments_loc
    INTEGER :: ipi,iji,izi,izg
    REAL(xp), DIMENSION(:), ALLOCATABLE :: ky_cp, kx_cp, z_cp
    REAL(xp):: zi, zj_cp, zjp1_cp
    INTEGER :: jz_cp, jz_cp_p1
    REAL(xp):: timer_tot_1,timer_tot_2, zerotoone
    INTEGER,  DIMENSION(:), ALLOCATABLE  :: z_idx_mapping
    REAL(xp), DIMENSION(:), ALLOCATABLE  :: z_cp_stretched
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: moments_cp
    CALL cpu_time(timer_tot_1)
    ! Checkpoint: the frame given with -r on the command line, one file per species
    CALL out_restart_source(name, nframe)
    rstfile   = out_split_file(TRIM(name(1)), nframe)
    dset_name = '/StructGridField'
    CALL speak("Resume from frame "//str(nframe)//" ("//TRIM(rstfile)//", one file per species)",0)
    ! Open file
#ifdef SINGLE_PRECISION
    CALL openf(rstfile, fidrst, mode='r', mpicomm=comm0)
#else
    CALL openf(rstfile, fidrst, mode='r', real_prec='d', mpicomm=comm0)
#endif
    ! Get the dimensions of the checkpoint moments (every species has its file)
    Na_cp = total_Na
    CALL getatt(fidrst,"/data/input/grid" ,  "Np", Np_cp)
    CALL getatt(fidrst,"/data/input/grid" ,  "Nj", Nj_cp)
    CALL getatt(fidrst,"/data/input/grid" , "Nky", Nky_cp)
    CALL getatt(fidrst,"/data/input/grid" , "Nkx", Nkx_cp)
    CALL getatt(fidrst,"/data/input/grid" ,  "Nz", Nz_cp)
    !! Check dimensional compatibility with the planned simulation
    IF(Na_cp  .NE. total_Na ) CALL speak("NOTE: Na  has changed",1)
    IF(Np_cp  .NE. total_Np ) CALL speak("NOTE: Np  has changed",1)
    IF(Nj_cp  .NE. total_Nj ) CALL speak("NOTE: Nj  has changed",1)
    IF(Nky_cp .NE. total_Nky) CALL speak("NOTE: Nky has changed",1)
    IF(Nkx_cp .NE. total_Nkx) CALL speak("NOTE: Nkx has changed",1)
    IF(Nz_cp  .NE. total_Nz)  CALL speak("NOTE: Nz  has changed",1)
    ! Get the x,y fourier modes and the z space and check grids
    ALLOCATE(ky_cp(Nky_cp),kx_cp(Nkx_cp),z_cp(Nz_cp))
    CALL getarr(fidrst,"/grid/ky",ky_cp)
    CALL getarr(fidrst,"/grid/kx",kx_cp)   ! increasing order
    CALL getarr(fidrst,"/grid/z" , z_cp)
    ! check changes (grid steps: kx_cp is sorted, kxarray_full in FFT order)
    IF(Nky_cp .GT. 1 .AND. total_Nky .GT. 1) THEN
      IF(ABS(ky_cp(2)-kyarray_full(2)) .GT. 1e-3) CALL speak("NOTE: Ly  has changed",1)
    ENDIF
    IF(Nkx_cp .GT. 1 .AND. total_Nkx .GT. 1) THEN
      IF(ABS((kx_cp(2)-kx_cp(1))-(kxarray_full(2)-kxarray_full(1))) .GT. 1e-3) CALL speak("NOTE: Lx  has changed",1)
    ENDIF
    IF(ABS(z_cp(1) - zarray_full(1)) .GT. 1e-3) CALL speak("NOTE: Lz  has changed",1)
    ! compute the mapping for z grid adaptation
    IF(Nz_cp .GT. 1) THEN
      ALLOCATE(z_idx_mapping(total_Nz+1),z_cp_stretched(Nz_cp+1)) ! we allocate them +1 for periodicity
      CALL z_grid_mapping(total_nz,Nz_cp,zarray_full,z_idx_mapping,z_cp_stretched)
    ENDIF
    !! 
    CALL getatt(fidrst,"/data/input/grid" ,"deltap",deltap_cp)
    IF(deltap_cp .NE. deltap) &
      ERROR STOP "!! cannot change deltap in a restart, not implemented !!"

    ! Read time dependent attributes to continue simulation
    CALL getatt(fidrst, dset_name,  'cstep', cstep_cp)
    CALL getatt(fidrst, dset_name,   'time', time_cp)
    CALL getatt(fidrst, dset_name, 'jobnum', jobnum_cp)
    ! Set the cstep, step, time and iframnd variables in basic from the checkpoint
    CALL set_basic_cp(cstep_cp,time_cp,jobnum_cp)
    CALL out_set_restarted(.TRUE.)
    CALL speak('.. restart from t = '//str(time),1)
    ! Read state of system from checkpoint file.
    CALL closef(fidrst) ! the collective handle; rank 0 reopens the file alone
    CALL read_adt_state(rstfile)
    CALL cp_block(local_na_offset,  local_na,  Na_cp,  ia0, na_rd)
    CALL cp_block(local_np_offset,  local_np,  Np_cp,  ip0, np_rd)
    CALL cp_block(local_nj_offset,  local_nj,  Nj_cp,  ij0, nj_rd)
    CALL cp_block(local_nky_offset, local_nky, Nky_cp, iy0, nky_rd)
    CALL cp_block(local_nkx_offset, local_nkx, Nkx_cp, ix0, nkx_rd)
    myblk = (/ia0, na_rd, ip0, np_rd, ij0, nj_rd, iy0, nky_rd, ix0, nkx_rd/)
    ALLOCATE(allblk(10,num_procs))
    CALL MPI_GATHER(myblk, 10, MPI_INTEGER, allblk, 10, MPI_INTEGER, 0, comm0, ierr)
    CALL allocate_array(moments_loc, 1,na_rd, 1,np_rd, 1,nj_rd, 1,nky_rd, 1,nkx_rd, 1,Nz_cp)
    IF (rank_0 .EQ. 0) THEN
      CALL allocate_array(moments_cp, 1,Na_cp, 1,Np_cp, 1,Nj_cp, 1,Nky_cp, 1,Nkx_cp, 1,Nz_cp)
      ALLOCATE(w_cp(2,Nj_cp,Np_cp,Nz_cp,Nky_cp,Nkx_cp), kxi_cp(Nkx_cp))
      DO ia = 1,Na_cp
        rstfile = out_split_file(TRIM(name(ia)), nframe)
        CALL openf(rstfile, fidrst, mode='r', real_prec='d')
        CALL getarr(fidrst, dset_name, w_cp)
        CALL getarr(fidrst, "/grid/kx_fft_index", kxi_cp)
        CALL closef(fidrst)
        DO iz = 1,Nz_cp
          DO ikx = 1,Nkx_cp
            DO iky = 1,Nky_cp
              DO ij = 1,Nj_cp
                DO ip = 1,Np_cp
                  moments_cp(ia,ip,ij,iky,ikx,iz) = CMPLX(w_cp(1,ij,ip,iz,iky,kxi_cp(ikx)), &
                                                          w_cp(2,ij,ip,iz,iky,kxi_cp(ikx)), xp)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      DEALLOCATE(w_cp, kxi_cp)
      DO ir = 0,num_procs-1
        blk    = allblk(:,ir+1)
        ncount = blk(2)*blk(4)*blk(6)*blk(8)*blk(10)*Nz_cp
        IF (ncount .EQ. 0) CYCLE
        IF (ir .EQ. 0) THEN
          moments_loc = moments_cp(blk(1)+1:blk(1)+blk(2), blk(3)+1:blk(3)+blk(4), &
                                   blk(5)+1:blk(5)+blk(6), blk(7)+1:blk(7)+blk(8), &
                                   blk(9)+1:blk(9)+blk(10), :)
        ELSE
          ALLOCATE(sendbuf(ncount))
          sendbuf = RESHAPE(moments_cp(blk(1)+1:blk(1)+blk(2), blk(3)+1:blk(3)+blk(4), &
                                       blk(5)+1:blk(5)+blk(6), blk(7)+1:blk(7)+blk(8), &
                                       blk(9)+1:blk(9)+blk(10), :), (/ncount/))
          CALL MPI_SEND(sendbuf, ncount, mpi_xp_c, ir, 0, comm0, ierr)
          DEALLOCATE(sendbuf)
        ENDIF
      ENDDO
      DEALLOCATE(moments_cp)
    ELSEIF (SIZE(moments_loc) .GT. 0) THEN
      CALL MPI_RECV(moments_loc, SIZE(moments_loc), mpi_xp_c, 0, 0, comm0, MPI_STATUS_IGNORE, ierr)
    ENDIF
    DEALLOCATE(allblk)
    moments     = 0._xp;
    x: DO ikx=1,local_nkx
      y: DO iky=1,local_nky
        j: DO ij=1,local_nj
        iji  = ij + ngj/2
          p: DO ip=1,local_np
          ipi  = ip + ngp/2
            a: DO ia=1,local_na
              z: DO iz = 1,local_nz
              izi     = iz + ngz/2           ! local interior index (for ghosted arrays)
              izg     = iz + local_nz_offset ! global index
              ! Checks that data exists (allows to extend the arrays if needed)
              IF((ia.LE.na_rd).AND.(ip.LE.np_rd).AND.(ij.LE.nj_rd).AND.(iky.LE.nky_rd).AND.(ikx.LE.nkx_rd)) THEN
                  IF(Nz_cp .GT. 1) THEN ! interpolate
                    zi      = zarray(izi,ieven)           ! position (=zarray_full(izg))
                    ! Bracketing nodes of the stretched checkpoint grid. The
                    ! upper one wraps around since the z domain is periodic.
                    jz_cp    = z_idx_mapping(izg)
                    jz_cp_p1 = MODULO(jz_cp,Nz_cp) + 1
                    zj_cp   = z_cp_stretched(jz_cp)
                    zjp1_cp = z_cp_stretched(jz_cp+1)
                    zerotoone = (zi - zj_cp)/(zjp1_cp-zj_cp) ! weight for interpolation
                    moments(ia,ipi,iji,iky,ikx,izi,:) = &
                    (1._xp-zerotoone) *moments_loc(ia,ip,ij,iky,ikx,jz_cp)&
                    +       zerotoone *moments_loc(ia,ip,ij,iky,ikx,jz_cp_p1)
                  ELSE ! copy on all planes
                    moments(ia,ipi,iji,iky,ikx,izi,:) = moments_loc(ia,ip,ij,iky,ikx,1)
                  ENDIF
                ELSE
                  moments(ia,ipi,iji,iky,ikx,izi,:) = 0._xp
                ENDIF
              ENDDO z
            ENDDO a
          ENDDO p
        ENDDO j
      ENDDO y
    ENDDO x
    !! deallocate the local block of the checkpoint
    DEALLOCATE(moments_loc)
    CALL speak("Reading from restart file "//TRIM(rstfile)//" completed!",1)
    CALL mpi_barrier(MPI_COMM_WORLD, ierr)
    ! stop time measurement
    CALL cpu_time(timer_tot_2)
    CALL speak('** Total load time : '// str(timer_tot_2 - timer_tot_1)//' **',1)
  END SUBROUTINE load_moments
  !******************************************************************************!
  !> The state of the adaptive step controller stored with the checkpoint (a
  !! checkpoint of a fixed-dt run, or an older one, has none: the controller
  !! then starts afresh)
  SUBROUTINE read_adt_state(fname)
    USE output_io, ONLY: io_read_attr_r
    USE parallel,  ONLY: my_id
    CHARACTER(len=*), INTENT(IN) :: fname
    REAL(dp) :: v(4)
    LOGICAL  :: ok1, ok2, ok3
    INTEGER  :: ierr
    v = 0._dp
    IF (my_id .EQ. 0) THEN   ! root attributes of the (closed) checkpoint file
      CALL io_read_attr_r(fname, 'dt',                  v(1), ok1)
      CALL io_read_attr_r(fname, 'adaptive_dt_min',     v(2), ok2)
      CALL io_read_attr_r(fname, 'adaptive_n_failures', v(3), ok3)
      IF (ok1 .AND. ok2 .AND. ok3) v(4) = 1._dp
    ENDIF
    CALL MPI_BCAST(v, 4, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    cp_has_adt = (v(4) .GT. 0.5_dp)
    IF (cp_has_adt) THEN
      cp_dt = REAL(v(1),xp); cp_dt_min = REAL(v(2),xp); cp_n_failures = NINT(v(3))
    ENDIF
  END SUBROUTINE read_adt_state
  !******************************************************************************!
  !> Block of the checkpoint array this rank needs along one dimension: its
  !! local range cut at the checkpoint size, as a 0-based offset and a count
  !! (0 when the rank lies entirely beyond the checkpoint).
  SUBROUTINE cp_block(offset, nloc, ncp, i0, nrd)
    INTEGER, INTENT(IN)  :: offset, nloc, ncp
    INTEGER, INTENT(OUT) :: i0, nrd
    i0  = offset
    nrd = MAX(0, MIN(offset+nloc, ncp) - offset)
  END SUBROUTINE cp_block
  !******************************************************************************!
  ! Auxiliary routine
  SUBROUTINE z_grid_mapping(Nz_new,Nz_cp,zarray_new,z_idx_mapping, z_cp_stretched)
    ! Adapt check point to new zgrid when dz is kept constant
    ! We adapt the data in z by stretching and interpolating it to the new grid
    !                   o_o_o_o_o_o_o             checkpoint grid
    !                   1 2 3 4 5 6 7
    !
    ! x_____x_____x_____x_____x_____x_____x_____x new grid
    ! 1     2     3     4     5     6     7     8
    ! V                                         V (start and end are fixed)
    ! o______o______o______o______o______o______o stretched checkpoint grid (dz_s = Lz_new/Nzcp)
    ! 1      2      3      4      5      6      7 
    ! 
    ! 1_____1_____2_____3_____4_____5_____6_____7 left index mapping in z_idx_mapping
      INTEGER,  INTENT(IN) :: Nz_new, Nz_cp
      REAL(xp), DIMENSION(Nz_new),   INTENT(IN) :: zarray_new
      INTEGER,  DIMENSION(Nz_new+1), INTENT(OUT) :: z_idx_mapping
      REAL(xp), DIMENSION(Nz_cp+1) , INTENT(OUT) :: z_cp_stretched
      ! local variables
      INTEGER :: iz_new, jz_cp
      REAL(xp):: zi, zj_cp, dz_s, dz_new
      LOGICAL :: in_interval
      ! stretched checkpoint grid interval 
      dz_s  = (zarray_new(Nz_new)-zarray_new(1))/(Nz_cp-1) 
      dz_new= (zarray_new(Nz_new)-zarray_new(1))/(Nz_new-1) 
      IF(ABS(dz_s-dz_new) .LT. EPSILON(dz_s)) THEN
        DO iz_new = 1,Nz_new
          z_cp_stretched(iz_new) = zarray_new(iz_new)
          z_idx_mapping(iz_new)  = iz_new
        ENDDO
        ! Periodic image of the first node, one step beyond the last one, so
        ! that the last interval has the same width as the others
        z_cp_stretched(Nz_new+1) = z_cp_stretched(Nz_new) + dz_s
        z_idx_mapping(Nz_new+1)  = 1
      ELSE ! Strech the grid
        ! We loop over each new z grid points 
        DO iz_new = 1,Nz_new
          zi = zarray_new(iz_new) ! current position
          ! Loop over the stretched checkpoint grid to find the right interval
          zj_cp = zarray_new(1) ! init cp grid position
          jz_cp = 1             ! init cp grid index
          in_interval = .FALSE. ! flag to check if we stand in the interval
          DO WHILE (.NOT. in_interval)
            in_interval = (zi .GE. zj_cp) .AND. (zi .LT. zj_cp+dz_s)
            ! Increment
            zj_cp = zj_cp + dz_s
            jz_cp = jz_cp + 1
            IF(jz_cp .GT. Nz_cp+1) ERROR STOP "STOP: could not adapt grid .."
          ENDDO ! per construction the while loop should always top
          z_idx_mapping(iz_new) = jz_cp-1 ! The last index was one too much so we store the one before
        ENDDO
        ! we build explicitly the stretched cp grid for output and double check
        DO jz_cp = 1,Nz_cp
          z_cp_stretched(jz_cp) = zarray_new(1) + (jz_cp-1)*dz_s
        ENDDO
        ! Periodicity: the extra node is the periodic image of the first one,
        ! one step beyond the last, so that the last interval keeps width dz_s
        z_cp_stretched(Nz_cp+1) = z_cp_stretched(Nz_cp) + dz_s
        z_idx_mapping (Nz_new+1) = z_idx_mapping(1)
        ! Check that the start and the end of the grids are the same
        IF(.NOT.((abs(z_cp_stretched(1)-zarray_new(1)) .LT. 1e-3) .AND. &
                 (abs(z_cp_stretched(Nz_cp)-zarray_new(Nz_new)) .LT. 1e-3))) &
          ERROR STOP "Failed to stretch the cp grid"
      ENDIF
    END SUBROUTINE z_grid_mapping
END MODULE restarts
