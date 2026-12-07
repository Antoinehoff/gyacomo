MODULE output
  !   Where the diagnostics go: the stream registry and the output policy.
  !
  !   The diagnostics module computes and gathers the quantities and hands
  !   them to this module through calls that are the same for both styles:
  !     out_open, out_header_done           start: open, then (after the header
  !                                         content is written) close the header
  !     out_declare_group(group)            'var0d','profiler','var2d','var3d','var5d'
  !     out_register_series / _frame        declare a stream. Every quantity the
  !                                         code knows is declared, the inactive
  !                                         ones too, so that a restart can tidy
  !                                         up the files of all of them.
  !     out_point(group)                    a new 0d sample (time, cstep)
  !     out_push(id, values)                one row of a time series
  !     out_frame_begin(kind) / _end(kind)  a new 2d/3d/5d frame
  !     out_put_frame(id, array)            one quantity of the current frame
  !     out_put_moments(array)              the 5d moments (also the checkpoint)
  !     out_close_begin, out_close_end      end: the header is reopened in
  !                                         between for the final attributes
  !   All ranks make these calls (the arrays are meaningful on rank 0, after
  !   the gathers of the caller).
  !
  !   output_style = 'single': the single outputs_XX.h5 of before, written
  !     through futils on all ranks (MPI-IO, ionode=0), with the same paths.
  !   output_style = 'split' (default): Gkeyll-like, all files written by rank 0
  !     in output_dir, each closed as soon as written:
  !       <sim>-header_<jobnum>.h5    input parameters, grids, metric
  !       <sim>-<quantity>_<frame>.h5 one quantity of one 2d/3d frame, in the
  !                                   legacy Gkeyll HDF5 layout (postgkyl reads it)
  !       <sim>-moments_<frame>.h5    5d moments = restart checkpoint
  !       <sim>-<series>.h5           a time series (legacy Gkeyll DataStruct),
  !                                   buffered, appended every flush_every 0d
  !                                   samples, flush_seconds, at every frame
  !     A restart continues the same timeline (see prepare_timeline).
  USE prec_const, ONLY: xp, dp
  USE hdf5,       ONLY: HID_T
  USE output_io
  IMPLICIT NONE
  PRIVATE

  !---------------------------------------------------------- configuration
  CHARACTER(len=16),  PUBLIC, PROTECTED :: output_style  = 'split'
  CHARACTER(len=256), PUBLIC, PROTECTED :: output_dir    = 'outputs'
  CHARACTER(len=64),  PUBLIC, PROTECTED :: sim_name      = 'gyacomo'
  INTEGER,            PUBLIC, PROTECTED :: flush_every   = 100
  REAL(dp),           PUBLIC, PROTECTED :: flush_seconds = 60._dp
  LOGICAL :: write_dp = .TRUE.
  CHARACTER(len=256), PUBLIC, PROTECTED :: resfile = ''  ! name of the 'single' file
  ! futils id of the 'single' file (all ranks), or of the split header while
  ! it is open (rank 0); -1 otherwise
  INTEGER,            PUBLIC, PROTECTED :: fidres  = -1

  ! 'single' layout of a series
  INTEGER, PARAMETER, PUBLIC :: LAY_SCALAR  = 1 ! /data/var0d/<name>, one value per sample
  INTEGER, PARAMETER, PUBLIC :: LAY_FLAT    = 2 ! /data/var0d/<name>, ncomp values appended per sample
  INTEGER, PARAMETER, PUBLIC :: LAY_MATRIX  = 3 ! /data/var0d/<name>, (ncomp, nsamples)
  INTEGER, PARAMETER, PUBLIC :: LAY_PERCOMP = 4 ! /<group>/<comp>, one dataset per component
  ! shape of a frame quantity (as GYACOMO stores it)
  INTEGER, PARAMETER, PUBLIC :: SH_FIELD     = 1 ! (ky,kx[,z])
  INTEGER, PARAMETER, PUBLIC :: SH_SPEC_KYKX = 2 ! (a,ky,kx[,z])
  INTEGER, PARAMETER, PUBLIC :: SH_SPEC_PJ   = 3 ! (a,p,j[,z])

  !--------------------------------------------------------------- streams
  INTEGER, PARAMETER :: NSMAX = 64, NMETA = 96
  TYPE :: series_t
    CHARACTER(len=64)  :: name  = ''
    CHARACTER(len=160) :: desc  = ''
    CHARACTER(len=16)  :: group = 'var0d'
    INTEGER :: ncomp  = 1
    INTEGER :: layout = LAY_SCALAR
    LOGICAL :: active = .TRUE.
    CHARACTER(len=64), ALLOCATABLE :: comps(:)
    INTEGER :: nbuf = 0
    LOGICAL :: on_disk = .FALSE.   ! its file belongs to this timeline: append to it
    REAL(dp), ALLOCATABLE :: t(:), cs(:), rows(:,:)
    INTEGER,  ALLOCATABLE :: jb(:)
  END TYPE series_t
  TYPE :: frame_t
    CHARACTER(len=64)  :: name = ''          ! 'single' dataset group
    CHARACTER(len=64)  :: fname = ''         ! split file quantity
    CHARACTER(len=160) :: desc = ''
    INTEGER :: kind  = 3
    INTEGER :: shape = SH_FIELD
    LOGICAL :: active = .TRUE.
    LOGICAL :: time_attr = .FALSE. ! 'single': attach the time to the dataset
  END TYPE frame_t
  TYPE(series_t), TARGET :: series(NSMAX)
  TYPE(frame_t)          :: frames(NSMAX)
  INTEGER :: nseries = 0, nframes = 0
  LOGICAL :: group_done(5) = .FALSE.  ! 'single' groups created: var0d,var2d,var3d,var5d,profiler

  ! run metadata copied into every split file
  CHARACTER(len=64)  :: mk_s(NMETA), mk_r(NMETA), mk_i(NMETA)
  CHARACTER(len=512) :: mv_s(NMETA)
  REAL(dp)           :: mv_r(NMETA)
  INTEGER            :: mv_i(NMETA)
  INTEGER            :: nm_s = 0, nm_r = 0, nm_i = 0

  ! grids of the frames (out_set_grids)
  REAL(dp), ALLOCATABLE :: kx_fft(:), kx_sorted(:), ky_g(:), z_g(:), p_g(:), j_g(:)
  INTEGER,  ALLOCATABLE :: kx_pos(:)      ! position of the FFT-ordered kx(i) in kx_sorted
  CHARACTER(len=64), ALLOCATABLE :: spec_names(:)
  INTEGER :: g_na=1, g_deltap=1

  ! state
  LOGICAL  :: opened     = .FALSE.
  LOGICAL  :: restarted  = .FALSE.  ! the state was loaded from a checkpoint
  LOGICAL  :: skip_first = .FALSE.  ! split restart: no periodic output at kstep 0
  INTEGER  :: points_since_flush = 0
  REAL(dp) :: last_flush_wtime = 0._dp
  REAL(dp) :: io_seconds = 0._dp    ! wall time spent writing split files (rank 0)
  REAL(dp) :: cur_t = 0._dp, cur_cs = 0._dp
  INTEGER  :: cur_job = 0
  INTEGER  :: cur_frame(5) = 0       ! split file index of the current 2d/3d/5d frame
  CHARACTER(len=512) :: superseded_dir = ''

  PUBLIC :: out_configure, out_is_split, out_is_writer, out_header_writer, out_set_grids, &
            out_meta, out_open, out_start, out_header_done, out_close_begin, out_close_end, &
            out_declare_group, out_register_series, out_register_frame, out_point, &
            out_push, out_flush, out_frame_begin, out_frame_end, out_put_frame, &
            out_put_moments, out_restart_source, out_set_restarted, out_skip_initial, &
            out_io_seconds, out_split_file, out_write_geometry

  INTERFACE out_meta
    MODULE PROCEDURE meta_s, meta_r, meta_i
  END INTERFACE out_meta

  INTERFACE out_put_frame
    MODULE PROCEDURE put_frame_c2, put_frame_c3, put_frame_c4
  END INTERFACE out_put_frame

CONTAINS

  !=========================================================== configuration
  SUBROUTINE out_configure(style, dir, name, fevery, fseconds, wdp)
    CHARACTER(len=*), INTENT(IN) :: style, dir, name
    INTEGER,          INTENT(IN) :: fevery
    REAL(xp),         INTENT(IN) :: fseconds
    LOGICAL,          INTENT(IN) :: wdp
    SELECT CASE (TRIM(style))
    CASE ('split', 'single')
      output_style = TRIM(style)
    CASE DEFAULT
      ERROR STOP ">> ERROR << DIAGNOSTICS: output_style must be 'split' or 'single'"
    END SELECT
    output_dir = dir
    IF (LEN_TRIM(output_dir) .EQ. 0) output_dir = '.'
    sim_name = name
    IF (LEN_TRIM(sim_name) .EQ. 0) sim_name = 'gyacomo'
    IF (INDEX(sim_name, '-') .GT. 0) &
      ERROR STOP ">> ERROR << DIAGNOSTICS: sim_name cannot contain '-' (it separates the name from the quantity)"
    flush_every   = MAX(fevery, 1)
    flush_seconds = REAL(fseconds, dp)
    write_dp      = wdp
  END SUBROUTINE out_configure

  LOGICAL FUNCTION out_is_split()
    out_is_split = (TRIM(output_style) .EQ. 'split')
  END FUNCTION out_is_split

  !> Ranks that make file calls: all of them in 'single' (MPI-IO), rank 0
  !! alone in 'split'.
  LOGICAL FUNCTION out_is_writer()
    USE parallel, ONLY: my_id
    out_is_writer = (.NOT. out_is_split()) .OR. (my_id .EQ. 0)
  END FUNCTION out_is_writer

  !> Ranks that write into fidres (the 'single' file or the split header) now.
  LOGICAL FUNCTION out_header_writer()
    out_header_writer = out_is_writer() .AND. (fidres .GE. 0)
  END FUNCTION out_header_writer

  !> No periodic output at kstep = 0 of a split restart: the run that wrote
  !! the checkpoint already wrote the samples and frames of that time.
  LOGICAL FUNCTION out_skip_initial()
    out_skip_initial = skip_first
  END FUNCTION out_skip_initial

  REAL(dp) FUNCTION out_io_seconds()
    out_io_seconds = io_seconds
  END FUNCTION out_io_seconds

  SUBROUTINE out_set_restarted(flag)
    LOGICAL, INTENT(IN) :: flag
    restarted = flag
  END SUBROUTINE out_set_restarted

  !> Path of a split file: <dir>/<sim>-<quantity>[_<frame>].h5
  FUNCTION out_split_file(quantity, frame) RESULT(f)
    CHARACTER(len=*),  INTENT(IN) :: quantity
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    CHARACTER(len=512) :: f
    CHARACTER(len=16)  :: num
    f = TRIM(output_dir)//'/'//TRIM(sim_name)//'-'//TRIM(quantity)
    IF (PRESENT(frame)) THEN
      WRITE(num,'(I0)') frame
      f = TRIM(f)//'_'//TRIM(num)
    ENDIF
    f = TRIM(f)//'.h5'
  END FUNCTION out_split_file

  !> Grids and species of the frames, as GYACOMO stores them (kx FFT-ordered).
  SUBROUTINE out_set_grids(kx, ky, z, p, j, names, deltap)
    REAL(xp),         INTENT(IN) :: kx(:), ky(:), z(:), p(:), j(:)
    CHARACTER(len=*), INTENT(IN) :: names(:)
    INTEGER,          INTENT(IN) :: deltap
    INTEGER :: i, k, imin, n
    LOGICAL, ALLOCATABLE :: used(:)
    IF (ALLOCATED(kx_fft)) DEALLOCATE(kx_fft, kx_sorted, kx_pos, ky_g, z_g, p_g, j_g, spec_names)
    n = SIZE(kx)
    ALLOCATE(kx_fft(n), kx_sorted(n), kx_pos(n), ky_g(SIZE(ky)), z_g(SIZE(z)), p_g(SIZE(p)), j_g(SIZE(j)))
    ALLOCATE(spec_names(SIZE(names)))
    kx_fft = REAL(kx,dp); ky_g = REAL(ky,dp); z_g = REAL(z,dp); p_g = REAL(p,dp); j_g = REAL(j,dp)
    spec_names = names
    g_na = SIZE(names); g_deltap = deltap
    ! increasing kx: kx_sorted(kx_pos(i)) = kx_fft(i)
    ALLOCATE(used(n)); used = .FALSE.
    DO k = 1, n
      imin = 0
      DO i = 1, n
        IF (used(i)) CYCLE
        IF (imin .EQ. 0) THEN
          imin = i
        ELSEIF (kx_fft(i) .LT. kx_fft(imin)) THEN
          imin = i
        ENDIF
      ENDDO
      used(imin)   = .TRUE.
      kx_sorted(k) = kx_fft(imin)
      kx_pos(imin) = k
    ENDDO
    DEALLOCATE(used)
  END SUBROUTINE out_set_grids

  !-------------------------------------------------------------- metadata
  SUBROUTINE meta_s(key, val)
    CHARACTER(len=*), INTENT(IN) :: key, val
    INTEGER :: k
    k = find(mk_s, nm_s, key)
    IF (k .EQ. 0) THEN
      IF (nm_s .GE. NMETA) RETURN
      nm_s = nm_s + 1; k = nm_s; mk_s(k) = key
    ENDIF
    mv_s(k) = val
  END SUBROUTINE meta_s
  SUBROUTINE meta_r(key, val)
    CHARACTER(len=*), INTENT(IN) :: key
    REAL(xp),         INTENT(IN) :: val
    INTEGER :: k
    k = find(mk_r, nm_r, key)
    IF (k .EQ. 0) THEN
      IF (nm_r .GE. NMETA) RETURN
      nm_r = nm_r + 1; k = nm_r; mk_r(k) = key
    ENDIF
    mv_r(k) = REAL(val,dp)
  END SUBROUTINE meta_r
  SUBROUTINE meta_i(key, val)
    CHARACTER(len=*), INTENT(IN) :: key
    INTEGER,          INTENT(IN) :: val
    INTEGER :: k
    k = find(mk_i, nm_i, key)
    IF (k .EQ. 0) THEN
      IF (nm_i .GE. NMETA) RETURN
      nm_i = nm_i + 1; k = nm_i; mk_i(k) = key
    ENDIF
    mv_i(k) = val
  END SUBROUTINE meta_i
  INTEGER FUNCTION find(keys, n, key)
    CHARACTER(len=*), INTENT(IN) :: keys(:), key
    INTEGER,          INTENT(IN) :: n
    INTEGER :: k
    find = 0
    DO k = 1, n
      IF (TRIM(keys(k)) .EQ. TRIM(key)) THEN
        find = k
        RETURN
      ENDIF
    ENDDO
  END FUNCTION find

  SUBROUTINE generic_meta
    USE basic, ONLY: day_and_time_str
    INCLUDE 'srcinfo/srcinfo.h'
    CALL out_meta('code',       'gyacomo')
    CALL out_meta('sim',        TRIM(sim_name))
    CALL out_meta('changeset',  TRIM(VERSION))
    CALL out_meta('branch',     TRIM(BRANCH))
    CALL out_meta('builddate',  TRIM(EXECDATE))
    CALL out_meta('host',       TRIM(HOST))
    CALL out_meta('rundate',    TRIM(day_and_time_str()))
    CALL out_meta('value_form', 'nodal')
    CALL out_meta('poly_order', 0)
  END SUBROUTINE generic_meta

  !> Run metadata and the keys of this file, through the HDF5 sink
  SUBROUTINE write_meta_io(fid, quantity, desc, frame)
    USE basic, ONLY: time, cstep, dt, jobnum
    INTEGER(HID_T),    INTENT(IN) :: fid
    CHARACTER(len=*),  INTENT(IN) :: quantity, desc
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    INTEGER :: k
    DO k = 1, nm_s; CALL io_attr(fid, '/', TRIM(mk_s(k)), TRIM(mv_s(k))); ENDDO
    DO k = 1, nm_r; CALL io_attr(fid, '/', TRIM(mk_r(k)), mv_r(k));       ENDDO
    DO k = 1, nm_i; CALL io_attr(fid, '/', TRIM(mk_i(k)), mv_i(k));       ENDDO
    CALL io_attr(fid, '/', 'quantity',    TRIM(quantity))
    CALL io_attr(fid, '/', 'description', TRIM(desc))
    CALL io_attr(fid, '/', 'jobnum',      jobnum)
    IF (PRESENT(frame)) THEN
      CALL io_attr(fid, '/', 'frame', frame)
      CALL io_attr(fid, '/', 'time',  REAL(time,dp))
      CALL io_attr(fid, '/', 'cstep', cstep)
      CALL io_attr(fid, '/', 'dt',    REAL(dt,dp))
    ENDIF
  END SUBROUTINE write_meta_io

  !> The same through futils (header and moments files)
  SUBROUTINE write_meta_futils(fid, quantity, desc, frame)
    USE basic,  ONLY: time, cstep, dt, jobnum
    USE futils, ONLY: attach
    INTEGER,           INTENT(IN) :: fid
    CHARACTER(len=*),  INTENT(IN) :: quantity, desc
    INTEGER, OPTIONAL, INTENT(IN) :: frame
    INTEGER :: k
    DO k = 1, nm_s; CALL attach(fid, '/', TRIM(mk_s(k)), TRIM(mv_s(k))); ENDDO
    DO k = 1, nm_r; CALL attach(fid, '/', TRIM(mk_r(k)), mv_r(k));       ENDDO
    DO k = 1, nm_i; CALL attach(fid, '/', TRIM(mk_i(k)), mv_i(k));       ENDDO
    CALL attach(fid, '/', 'quantity',    TRIM(quantity))
    CALL attach(fid, '/', 'description', TRIM(desc))
    CALL attach(fid, '/', 'jobnum',      jobnum)
    IF (PRESENT(frame)) THEN
      CALL attach(fid, '/', 'frame', frame)
      CALL attach(fid, '/', 'time',  REAL(time,dp))
      CALL attach(fid, '/', 'cstep', cstep)
      CALL attach(fid, '/', 'dt',    REAL(dt,dp))
    ENDIF
  END SUBROUTINE write_meta_futils

  !============================================================ open / close
  !> Open the output. 'single': create outputs_XX.h5 on all ranks (the
  !! streams registered next create their datasets in it). 'split': create
  !! output_dir. Then register the streams and call out_start.
  SUBROUTINE out_open
    USE basic,    ONLY: jobnum, speak
    USE parallel, ONLY: my_id, comm0
    USE futils,   ONLY: creatf
    IF (opened) RETURN
    opened = .TRUE.
    CALL generic_meta
    IF (.NOT. out_is_split()) THEN
      IF(jobnum .LE. 99) THEN
        WRITE(resfile,'(a,a1,i2.2,a3)') 'outputs','_',jobnum,'.h5'
      ELSE
        WRITE(resfile,'(a,a1,i0,a3)')   'outputs','_',jobnum,'.h5'
      ENDIF
      IF (write_dp) THEN
        CALL creatf(resfile, fidres, real_prec='d', mpicomm=comm0)
      ELSE
        CALL creatf(resfile, fidres, mpicomm=comm0)
      END IF
      CALL speak(TRIM(resfile)//' created',2)
      RETURN
    ENDIF
    IF (my_id .EQ. 0) THEN
      CALL io_init
      CALL io_mkdir(output_dir)
    ENDIF
  END SUBROUTINE out_open

  !> Once every stream is registered. 'split' (rank 0): make output_dir one
  !! timeline (see prepare_timeline) and create the header, into which the
  !! caller then writes where out_header_writer() is true, before calling
  !! out_header_done. No-op in 'single' (its file is fidres since out_open).
  SUBROUTINE out_start
    USE basic,    ONLY: jobnum, speak
    USE parallel, ONLY: my_id
    USE futils,   ONLY: creatf
    USE cli,      ONLY: cli_restart_frame
    USE mpi
    CHARACTER(len=512) :: f
    INTEGER :: ierr
    IF (.NOT. out_is_split()) RETURN
    cur_job    = jobnum
    ! a -r restart continues a split timeline that already holds the samples
    ! and frames of the restart time; a legacy (job2load) restart starts one
    skip_first = restarted .AND. (cli_restart_frame() .GE. -1)
    IF (my_id .EQ. 0) THEN
      CALL prepare_timeline
      f = out_split_file('header', jobnum)
      IF (write_dp) THEN
        CALL creatf(f, fidres, real_prec='d')
      ELSE
        CALL creatf(f, fidres)
      ENDIF
      CALL write_meta_futils(fidres, 'header', 'input parameters, grids and metric of the run')
      CALL speak(TRIM(f)//' created',2)
      last_flush_wtime = MPI_WTIME()
    ENDIF
    CALL bcast_counters
    CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
  END SUBROUTINE out_start

  !> The header content is written: split closes the header ('single' keeps
  !! its file open for the whole run).
  SUBROUTINE out_header_done
    USE futils, ONLY: closef
    IF (out_is_split() .AND. (fidres .GE. 0)) THEN
      CALL closef(fidres)
      fidres = -1
    ENDIF
  END SUBROUTINE out_header_done

  !> End of the run, part 1: flush the series and (split) reopen the header,
  !! so that the caller can attach the final attributes to fidres.
  SUBROUTINE out_close_begin
    USE basic,    ONLY: jobnum
    USE parallel, ONLY: my_id
    USE futils,   ONLY: openf, attach
    IF (.NOT. out_is_split()) RETURN
    CALL out_flush
    IF (my_id .EQ. 0) THEN
      CALL openf(out_split_file('header', jobnum), fidres)
      CALL attach(fidres, '/', 'io_seconds', io_seconds)
    ENDIF
  END SUBROUTINE out_close_begin

  !> End of the run, part 2: close.
  SUBROUTINE out_close_end
    USE futils, ONLY: closef
    USE mpi
    INTEGER :: ierr
    CALL mpi_barrier(MPI_COMM_WORLD, ierr)
    IF (fidres .GE. 0) CALL closef(fidres)
    fidres = -1
    CALL mpi_barrier(MPI_COMM_WORLD, ierr)
  END SUBROUTINE out_close_end

  !=============================================================== streams
  !> 'single': create a group of the old layout with its time traces.
  SUBROUTINE out_declare_group(group, with_moments)
    USE basic,  ONLY: cstep, iframe0d, iframe2d, iframe3d, iframe5d
    USE futils, ONLY: creatg, creatd, attach, isgroup
    CHARACTER(len=*),  INTENT(IN) :: group
    LOGICAL, OPTIONAL, INTENT(IN) :: with_moments
    INTEGER :: ig
    INTEGER :: dims(1) = (/0/)
    IF (out_is_split()) RETURN
    ig = group_index(group)
    IF (group_done(ig)) RETURN
    group_done(ig) = .TRUE.
    IF (.NOT. isgroup(fidres, "/data")) CALL creatg(fidres, "/data", "data")
    SELECT CASE (TRIM(group))
    CASE ('profiler')
      CALL creatg(fidres, "/profiler", "performance analysis")
    CASE ('var0d')
      CALL creatg(fidres, "/data/var0d", "0d profiles")
      CALL creatd(fidres, 0, dims,  "/data/var0d/time",  "Time t*c_s/R")
      CALL creatd(fidres, 0, dims, "/data/var0d/cstep", "iteration number")
      IF (cstep==0) iframe0d = 0
      CALL attach(fidres, "/data/var0d/", "frames", iframe0d)
    CASE ('var2d', 'var3d', 'var5d')
      CALL creatg(fidres, "/data/"//TRIM(group), group(4:5)//" profiles")
      CALL creatd(fidres, 0, dims, "/data/"//TRIM(group)//"/time",  "Time t*c_s/R")
      CALL creatd(fidres, 0, dims, "/data/"//TRIM(group)//"/cstep", "iteration number")
      SELECT CASE (TRIM(group))
      CASE ('var2d'); IF (cstep==0) iframe2d = 0; CALL attach(fidres, "/data/var2d/", "frames", iframe2d)
      CASE ('var3d'); IF (cstep==0) iframe3d = 0; CALL attach(fidres, "/data/var3d/", "frames", iframe3d)
      CASE ('var5d')
        IF (PRESENT(with_moments)) THEN
          IF (with_moments) CALL creatg(fidres, "/data/var5d/moments", "full moments array")
        ENDIF
        IF (cstep==0) iframe5d = 0
        CALL attach(fidres, "/data/var5d/", "frames", iframe5d)
      END SELECT
    END SELECT
  END SUBROUTINE out_declare_group

  INTEGER FUNCTION group_index(group)
    CHARACTER(len=*), INTENT(IN) :: group
    SELECT CASE (TRIM(group))
    CASE ('var0d');    group_index = 1
    CASE ('var2d');    group_index = 2
    CASE ('var3d');    group_index = 3
    CASE ('var5d');    group_index = 4
    CASE ('profiler'); group_index = 5
    CASE DEFAULT
      ERROR STOP '>> ERROR << output: unknown group'
    END SELECT
  END FUNCTION group_index

  !> Declare a time series of ncomp = SIZE(comps) components. 'single': its
  !! datasets are created here, in group 'var0d' or 'profiler' (declared before).
  INTEGER FUNCTION out_register_series(name, desc, comps, layout, group, active, comp_desc) RESULT(id)
    USE parallel, ONLY: my_id
    USE futils,   ONLY: creatd
    CHARACTER(len=*), INTENT(IN) :: name, desc, comps(:), group
    INTEGER,          INTENT(IN) :: layout
    LOGICAL,          INTENT(IN) :: active
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: comp_desc(:) ! 'single' LAY_PERCOMP descriptions
    INTEGER :: k
    INTEGER :: dims(1) = (/0/)
    IF (nseries .GE. NSMAX) ERROR STOP '>> ERROR << output: too many series'
    nseries = nseries + 1
    id = nseries
    series(id)%name   = name
    series(id)%desc   = desc
    series(id)%group  = group
    series(id)%ncomp  = SIZE(comps)
    series(id)%layout = layout
    series(id)%active = active
    ALLOCATE(series(id)%comps(SIZE(comps)))
    series(id)%comps = comps
    IF (.NOT. active) RETURN
    IF (out_is_split()) THEN
      IF (my_id .EQ. 0) THEN
        ALLOCATE(series(id)%t(flush_every), series(id)%cs(flush_every), series(id)%jb(flush_every))
        ALLOCATE(series(id)%rows(SIZE(comps), flush_every))
        series(id)%nbuf = 0
      ENDIF
      RETURN
    ENDIF
    SELECT CASE (layout)
    CASE (LAY_SCALAR, LAY_FLAT)
      CALL creatd(fidres, 0, dims, single_path(id), desc)
    CASE (LAY_MATRIX)
      ! With parallel IO, creatd sums the partitioned dimension over the
      ! ranks, and by default that is the first one, which would make the
      ! dataset nprocs times too wide. The data is already whole on rank 0,
      ! so point pardim at the (still empty) sample dimension instead.
      CALL creatd(fidres, 1, (/SIZE(comps)/), single_path(id), desc, pardim=2)
    CASE (LAY_PERCOMP)
      DO k = 1, SIZE(comps)
        IF (PRESENT(comp_desc)) THEN
          CALL creatd(fidres, 0, dims, "/"//TRIM(group)//"/"//TRIM(comps(k)), TRIM(comp_desc(k)))
        ELSE
          CALL creatd(fidres, 0, dims, "/"//TRIM(group)//"/"//TRIM(comps(k)), TRIM(desc)//' ('//TRIM(comps(k))//')')
        ENDIF
      ENDDO
      IF (TRIM(group) .EQ. 'profiler') &
        CALL creatd(fidres, 0, dims, "/profiler/time", "current simulation time")
    END SELECT
  END FUNCTION out_register_series

  FUNCTION single_path(id) RESULT(p)
    INTEGER, INTENT(IN) :: id
    CHARACTER(len=256) :: p
    p = '/data/'//TRIM(series(id)%group)//'/'//TRIM(series(id)%name)
  END FUNCTION single_path

  !> Declare a quantity of the 2d/3d frames ('single': create its group).
  !! split_name: the quantity in the split file names, when it differs (no
  !! split quantity may be another one followed by '_', or a glob such as
  !! <sim>-phi_*.h5 would catch both).
  INTEGER FUNCTION out_register_frame(name, desc, kind, shape, active, time_attr, split_name) RESULT(id)
    USE futils, ONLY: creatg
    CHARACTER(len=*),  INTENT(IN) :: name, desc
    INTEGER,           INTENT(IN) :: kind, shape
    LOGICAL,           INTENT(IN) :: active
    LOGICAL, OPTIONAL, INTENT(IN) :: time_attr
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: split_name
    IF (nframes .GE. NSMAX) ERROR STOP '>> ERROR << output: too many frame quantities'
    nframes = nframes + 1
    id = nframes
    frames(id)%name   = name
    frames(id)%fname  = name
    IF (PRESENT(split_name)) frames(id)%fname = split_name
    frames(id)%desc   = desc
    frames(id)%kind   = kind
    frames(id)%shape  = shape
    frames(id)%active = active
    IF (PRESENT(time_attr)) frames(id)%time_attr = time_attr
    IF (active .AND. (.NOT. out_is_split()) .AND. (kind .NE. 5)) &
      CALL creatg(fidres, "/data/var"//kind_str(kind)//"/"//TRIM(name), desc)
  END FUNCTION out_register_frame

  FUNCTION kind_str(kind) RESULT(s)
    INTEGER, INTENT(IN) :: kind
    CHARACTER(len=2) :: s
    WRITE(s,'(I1,A1)') kind, 'd'
  END FUNCTION kind_str

  !--------------------------------------------------------------- series
  !> A new 0d sample: 'single' appends the time traces of the group, 'split'
  !! records (time, cstep) for the rows pushed next and flushes when due.
  SUBROUTINE out_point(group)
    USE basic,    ONLY: time, cstep, jobnum, iframe0d
    USE parallel, ONLY: my_id
    USE futils,   ONLY: append, getatt, attach
    USE mpi
    CHARACTER(len=*), INTENT(IN) :: group
    IF (.NOT. out_is_split()) THEN
      SELECT CASE (TRIM(group))
      CASE ('profiler')
        CALL append(fidres, "/profiler/time", REAL(time,dp), ionode=0)
      CASE ('var0d')
        CALL append(fidres, "/data/var0d/time",  REAL(time,dp),  ionode=0)
        CALL append(fidres, "/data/var0d/cstep", REAL(cstep,dp), ionode=0)
        CALL getatt(fidres, "/data/var0d/", "frames", iframe0d)
        iframe0d = iframe0d + 1
        CALL attach(fidres, "/data/var0d/", "frames", iframe0d)
      END SELECT
      RETURN
    ENDIF
    cur_t   = REAL(time,dp)
    cur_cs  = REAL(cstep,dp)
    cur_job = jobnum
    IF (TRIM(group) .EQ. 'var0d') iframe0d = iframe0d + 1
    IF (my_id .NE. 0) RETURN
    IF ((points_since_flush .GE. flush_every) .OR. &
        (MPI_WTIME() - last_flush_wtime .GE. flush_seconds)) CALL out_flush
    IF (TRIM(group) .EQ. 'profiler') points_since_flush = points_since_flush + 1
  END SUBROUTINE out_point

  !> One row of the time series id (the values of rank 0 are the ones written).
  SUBROUTINE out_push(id, vals)
    USE parallel, ONLY: my_id
    USE futils,   ONLY: append
    INTEGER,  INTENT(IN) :: id
    REAL(xp), INTENT(IN) :: vals(:)
    INTEGER :: k, n
    IF (.NOT. series(id)%active) RETURN
    IF (.NOT. out_is_split()) THEN
      SELECT CASE (series(id)%layout)
      CASE (LAY_SCALAR)
        CALL append(fidres, single_path(id), REAL(vals(1),dp), ionode=0)
      CASE (LAY_FLAT, LAY_MATRIX)
        CALL append(fidres, single_path(id), REAL(vals,dp), ionode=0)
      CASE (LAY_PERCOMP)
        DO k = 1, series(id)%ncomp
          CALL append(fidres, "/"//TRIM(series(id)%group)//"/"//TRIM(series(id)%comps(k)), &
                      REAL(vals(k),dp), ionode=0)
        ENDDO
      END SELECT
      RETURN
    ENDIF
    IF (my_id .NE. 0) RETURN
    IF (series(id)%nbuf .GE. flush_every) CALL flush_one(id)
    n = series(id)%nbuf + 1
    series(id)%t(n)  = cur_t
    series(id)%cs(n) = cur_cs
    series(id)%jb(n) = cur_job
    series(id)%rows(:,n) = 0._dp
    k = MIN(SIZE(vals), series(id)%ncomp)
    series(id)%rows(1:k,n) = REAL(vals(1:k),dp)
    series(id)%nbuf = n
  END SUBROUTINE out_push

  !> Write the buffered rows of every series (split, rank 0; no-op otherwise).
  SUBROUTINE out_flush
    USE parallel, ONLY: my_id
    USE mpi
    INTEGER :: id
    IF ((.NOT. out_is_split()) .OR. (my_id .NE. 0)) RETURN
    DO id = 1, nseries
      IF (series(id)%active) CALL flush_one(id)
    ENDDO
    points_since_flush = 0
    last_flush_wtime   = MPI_WTIME()
  END SUBROUTINE out_flush

  SUBROUTINE flush_one(id)
    USE mpi
    INTEGER, INTENT(IN) :: id
    INTEGER(HID_T) :: fid
    CHARACTER(len=512) :: f
    REAL(dp) :: w0
    IF (series(id)%nbuf .LE. 0) RETURN
    w0 = MPI_WTIME()
    f = out_split_file(series(id)%name)
    IF (series(id)%on_disk .AND. io_exists(f)) THEN
      CALL io_open(f, fid)
    ELSE
      CALL io_series_create(f, series(id)%ncomp, fid, .NOT. write_dp)
      CALL write_meta_io(fid, series(id)%name, series(id)%desc)
      CALL io_attr(fid, '/', 'components', join(series(id)%comps))
      CALL io_attr(fid, '/', 'axes', 'time')
      series(id)%on_disk = .TRUE.
    ENDIF
    CALL io_series_append(fid, series(id)%nbuf, series(id)%t, series(id)%cs, &
                          series(id)%jb, series(id)%rows)
    CALL io_close(fid)
    series(id)%nbuf = 0
    io_seconds = io_seconds + (MPI_WTIME() - w0)
  END SUBROUTINE flush_one

  FUNCTION join(list) RESULT(s)
    CHARACTER(len=*), INTENT(IN) :: list(:)
    CHARACTER(len=2048) :: s
    INTEGER :: k
    s = ''
    DO k = 1, SIZE(list)
      IF (k .EQ. 1) THEN
        s = TRIM(list(k))
      ELSE
        s = TRIM(s)//','//TRIM(list(k))
      ENDIF
    ENDDO
  END FUNCTION join

  !---------------------------------------------------------------- frames
  !> A new frame of kind 2, 3 or 5.
  SUBROUTINE out_frame_begin(kind)
    USE basic,  ONLY: time, cstep, jobnum, iframe2d, iframe3d, iframe5d
    USE futils, ONLY: append, getatt, attach
    INTEGER, INTENT(IN) :: kind
    INTEGER :: n
    CHARACTER(len=16) :: g
    cur_t = REAL(time,dp); cur_cs = REAL(cstep,dp); cur_job = jobnum
    ! the frame counter is the number of frames written so far: the 'single'
    ! dataset names count from 1, the split files from 0
    SELECT CASE (kind)
    CASE (2); n = iframe2d
    CASE (3); n = iframe3d
    CASE (5); n = iframe5d
    END SELECT
    IF (.NOT. out_is_split()) THEN
      ! as before: the count is the 'frames' attribute of the group
      g = "/data/var"//kind_str(kind)//"/"
      CALL append(fidres, TRIM(g)//"time",  REAL(time,dp),  ionode=0)
      CALL append(fidres, TRIM(g)//"cstep", REAL(cstep,dp), ionode=0)
      CALL getatt(fidres, TRIM(g), "frames", n)
      CALL attach(fidres, TRIM(g), "frames", n+1)
    ENDIF
    cur_frame(kind) = n
    SELECT CASE (kind)
    CASE (2); iframe2d = n + 1
    CASE (3); iframe3d = n + 1
    CASE (5); iframe5d = n + 1
    END SELECT
  END SUBROUTINE out_frame_begin

  !> Split: put the series on disk with every frame.
  SUBROUTINE out_frame_end(kind)
    INTEGER, INTENT(IN) :: kind
    IF (kind .LT. 2) RETURN
    CALL out_flush
  END SUBROUTINE out_frame_end

  FUNCTION single_dset(id) RESULT(d)
    INTEGER, INTENT(IN) :: id
    CHARACTER(len=128) :: d
    WRITE(d, "(A, '/', A, '/', i6.6)") "/data/var"//kind_str(frames(id)%kind), &
         TRIM(frames(id)%name), cur_frame(frames(id)%kind)+1
  END FUNCTION single_dset

  SUBROUTINE put_frame_c2(id, arr)
    USE basic,    ONLY: time
    USE parallel, ONLY: my_id
    USE futils,   ONLY: putarr, attach
    INTEGER,     INTENT(IN) :: id
    COMPLEX(xp), INTENT(IN) :: arr(:,:)
    IF (.NOT. frames(id)%active) RETURN
    IF (.NOT. out_is_split()) THEN
      CALL putarr(fidres, single_dset(id), arr, ionode=0)
      IF (frames(id)%time_attr) CALL attach(fidres, single_dset(id), "time", time)
    ELSEIF (my_id .EQ. 0) THEN
      CALL write_split_frame(id, RESHAPE(arr, (/1, SIZE(arr,1), SIZE(arr,2), 1/)), 2)
    ENDIF
  END SUBROUTINE put_frame_c2

  SUBROUTINE put_frame_c3(id, arr)
    USE basic,    ONLY: time
    USE parallel, ONLY: my_id
    USE futils,   ONLY: putarr, attach
    INTEGER,     INTENT(IN) :: id
    COMPLEX(xp), INTENT(IN) :: arr(:,:,:)
    IF (.NOT. frames(id)%active) RETURN
    IF (.NOT. out_is_split()) THEN
      CALL putarr(fidres, single_dset(id), arr, ionode=0)
      IF (frames(id)%time_attr) CALL attach(fidres, single_dset(id), "time", time)
    ELSEIF (my_id .EQ. 0) THEN
      IF (frames(id)%shape .EQ. SH_FIELD) THEN  ! (ky,kx,z)
        CALL write_split_frame(id, RESHAPE(arr, (/1, SIZE(arr,1), SIZE(arr,2), SIZE(arr,3)/)), 3)
      ELSE                                      ! (a,ky,kx) or (a,p,j)
        CALL write_split_frame(id, RESHAPE(arr, (/SIZE(arr,1), SIZE(arr,2), SIZE(arr,3), 1/)), 2)
      ENDIF
    ENDIF
  END SUBROUTINE put_frame_c3

  SUBROUTINE put_frame_c4(id, arr)
    USE basic,    ONLY: time
    USE parallel, ONLY: my_id
    USE futils,   ONLY: putarr, attach
    INTEGER,     INTENT(IN) :: id
    COMPLEX(xp), INTENT(IN) :: arr(:,:,:,:)
    IF (.NOT. frames(id)%active) RETURN
    IF (.NOT. out_is_split()) THEN
      CALL putarr(fidres, single_dset(id), arr, ionode=0)
      IF (frames(id)%time_attr) CALL attach(fidres, single_dset(id), "time", time)
    ELSEIF (my_id .EQ. 0) THEN
      CALL write_split_frame(id, arr, 3)
    ENDIF
  END SUBROUTINE put_frame_c4

  !> One split frame file in the legacy Gkeyll HDF5 layout. f is the quantity
  !! as stored, (na, n2, n3, n4) with n4 = 1 for a 2d frame; postgkyl sees
  !! the axes (kx, ky[, z]) or (p, j[, z]) and the components re/im per
  !! species.
  SUBROUTINE write_split_frame(id, f, ndim)
    USE mpi
    INTEGER,     INTENT(IN) :: id, ndim
    COMPLEX(xp), INTENT(IN) :: f(:,:,:,:)
    REAL(dp), ALLOCATABLE :: w(:,:,:,:)
    REAL(dp) :: lo(3), up(3)
    INTEGER  :: nc(3), na, n2, n3, n4, a, i2, i3, i4, p1, p2, p3, ncomp, k
    INTEGER(HID_T) :: fid
    CHARACTER(len=512) :: fname, part
    CHARACTER(len=16)  :: ax(3)
    CHARACTER(len=64), ALLOCATABLE :: comps(:)
    LOGICAL :: is_kxky
    REAL(dp) :: w0
    w0 = MPI_WTIME()
    na = SIZE(f,1); n2 = SIZE(f,2); n3 = SIZE(f,3); n4 = SIZE(f,4)
    ncomp = 2*na
    is_kxky = (frames(id)%shape .NE. SH_SPEC_PJ)
    ! postgkyl axes A1, A2, A3 and their sizes
    IF (is_kxky) THEN      ! stored (ky, kx, z): A = (kx, ky, z)
      nc = (/n3, n2, n4/); ax = (/'kx', 'ky', 'z '/)
    ELSE                   ! stored (p, j, z):   A = (p, j, z)
      nc = (/n2, n3, n4/); ax = (/'p ', 'j ', 'z '/)
    ENDIF
    ALLOCATE(w(ncomp, nc(3), nc(2), nc(1)))
    DO i4 = 1, n4
      DO i3 = 1, n3
        DO i2 = 1, n2
          IF (is_kxky) THEN
            p1 = kx_pos(i3); p2 = i2; p3 = i4
          ELSE
            p1 = i2; p2 = i3; p3 = i4
          ENDIF
          DO a = 1, na
            w(2*a-1, p3, p2, p1) = REAL(f(a,i2,i3,i4), dp)
            w(2*a,   p3, p2, p1) = REAL(AIMAG(f(a,i2,i3,i4)), dp)
          ENDDO
        ENDDO
      ENDDO
    ENDDO
    ! component names
    ALLOCATE(comps(ncomp))
    IF (frames(id)%shape .EQ. SH_FIELD) THEN
      comps = (/'re', 'im'/)
    ELSE
      DO a = 1, na
        comps(2*a-1) = 're_'//TRIM(spec_names(MIN(a,SIZE(spec_names))))
        comps(2*a)   = 'im_'//TRIM(spec_names(MIN(a,SIZE(spec_names))))
      ENDDO
    ENDIF
    ! cell bounds such that the cell centres are the grid points
    DO k = 1, ndim
      CALL bounds(axis_coord(ax(k)), lo(k), up(k))
    ENDDO
    fname = out_split_file(frames(id)%fname, cur_frame(frames(id)%kind))
    part  = TRIM(fname)//'.part'
    CALL io_create(part, fid)
    CALL io_group(fid, '/StructGrid')
    CALL io_attr(fid, '/StructGrid', 'vsType', 'mesh')
    CALL io_attr(fid, '/StructGrid', 'vsKind', 'uniform')
    CALL io_attr(fid, '/StructGrid', 'vsLowerBounds', lo(1:ndim))
    CALL io_attr(fid, '/StructGrid', 'vsUpperBounds', up(1:ndim))
    CALL io_attr(fid, '/StructGrid', 'vsNumCells',    nc(1:ndim))
    IF (ndim .EQ. 3) THEN
      CALL io_write(fid, '/StructGridField', RESHAPE(w, (/SIZE(w)/)), (/ncomp, nc(3), nc(2), nc(1)/), .NOT. write_dp)
    ELSE
      CALL io_write(fid, '/StructGridField', RESHAPE(w, (/SIZE(w)/)), (/ncomp, nc(2), nc(1)/), .NOT. write_dp)
    ENDIF
    CALL io_attr(fid, '/StructGridField', 'vsType', 'variable')
    CALL io_attr(fid, '/StructGridField', 'vsMesh', 'StructGrid')
    CALL io_attr(fid, '/StructGridField', 'vsCentering', 'zonal')
    CALL io_group(fid, '/timeData')
    CALL io_attr(fid, '/timeData', 'vsType', 'time')
    CALL io_attr(fid, '/timeData', 'vsTime', cur_t)
    CALL io_attr(fid, '/timeData', 'vsStep', INT(cur_cs))
    CALL io_group(fid, '/grid')
    DO k = 1, ndim
      CALL io_write(fid, '/grid/'//TRIM(ax(k)), axis_coord(ax(k)), (/nc(k)/))
    ENDDO
    CALL write_meta_io(fid, frames(id)%fname, frames(id)%desc, cur_frame(frames(id)%kind))
    IF (ndim .EQ. 3) THEN
      CALL io_attr(fid, '/', 'axes', TRIM(ax(1))//','//TRIM(ax(2))//','//TRIM(ax(3)))
    ELSE
      CALL io_attr(fid, '/', 'axes', TRIM(ax(1))//','//TRIM(ax(2)))
    ENDIF
    CALL io_attr(fid, '/', 'components', join(comps))
    CALL io_attr(fid, '/', 'is_complex', 1)
    IF (is_kxky) CALL io_attr(fid, '/', 'kx_order', 'increasing')
    CALL io_close(fid)
    CALL io_rename(part, fname)
    DEALLOCATE(w, comps)
    io_seconds = io_seconds + (MPI_WTIME() - w0)
  END SUBROUTINE write_split_frame

  FUNCTION axis_coord(name) RESULT(c)
    CHARACTER(len=*), INTENT(IN) :: name
    REAL(dp), ALLOCATABLE :: c(:)
    SELECT CASE (TRIM(name))
    CASE ('kx'); c = kx_sorted
    CASE ('ky'); c = ky_g
    CASE ('z');  c = z_g
    CASE ('p');  c = p_g
    CASE ('j');  c = j_g
    END SELECT
  END FUNCTION axis_coord

  SUBROUTINE bounds(c, lo, up)
    REAL(dp), INTENT(IN)  :: c(:)
    REAL(dp), INTENT(OUT) :: lo, up
    REAL(dp) :: d
    INTEGER  :: n
    n = SIZE(c)
    IF (n .GT. 1) THEN
      d = (c(n) - c(1))/REAL(n-1,dp)
    ELSE
      d = 1._dp
    ENDIF
    lo = c(1) - 0.5_dp*d
    up = c(n) + 0.5_dp*d
  END SUBROUTINE bounds

  !> The 5d moments of the current frame, full array on rank 0
  !! (Na,Np,Nj,Nky,Nkx,Nz). 'single': /data/var5d/moments/<frame> as before.
  !! 'split': <sim>-moments_<frame>.h5, a self-contained checkpoint in the
  !! layout load_moments reads.
  SUBROUTINE out_put_moments(full, input_fname)
    USE basic,    ONLY: time, cstep, jobnum, dt
    USE parallel, ONLY: my_id
    USE futils,   ONLY: creatf, creatg, putarr, attach, closef, putfile
    USE mpi
    COMPLEX(xp),      INTENT(IN) :: full(:,:,:,:,:,:)
    CHARACTER(len=*), INTENT(IN) :: input_fname
    CHARACTER(len=128) :: dset
    CHARACTER(len=512) :: fname, part
    CHARACTER(len=32)  :: stdin_name
    INTEGER :: fid
    REAL(dp) :: w0
    IF (.NOT. out_is_split()) THEN
      WRITE(dset, "(A, '/', i6.6)") "/data/var5d/moments", cur_frame(5)+1
      CALL putarr(fidres, dset, full, ionode=0)
      CALL attach(fidres, dset, 'cstep', cstep)
      CALL attach(fidres, dset, 'time', time)
      CALL attach(fidres, dset, 'jobnum', jobnum)
      CALL attach(fidres, dset, 'dt', dt)
      CALL attach(fidres, dset, 'iframe5d', cur_frame(5)+1)
      RETURN
    ENDIF
    IF (my_id .NE. 0) RETURN
    w0 = MPI_WTIME()
    fname = out_split_file('moments', cur_frame(5))
    part  = TRIM(fname)//'.part'
    IF (write_dp) THEN
      CALL creatf(part, fid, real_prec='d')
    ELSE
      CALL creatf(part, fid)
    ENDIF
    CALL creatg(fid, '/data',             'data')
    CALL creatg(fid, '/data/input',       'input')
    CALL creatg(fid, '/data/input/model', 'model')
    CALL creatg(fid, '/data/input/grid',  'grid')
    CALL creatg(fid, '/data/grid',        'grid arrays')
    CALL creatg(fid, '/data/var5d',       '5d profiles')
    CALL creatg(fid, '/files',            'files')
    CALL attach(fid, '/data/input/model', 'Na',  SIZE(full,1))
    CALL attach(fid, '/data/input/grid',  'Np',  SIZE(full,2))
    CALL attach(fid, '/data/input/grid',  'Nj',  SIZE(full,3))
    CALL attach(fid, '/data/input/grid',  'Nky', SIZE(full,4))
    CALL attach(fid, '/data/input/grid',  'Nkx', SIZE(full,5))
    CALL attach(fid, '/data/input/grid',  'Nz',  SIZE(full,6))
    CALL attach(fid, '/data/input/grid',  'deltap', g_deltap)
    CALL putarr(fid, '/data/grid/coordkx', REAL(kx_fft,xp), 'kx*rho_s0 (FFT order)')
    CALL putarr(fid, '/data/grid/coordky', REAL(ky_g,xp),   'ky*rho_s0')
    CALL putarr(fid, '/data/grid/coordz',  REAL(z_g,xp),    'z')
    CALL putarr(fid, '/data/grid/coordp',  REAL(p_g,xp),    'p')
    CALL putarr(fid, '/data/grid/coordj',  REAL(j_g,xp),    'j')
    CALL putarr(fid, '/data/var5d/moments', full, 'moments (a,p,j,ky,kx,z)')
    CALL attach(fid, '/data/var5d/moments', 'cstep',    cstep)
    CALL attach(fid, '/data/var5d/moments', 'time',     time)
    CALL attach(fid, '/data/var5d/moments', 'jobnum',   jobnum)
    CALL attach(fid, '/data/var5d/moments', 'dt',       dt)
    CALL attach(fid, '/data/var5d/moments', 'iframe5d', cur_frame(5))
    IF (jobnum .LE. 99) THEN
      WRITE(stdin_name,'(a,i2.2)') "/files/STDIN.", jobnum
    ELSE
      WRITE(stdin_name,'(a,i0)')   "/files/STDIN.", jobnum
    ENDIF
    CALL putfile(fid, TRIM(stdin_name), TRIM(input_fname))
    CALL write_meta_futils(fid, 'moments', 'gyrocenter moments N_a^{pj}(ky,kx,z), restart checkpoint', cur_frame(5))
    CALL attach(fid, '/', 'axes', 'species,p,j,ky,kx,z')
    CALL closef(fid)
    CALL io_rename(part, fname)
    io_seconds = io_seconds + (MPI_WTIME() - w0)
  END SUBROUTINE out_put_moments

  !> Split: <sim>-geometry.h5, the z-dependent geometry (rank 0, once per
  !! run). vals(z, k) is the quantity names(k) on the z grid; it is written as
  !! a legacy Gkeyll frame over z (components = names) and as /geometry/<name>.
  !! The scalars go to the root attributes.
  SUBROUTINE out_write_geometry(names, vals, snames, svals, map_ok)
    USE parallel, ONLY: my_id
    CHARACTER(len=*), INTENT(IN) :: names(:), snames(:)
    REAL(xp),         INTENT(IN) :: vals(:,:), svals(:)
    LOGICAL,          INTENT(IN) :: map_ok
    INTEGER(HID_T) :: fid
    CHARACTER(len=512) :: fname, part
    REAL(dp), ALLOCATABLE :: w(:,:)
    REAL(dp) :: lo(1), up(1)
    INTEGER :: nz, nc, k
    IF ((.NOT. out_is_split()) .OR. (my_id .NE. 0)) RETURN
    nz = SIZE(vals,1); nc = SIZE(vals,2)
    ALLOCATE(w(nc, nz))
    w = TRANSPOSE(REAL(vals,dp))
    CALL bounds(z_g, lo(1), up(1))
    fname = out_split_file('geometry')
    part  = TRIM(fname)//'.part'
    CALL io_create(part, fid)
    CALL io_group(fid, '/StructGrid')
    CALL io_attr(fid, '/StructGrid', 'vsType', 'mesh')
    CALL io_attr(fid, '/StructGrid', 'vsKind', 'uniform')
    CALL io_attr(fid, '/StructGrid', 'vsLowerBounds', lo)
    CALL io_attr(fid, '/StructGrid', 'vsUpperBounds', up)
    CALL io_attr(fid, '/StructGrid', 'vsNumCells',    (/nz/))
    CALL io_write(fid, '/StructGridField', RESHAPE(w, (/SIZE(w)/)), (/nc, nz/))
    CALL io_attr(fid, '/StructGridField', 'vsType', 'variable')
    CALL io_attr(fid, '/StructGridField', 'vsMesh', 'StructGrid')
    CALL io_attr(fid, '/StructGridField', 'vsCentering', 'zonal')
    CALL io_group(fid, '/grid')
    CALL io_write(fid, '/grid/z', z_g, (/nz/))
    CALL io_group(fid, '/geometry')
    DO k = 1, nc
      CALL io_write(fid, '/geometry/'//TRIM(names(k)), REAL(vals(:,k),dp), (/nz/))
    ENDDO
    CALL write_meta_io(fid, 'geometry', 'z-dependent geometry: metric, field-line coordinates and map')
    CALL io_attr(fid, '/', 'axes', 'z')
    CALL io_attr(fid, '/', 'components', join(names))
    DO k = 1, SIZE(snames)
      CALL io_attr(fid, '/', TRIM(snames(k)), REAL(svals(k),dp))
    ENDDO
    IF (map_ok) THEN
      CALL io_attr(fid, '/', 'fieldline_map', 1)
    ELSE
      CALL io_attr(fid, '/', 'fieldline_map', 0)
    ENDIF
    CALL io_close(fid)
    CALL io_rename(part, fname)
    DEALLOCATE(w)
  END SUBROUTINE out_write_geometry

  !=============================================================== restarts
  !> The checkpoint to load. With -r N (or -r last) on the command line: the
  !! split moments frame N (dset = its moments dataset, legacy = F). Without
  !! -r: the legacy outputs_<job2load>.h5 (legacy = T, the caller scans for
  !! its last frame).
  SUBROUTINE out_restart_source(fname, dset, legacy)
    USE basic,    ONLY: job2load
    USE parallel, ONLY: my_id
    USE cli,      ONLY: cli_restart_frame
    USE mpi
    CHARACTER(len=*), INTENT(OUT) :: fname, dset
    LOGICAL,          INTENT(OUT) :: legacy
    INTEGER :: n, ierr
    LOGICAL :: ok
    n = cli_restart_frame()
    IF (n .EQ. -2) THEN
      legacy = .TRUE.
      dset   = ''
      IF(job2load .LE. 99) THEN
        WRITE(fname,'(a,i2.2,a3)') 'outputs_',job2load,'.h5'
      ELSE
        WRITE(fname,'(a,i0,a3)')   'outputs_',job2load,'.h5'
      ENDIF
      RETURN
    ENDIF
    IF (.NOT. out_is_split()) &
      ERROR STOP ">> ERROR << -r needs output_style = 'split' (use job2load with 'single')"
    legacy = .FALSE.
    dset   = '/data/var5d/moments'
    IF (my_id .EQ. 0) THEN
      IF (n .EQ. -1) THEN ! last
        n = -1
        DO WHILE (io_exists(out_split_file('moments', n+1)))
          n = n + 1
        ENDDO
      ENDIF
      ok = (n .GE. 0)
      IF (ok) ok = io_exists(out_split_file('moments', n))
      IF (.NOT. ok) THEN
        IF (n .LT. 0) THEN
          WRITE(*,'(A)') ' >> ERROR << no moments frame to restart from in '//TRIM(output_dir)
        ELSE
          WRITE(*,'(A)') ' >> ERROR << restart file not found: '//TRIM(out_split_file('moments', n))
        ENDIF
        n = -1
      ENDIF
    ENDIF
    CALL MPI_BCAST(n, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    IF (n .LT. 0) THEN
      CALL MPI_ABORT(MPI_COMM_WORLD, 3, ierr)
    ENDIF
    fname = out_split_file('moments', n)
  END SUBROUTINE out_restart_source

  !> Split, rank 0, before anything is written: make output_dir one timeline.
  !!  - restart at time t_r: the series are cut to t <= t_r and the frames
  !!    with t > t_r are moved aside (superseded_<jobnum>/), so that the run
  !!    continues the timeline of the checkpoint; the frame counters continue
  !!    from the frames kept. (t < t_r for a legacy job2load restart, which
  !!    writes the samples of t_r itself.)
  !!  - fresh run: whatever a previous run left in output_dir is moved aside.
  SUBROUTINE prepare_timeline
    USE basic, ONLY: time, jobnum, iframe0d, iframe2d, iframe3d, iframe5d
    REAL(dp) :: tkeep, t
    INTEGER  :: id, idx, kept(5), nk
    LOGICAL  :: ok, moving
    CHARACTER(len=512) :: f
    IF (restarted) THEN
      ! keep the samples and frames of the restart time when this run does
      ! not write them again (skip_first), drop them otherwise
      IF (skip_first) THEN
        tkeep = REAL(time,dp) + 1.e-9_dp*MAX(1._dp, ABS(REAL(time,dp)))
      ELSE
        tkeep = REAL(time,dp) - 1.e-9_dp*MAX(1._dp, ABS(REAL(time,dp)))
      ENDIF
    ELSE
      tkeep = -HUGE(1._dp)
    ENDIF
    kept = 0
    ! frames: kept while their time is <= tkeep, moved aside from the first later one
    DO id = 1, nframes
      idx = 0
      moving = .FALSE.
      DO
        f = out_split_file(frames(id)%fname, idx)
        IF (.NOT. io_exists(f)) EXIT
        IF (.NOT. moving) THEN
          CALL io_read_attr_r(f, 'time', t, ok)
          IF (ok .AND. (t .LE. tkeep)) THEN
            kept(frames(id)%kind) = MAX(kept(frames(id)%kind), idx+1)
          ELSE
            moving = .TRUE.
          ENDIF
        ENDIF
        IF (moving) CALL supersede(f)
        idx = idx + 1
      ENDDO
    ENDDO
    ! series: cut (restart) or moved aside (fresh run)
    nk = 0
    DO id = 1, nseries
      f = out_split_file(series(id)%name)
      series(id)%on_disk = .FALSE.
      IF (.NOT. io_exists(f)) CYCLE
      IF (restarted) THEN
        CALL io_series_trim(f, tkeep, idx)
        series(id)%on_disk = .TRUE.
        IF (TRIM(series(id)%group) .EQ. 'var0d') nk = MAX(nk, idx)
      ELSE
        CALL supersede(f)
      ENDIF
    ENDDO
    ! headers of this job number and later ones belong to the superseded runs
    DO idx = jobnum, jobnum + 1000
      f = out_split_file('header', idx)
      IF (.NOT. io_exists(f)) THEN
        IF (idx .GT. jobnum + 10) EXIT
        CYCLE
      ENDIF
      CALL supersede(f)
    ENDDO
    iframe0d = nk
    iframe2d = kept(2)
    iframe3d = kept(3)
    iframe5d = kept(5)
    IF (LEN_TRIM(superseded_dir) .GT. 0) &
      WRITE(*,'(A)') ' output: files of a superseded timeline moved to '//TRIM(superseded_dir)
  END SUBROUTINE prepare_timeline

  !> Move a file into the superseded directory of this run (created once).
  SUBROUTINE supersede(f)
    USE basic, ONLY: jobnum
    CHARACTER(len=*), INTENT(IN) :: f
    CHARACTER(len=512) :: base
    CHARACTER(len=16)  :: num
    INTEGER :: k, i
    LOGICAL :: there
    IF (LEN_TRIM(superseded_dir) .EQ. 0) THEN
      WRITE(num,'(I0)') jobnum
      base = TRIM(output_dir)//'/superseded_'//TRIM(num)
      superseded_dir = base
      k = 0
      DO
        INQUIRE(file=TRIM(superseded_dir)//'/.', exist=there)
        IF (.NOT. there) EXIT
        k = k + 1
        WRITE(num,'(I0)') k
        superseded_dir = TRIM(base)//'_'//TRIM(num)
      ENDDO
      CALL io_mkdir(superseded_dir)
    ENDIF
    i = INDEX(f, '/', BACK=.TRUE.)
    CALL io_rename(f, TRIM(superseded_dir)//'/'//TRIM(f(i+1:)))
  END SUBROUTINE supersede

  SUBROUTINE bcast_counters
    USE basic, ONLY: iframe0d, iframe2d, iframe3d, iframe5d
    USE mpi
    INTEGER :: buf(4), ierr
    buf = (/iframe0d, iframe2d, iframe3d, iframe5d/)
    CALL MPI_BCAST(buf, 4, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    iframe0d = buf(1); iframe2d = buf(2); iframe3d = buf(3); iframe5d = buf(4)
  END SUBROUTINE bcast_counters

END MODULE output
