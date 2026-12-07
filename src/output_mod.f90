MODULE output
  !   Where the diagnostics go: the stream registry and the output policy.
  !
  !   The diagnostics module computes and gathers the quantities and hands
  !   them to this module through these calls, made on all ranks (the arrays
  !   are meaningful on rank 0, after the gathers of the caller; only rank 0
  !   touches files):
  !     out_open, out_start, out_header_done  start: open, prepare the timeline
  !                                           and create the header, then close
  !                                           it once the caller has written it
  !     out_register_series / _frame          declare a stream. Every quantity the
  !                                           code knows is declared, the inactive
  !                                           ones (e.g. psi without EM) too, so
  !                                           that a restart can tidy them up.
  !     out_point                             a new time-series sample (time, cstep)
  !     out_push(id, values)                  one row of a time series
  !     out_frame_begin(kind) / _end(kind)    a new 2d/3d/5d frame
  !     out_put_frame(id, array)              one quantity of the current frame
  !     out_put_moments(array)                the 5d moments (also the checkpoint)
  !     out_close_begin, out_close_end        end: the header is reopened in
  !                                           between for the final attributes
  !
  !   Gkeyll-like files in output_dir, each closed as soon as written:
  !     <sim>-header_<jobnum>.h5    input parameters, grids, metric
  !     <sim>-geometry.h5           z-dependent geometry and field-line map
  !     <sim>-<quantity>_<frame>.h5 one quantity of one 2d/3d frame, in the
  !                                 legacy Gkeyll HDF5 layout (postgkyl reads it)
  !     <sim>-moments_<frame>.h5    5d moments = restart checkpoint
  !     <sim>-<series>.h5           a time series (legacy Gkeyll DataStruct),
  !                                 buffered, appended every flush_every samples,
  !                                 flush_seconds of wall time and at every frame
  !   A restart continues the same timeline (see prepare_timeline).
  USE prec_const, ONLY: xp, dp
  USE hdf5,       ONLY: HID_T
  USE output_io
  IMPLICIT NONE
  PRIVATE

  !---------------------------------------------------------- configuration
  CHARACTER(len=256), PUBLIC, PROTECTED :: output_dir    = 'outputs'
  CHARACTER(len=64),  PUBLIC, PROTECTED :: sim_name      = 'gyacomo'
  INTEGER,            PUBLIC, PROTECTED :: flush_every   = 100
  REAL(dp),           PUBLIC, PROTECTED :: flush_seconds = 60._dp
  LOGICAL :: write_dp = .TRUE.
  ! futils id of the header while it is open (rank 0); -1 otherwise
  INTEGER,            PUBLIC, PROTECTED :: fidres  = -1

  ! shape of a frame quantity (as GYACOMO stores it)
  ! (c: the components of the quantity, e.g. the moments of a moment set)
  INTEGER, PARAMETER, PUBLIC :: SH_FIELD = 1 ! (ky,kx[,z]), one component
  INTEGER, PARAMETER, PUBLIC :: SH_KYKX  = 2 ! (c,ky,kx[,z])
  INTEGER, PARAMETER, PUBLIC :: SH_PJ    = 3 ! (c,p,j[,z])

  !--------------------------------------------------------------- streams
  INTEGER, PARAMETER :: NSMAX = 512, NMETA = 96
  TYPE :: series_t
    CHARACTER(len=64)  :: name  = ''
    CHARACTER(len=256) :: desc  = ''
    CHARACTER(len=160) :: units = ''
    CHARACTER(len=64)  :: species = ''    ! species of a per-species series
    INTEGER :: ncomp  = 1
    LOGICAL :: active = .TRUE.
    CHARACTER(len=64), ALLOCATABLE :: comps(:)
    INTEGER :: nbuf = 0
    LOGICAL :: on_disk = .FALSE.   ! its file belongs to this timeline: append to it
    REAL(dp), ALLOCATABLE :: t(:), cs(:), rows(:,:)
    INTEGER,  ALLOCATABLE :: jb(:)
  END TYPE series_t
  TYPE :: frame_t
    CHARACTER(len=64)  :: name = ''          ! quantity in the file names
    CHARACTER(len=256) :: desc = ''
    CHARACTER(len=160) :: units = ''
    CHARACTER(len=64)  :: species = ''        ! species of a per-species quantity
    CHARACTER(len=512) :: defn = ''           ! how it is computed (definition attribute)
    INTEGER :: kind  = 3
    INTEGER :: shape = SH_FIELD
    LOGICAL :: active = .TRUE.
    CHARACTER(len=64), ALLOCATABLE :: comps(:) ! names of the (complex) components
  END TYPE frame_t
  TYPE(series_t), TARGET :: series(NSMAX)
  TYPE(frame_t)          :: frames(NSMAX)
  INTEGER :: nseries = 0, nframes = 0

  ! run metadata copied into every file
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
  LOGICAL  :: restarted  = .FALSE.  ! the state was loaded from a checkpoint (-r)
  LOGICAL  :: skip_first = .FALSE.  ! restart: no periodic output at kstep 0
  INTEGER  :: points_since_flush = 0
  REAL(dp) :: last_flush_wtime = 0._dp
  REAL(dp) :: io_seconds = 0._dp    ! wall time spent writing files (rank 0)
  REAL(dp) :: cur_t = 0._dp, cur_cs = 0._dp
  INTEGER  :: cur_job = 0
  INTEGER  :: cur_frame(5) = 0       ! file index of the current 2d/3d/5d frame
  CHARACTER(len=512) :: superseded_dir = ''

  PUBLIC :: out_configure, out_header_writer, out_set_grids, out_meta, out_open, out_start, &
            out_header_done, out_close_begin, out_close_end, out_register_series, &
            out_register_frame, out_point, out_push, out_flush, out_frame_begin, out_frame_end, &
            out_put_frame, out_put_moments, out_restart_source, out_set_restarted, &
            out_skip_initial, out_io_seconds, out_split_file, out_write_geometry

  INTERFACE out_meta
    MODULE PROCEDURE meta_s, meta_r, meta_i
  END INTERFACE out_meta

  INTERFACE out_put_frame
    MODULE PROCEDURE put_frame_c2, put_frame_c3, put_frame_c4
  END INTERFACE out_put_frame

CONTAINS

  !=========================================================== configuration
  SUBROUTINE out_configure(dir, name, fevery, fseconds, wdp)
    CHARACTER(len=*), INTENT(IN) :: dir, name
    INTEGER,          INTENT(IN) :: fevery
    REAL(xp),         INTENT(IN) :: fseconds
    LOGICAL,          INTENT(IN) :: wdp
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

  !> True where the header is open for writing (rank 0, between out_start and
  !! out_header_done, and between out_close_begin and out_close_end).
  LOGICAL FUNCTION out_header_writer()
    USE parallel, ONLY: my_id
    out_header_writer = (my_id .EQ. 0) .AND. (fidres .GE. 0)
  END FUNCTION out_header_writer

  !> No periodic output at kstep = 0 of a restart: the run that wrote the
  !! checkpoint already wrote the samples and frames of that time.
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
    CALL out_meta('commit',     TRIM(COMMIT))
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
  !> Open the output: create output_dir (rank 0). Then register the streams
  !! and call out_start.
  SUBROUTINE out_open
    USE parallel, ONLY: my_id
    IF (opened) RETURN
    opened = .TRUE.
    CALL generic_meta
    IF (my_id .EQ. 0) THEN
      CALL io_init
      CALL io_mkdir(output_dir)
    ENDIF
  END SUBROUTINE out_open

  !> Once every stream is registered (rank 0): make output_dir one timeline
  !! (see prepare_timeline) and create the header, into which the caller then
  !! writes where out_header_writer() is true, before calling out_header_done.
  SUBROUTINE out_start
    USE basic,    ONLY: jobnum, speak
    USE parallel, ONLY: my_id
    USE futils,   ONLY: creatf, attach
    USE mpi
    CHARACTER(len=512) :: f
    INTEGER :: ierr
    cur_job    = jobnum
    skip_first = restarted
    IF (my_id .EQ. 0) THEN
      CALL prepare_timeline
      f = out_split_file('header', jobnum)
      IF (write_dp) THEN
        CALL creatf(f, fidres, real_prec='d')
      ELSE
        CALL creatf(f, fidres)
      ENDIF
      CALL write_meta_futils(fidres, 'header', 'input parameters, grids and metric of the run')
      CALL attach(fidres, '/', 'contents', 'files/STDIN.<jobnum>: input file; '// &
        'data/input/<group>: input parameters (attributes); data/grid: coordinates; '// &
        'data/metric: z-dependent metric')
      CALL speak(TRIM(f)//' created',2)
      last_flush_wtime = MPI_WTIME()
    ENDIF
    CALL bcast_counters
    CALL MPI_BARRIER(MPI_COMM_WORLD, ierr)
  END SUBROUTINE out_start

  !> The header content is written: close it (rank 0).
  SUBROUTINE out_header_done
    USE futils, ONLY: closef
    IF (fidres .GE. 0) THEN
      CALL closef(fidres)
      fidres = -1
    ENDIF
  END SUBROUTINE out_header_done

  !> End of the run, part 1: flush the series and reopen the header, so that
  !! the caller can attach the final attributes where out_header_writer().
  SUBROUTINE out_close_begin
    USE basic,    ONLY: jobnum
    USE parallel, ONLY: my_id
    USE futils,   ONLY: openf, attach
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
    IF (fidres .GE. 0) CALL closef(fidres)
    fidres = -1
    CALL mpi_barrier(MPI_COMM_WORLD, ierr)
  END SUBROUTINE out_close_end

  !=============================================================== streams
  !> Declare a time series of ncomp = SIZE(comps) components (active = F
  !! for a quantity the run does not have, e.g. dt with a fixed step).
  INTEGER FUNCTION out_register_series(name, desc, comps, active, units, species) RESULT(id)
    USE parallel, ONLY: my_id
    CHARACTER(len=*), INTENT(IN) :: name, desc, comps(:)
    LOGICAL,          INTENT(IN) :: active
    CHARACTER(len=*), INTENT(IN) :: units   ! units or normalisation of the values
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: species
    IF (nseries .GE. NSMAX) ERROR STOP '>> ERROR << output: too many series'
    nseries = nseries + 1
    id = nseries
    series(id)%name   = name
    series(id)%desc   = desc
    series(id)%units  = units
    series(id)%ncomp  = SIZE(comps)
    series(id)%active = active
    IF (PRESENT(species)) series(id)%species = species
    ALLOCATE(series(id)%comps(SIZE(comps)))
    series(id)%comps = comps
    IF (active .AND. (my_id .EQ. 0)) THEN
      ALLOCATE(series(id)%t(flush_every), series(id)%cs(flush_every), series(id)%jb(flush_every))
      ALLOCATE(series(id)%rows(SIZE(comps), flush_every))
      series(id)%nbuf = 0
    ENDIF
  END FUNCTION out_register_series

  !> Declare a quantity of the 2d/3d/5d frames. comps names its complex
  !! components (the first dimension of the array put, SH_KYKX and SH_PJ);
  !! none for a quantity of one component.
  INTEGER FUNCTION out_register_frame(name, desc, kind, shape, active, units, comps, species, &
                                      definition) RESULT(id)
    CHARACTER(len=*),  INTENT(IN) :: name, desc
    INTEGER,           INTENT(IN) :: kind, shape
    LOGICAL,           INTENT(IN) :: active
    CHARACTER(len=*),  INTENT(IN) :: units  ! units or normalisation of the quantity
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: comps(:), species
    CHARACTER(len=*), OPTIONAL, INTENT(IN) :: definition  ! how the quantity is computed
    IF (nframes .GE. NSMAX) ERROR STOP '>> ERROR << output: too many frame quantities'
    nframes = nframes + 1
    id = nframes
    frames(id)%name   = name
    frames(id)%desc   = desc
    frames(id)%units  = units
    frames(id)%kind   = kind
    frames(id)%shape  = shape
    frames(id)%active = active
    IF (PRESENT(species)) frames(id)%species = species
    IF (PRESENT(definition)) frames(id)%defn = definition
    IF (PRESENT(comps)) THEN
      ALLOCATE(frames(id)%comps(SIZE(comps)))
      frames(id)%comps = comps
    ELSE
      ALLOCATE(frames(id)%comps(1))
      frames(id)%comps = ''
    ENDIF
  END FUNCTION out_register_frame

  !--------------------------------------------------------------- series
  !> A new time-series sample: records (time, cstep) for the rows pushed next
  !! and flushes when due.
  SUBROUTINE out_point
    USE basic,    ONLY: time, cstep, jobnum, iframe0d
    USE parallel, ONLY: my_id
    USE mpi
    cur_t   = REAL(time,dp)
    cur_cs  = REAL(cstep,dp)
    cur_job = jobnum
    iframe0d = iframe0d + 1
    IF (my_id .NE. 0) RETURN
    IF ((points_since_flush .GE. flush_every) .OR. &
        (MPI_WTIME() - last_flush_wtime .GE. flush_seconds)) CALL out_flush
    points_since_flush = points_since_flush + 1
  END SUBROUTINE out_point

  !> One row of the time series id (the values of rank 0 are the ones written).
  SUBROUTINE out_push(id, vals)
    USE parallel, ONLY: my_id
    INTEGER,  INTENT(IN) :: id
    REAL(xp), INTENT(IN) :: vals(:)
    INTEGER :: k, n
    IF (.NOT. series(id)%active) RETURN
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

  !> Write the buffered rows of every series (rank 0).
  SUBROUTINE out_flush
    USE parallel, ONLY: my_id
    USE mpi
    INTEGER :: id
    IF (my_id .NE. 0) RETURN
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
      IF (LEN_TRIM(series(id)%species) .GT. 0) CALL io_attr(fid, '/', 'species', TRIM(series(id)%species))
      CALL io_attr(fid, '/', 'axes', 'time')
      CALL io_attr(fid, '/', 'units', TRIM(series(id)%units))
      CALL io_attr(fid, '/', 'contents', 'DataStruct/data[time, component]: values; '// &
        'DataStruct/timeMesh: time; DataStruct/cstep, jobnum: step and run of each sample')
      CALL io_attr(fid, '/DataStruct/timeMesh', 'description', 'time of each sample')
      CALL io_attr(fid, '/DataStruct/timeMesh', 'units', 'L_ref/c_s')
      CALL io_attr(fid, '/DataStruct/data', 'description', TRIM(series(id)%desc))
      CALL io_attr(fid, '/DataStruct/data', 'units', TRIM(series(id)%units))
      CALL io_attr(fid, '/DataStruct/data', 'components', join(series(id)%comps))
      CALL io_attr(fid, '/DataStruct/cstep', 'description', 'time step index of each sample')
      CALL io_attr(fid, '/DataStruct/jobnum', 'description', 'run (restart) that wrote each sample')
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
  !> A new frame of kind 2, 3 or 5: the frame counter is the number of frames
  !! written so far, the file index of this one (from 0).
  SUBROUTINE out_frame_begin(kind)
    USE basic, ONLY: time, cstep, jobnum, iframe2d, iframe3d, iframe5d
    INTEGER, INTENT(IN) :: kind
    cur_t = REAL(time,dp); cur_cs = REAL(cstep,dp); cur_job = jobnum
    SELECT CASE (kind)
    CASE (2); cur_frame(2) = iframe2d; iframe2d = iframe2d + 1
    CASE (3); cur_frame(3) = iframe3d; iframe3d = iframe3d + 1
    CASE (5); cur_frame(5) = iframe5d; iframe5d = iframe5d + 1
    END SELECT
  END SUBROUTINE out_frame_begin

  !> Put the series on disk with every frame.
  SUBROUTINE out_frame_end(kind)
    INTEGER, INTENT(IN) :: kind
    IF (kind .LT. 2) RETURN
    CALL out_flush
  END SUBROUTINE out_frame_end

  SUBROUTINE put_frame_c2(id, arr)   ! (ky,kx)
    USE parallel, ONLY: my_id
    INTEGER,     INTENT(IN) :: id
    COMPLEX(xp), INTENT(IN) :: arr(:,:)
    IF ((.NOT. frames(id)%active) .OR. (my_id .NE. 0)) RETURN
    CALL write_split_frame(id, RESHAPE(arr, (/1, SIZE(arr,1), SIZE(arr,2), 1/)), 2)
  END SUBROUTINE put_frame_c2

  SUBROUTINE put_frame_c3(id, arr)   ! (ky,kx,z), (c,ky,kx) or (c,p,j)
    USE parallel, ONLY: my_id
    INTEGER,     INTENT(IN) :: id
    COMPLEX(xp), INTENT(IN) :: arr(:,:,:)
    IF ((.NOT. frames(id)%active) .OR. (my_id .NE. 0)) RETURN
    IF (frames(id)%shape .EQ. SH_FIELD) THEN
      CALL write_split_frame(id, RESHAPE(arr, (/1, SIZE(arr,1), SIZE(arr,2), SIZE(arr,3)/)), 3)
    ELSE
      CALL write_split_frame(id, RESHAPE(arr, (/SIZE(arr,1), SIZE(arr,2), SIZE(arr,3), 1/)), 2)
    ENDIF
  END SUBROUTINE put_frame_c3

  SUBROUTINE put_frame_c4(id, arr)   ! (c,ky,kx,z) or (c,p,j,z)
    USE parallel, ONLY: my_id
    INTEGER,     INTENT(IN) :: id
    COMPLEX(xp), INTENT(IN) :: arr(:,:,:,:)
    IF ((.NOT. frames(id)%active) .OR. (my_id .NE. 0)) RETURN
    CALL write_split_frame(id, arr, 3)
  END SUBROUTINE put_frame_c4

  !> One split frame file in the legacy Gkeyll HDF5 layout. f is the quantity
  !! as stored, (nc, n2, n3, n4) with n4 = 1 for a 2d frame; postgkyl sees
  !! the axes (kx, ky[, z]) or (p, j[, z]) and the components re/im of each
  !! component of the quantity.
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
    IF (na .NE. SIZE(frames(id)%comps)) &
      ERROR STOP '>> ERROR << output: a frame put with another number of components than registered'
    is_kxky = (frames(id)%shape .NE. SH_PJ)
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
    IF (na .EQ. 1) THEN
      comps = (/'re', 'im'/)
    ELSE
      DO a = 1, na
        comps(2*a-1) = 're_'//TRIM(frames(id)%comps(a))
        comps(2*a)   = 'im_'//TRIM(frames(id)%comps(a))
      ENDDO
    ENDIF
    ! cell bounds such that the cell centres are the grid points
    DO k = 1, ndim
      CALL bounds(axis_coord(ax(k)), lo(k), up(k))
    ENDDO
    fname = out_split_file(frames(id)%name, cur_frame(frames(id)%kind))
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
    CALL io_attr(fid, '/StructGridField', 'description', TRIM(frames(id)%desc))
    CALL io_attr(fid, '/StructGridField', 'units', TRIM(frames(id)%units))
    CALL io_attr(fid, '/StructGridField', 'components', join(comps))
    CALL io_group(fid, '/timeData')
    CALL io_attr(fid, '/timeData', 'vsType', 'time')
    CALL io_attr(fid, '/timeData', 'vsTime', cur_t)
    CALL io_attr(fid, '/timeData', 'vsStep', INT(cur_cs))
    CALL io_group(fid, '/grid')
    DO k = 1, ndim
      CALL io_write(fid, '/grid/'//TRIM(ax(k)), axis_coord(ax(k)), (/nc(k)/))
      CALL io_attr(fid, '/grid/'//TRIM(ax(k)), 'description', axis_desc(ax(k)))
      CALL io_attr(fid, '/grid/'//TRIM(ax(k)), 'units', axis_units(ax(k)))
    ENDDO
    CALL write_meta_io(fid, frames(id)%name, frames(id)%desc, cur_frame(frames(id)%kind))
    IF (ndim .EQ. 3) THEN
      CALL io_attr(fid, '/', 'axes', TRIM(ax(1))//','//TRIM(ax(2))//','//TRIM(ax(3)))
    ELSE
      CALL io_attr(fid, '/', 'axes', TRIM(ax(1))//','//TRIM(ax(2)))
    ENDIF
    CALL io_attr(fid, '/', 'components', join(comps))
    IF (LEN_TRIM(frames(id)%species) .GT. 0) CALL io_attr(fid, '/', 'species', TRIM(frames(id)%species))
    IF (LEN_TRIM(frames(id)%defn) .GT. 0) CALL io_attr(fid, '/', 'definition', TRIM(frames(id)%defn))
    CALL io_attr(fid, '/', 'is_complex', 1)
    IF (is_kxky) CALL io_attr(fid, '/', 'kx_order', 'increasing')
    CALL io_attr(fid, '/', 'units', TRIM(frames(id)%units))
    IF (is_kxky) THEN
      CALL io_attr(fid, '/', 'contents', 'StructGridField['//TRIM(join_axes(ax(1:ndim)))// &
        ', component]: Fourier coefficients, ky >= 0 (re/im of each component); '// &
        'grid/<axis>: coordinates; timeData: time, cstep')
    ELSE
      CALL io_attr(fid, '/', 'contents', 'StructGridField['//TRIM(join_axes(ax(1:ndim)))// &
        ', component]: values (re/im of each component); grid/<axis>: coordinates; timeData: time, cstep')
    ENDIF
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

  FUNCTION axis_desc(name) RESULT(d)
    CHARACTER(len=*), INTENT(IN) :: name
    CHARACTER(len=160) :: d
    SELECT CASE (TRIM(name))
    CASE ('kx'); d = 'radial wavenumber kx (increasing order)'
    CASE ('ky'); d = 'binormal wavenumber ky >= 0'
    CASE ('z');  d = 'parallel coordinate: straight field-line poloidal angle'
    CASE ('p');  d = 'Hermite degree p'
    CASE ('j');  d = 'Laguerre degree j'
    CASE DEFAULT; d = ''
    END SELECT
  END FUNCTION axis_desc

  FUNCTION axis_units(name) RESULT(u)
    CHARACTER(len=*), INTENT(IN) :: name
    CHARACTER(len=32) :: u
    SELECT CASE (TRIM(name))
    CASE ('kx', 'ky'); u = '1/rho_s'
    CASE ('z');        u = 'rad'
    CASE DEFAULT;      u = '-'
    END SELECT
  END FUNCTION axis_units

  FUNCTION join_axes(list) RESULT(s)
    CHARACTER(len=*), INTENT(IN) :: list(:)
    CHARACTER(len=64) :: s
    INTEGER :: k
    s = TRIM(list(1))
    DO k = 2, SIZE(list)
      s = TRIM(s)//', '//TRIM(list(k))
    ENDDO
  END FUNCTION join_axes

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

  !> The 5d state of the current frame, full array on rank 0
  !! (Na,Np,Nj,Nky,Nkx,Nz): one file per species, <sim>-<species>_<frame>.h5,
  !! like Gkeyll's distribution-function files. It holds the phase-space state
  !! N_a^{pj}(ky,kx,z) in the legacy Gkeyll layout (axes kx, ky, z, p, j, kx
  !! increasing; components re, im), which postgkyl reads, and is the
  !! checkpoint gyacomo -r reads: always written in double precision, with
  !! /grid/kx_fft_index (the FFT order of kx), the grid sizes in
  !! /data/input/grid and the input file in /files/STDIN.<jobnum>. With the
  !! adaptive step, adt_dt_min and adt_n_failures are the state of its
  !! controller (with dt, the step that produced the state), so that a
  !! restart takes the same steps as the uninterrupted run.
  SUBROUTINE out_put_moments(full, input_fname, adt_dt_min, adt_n_failures)
    USE basic,    ONLY: jobnum, dt
    USE parallel, ONLY: my_id
    USE futils,   ONLY: openf, creatg, closef, putfile
    USE mpi
    COMPLEX(xp),      INTENT(IN) :: full(:,:,:,:,:,:)
    CHARACTER(len=*), INTENT(IN) :: input_fname
    REAL(xp), OPTIONAL, INTENT(IN) :: adt_dt_min
    INTEGER,  OPTIONAL, INTENT(IN) :: adt_n_failures
    CHARACTER(len=2), PARAMETER :: ax(5) = ['kx', 'ky', 'z ', 'p ', 'j ']
    CHARACTER(len=512) :: fname, part
    CHARACTER(len=32)  :: stdin_name
    REAL(dp), ALLOCATABLE :: w(:)
    REAL(dp) :: lo(5), up(5)
    INTEGER  :: nc(5), na, np, nj, nky, nkx, nz, ia, ip, ij, iky, ikx, iz, k, m, fidf
    INTEGER(HID_T) :: fid
    REAL(dp) :: w0
    IF (my_id .NE. 0) RETURN
    w0 = MPI_WTIME()
    na  = SIZE(full,1); np  = SIZE(full,2); nj = SIZE(full,3)
    nky = SIZE(full,4); nkx = SIZE(full,5); nz = SIZE(full,6)
    nc  = (/nkx, nky, nz, np, nj/)
    DO k = 1, 5
      CALL bounds(axis_coord(ax(k)), lo(k), up(k))
    ENDDO
    IF (jobnum .LE. 99) THEN
      WRITE(stdin_name,'(a,i2.2)') "/files/STDIN.", jobnum
    ELSE
      WRITE(stdin_name,'(a,i0)')   "/files/STDIN.", jobnum
    ENDIF
    ALLOCATE(w(2*np*nj*nky*nkx*nz))   ! (re/im, j, p, z, ky, kx), kx increasing
    DO ia = 1, na
      DO iz = 1, nz
        DO ikx = 1, nkx
          DO iky = 1, nky
            DO ij = 1, nj
              DO ip = 1, np
                m = 1 + 2*(ij-1 + nj*(ip-1 + np*(iz-1 + nz*(iky-1 + nky*(kx_pos(ikx)-1)))))
                w(m)   = REAL(full(ia,ip,ij,iky,ikx,iz), dp)
                w(m+1) = REAL(AIMAG(full(ia,ip,ij,iky,ikx,iz)), dp)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      fname = out_split_file(TRIM(spec_names(ia)), cur_frame(5))
      part  = TRIM(fname)//'.part'
      CALL io_create(part, fid)
      CALL io_group(fid, '/StructGrid')
      CALL io_attr(fid, '/StructGrid', 'vsType', 'mesh')
      CALL io_attr(fid, '/StructGrid', 'vsKind', 'uniform')
      CALL io_attr(fid, '/StructGrid', 'vsLowerBounds', lo)
      CALL io_attr(fid, '/StructGrid', 'vsUpperBounds', up)
      CALL io_attr(fid, '/StructGrid', 'vsNumCells',    nc)
      CALL io_write(fid, '/StructGridField', w, (/2, nj, np, nz, nky, nkx/), .FALSE.)
      CALL io_attr(fid, '/StructGridField', 'vsType', 'variable')
      CALL io_attr(fid, '/StructGridField', 'vsMesh', 'StructGrid')
      CALL io_attr(fid, '/StructGridField', 'vsCentering', 'zonal')
      CALL io_attr(fid, '/StructGridField', 'description', &
        'gyrocenter moments N_a^{pj}(kx,ky,z) of species '//TRIM(spec_names(ia)))
      CALL io_attr(fid, '/StructGridField', 'units', 'normalized code units')
      CALL io_attr(fid, '/StructGridField', 'components', 're,im')
      ! the state of the run at this frame, read back by gyacomo -r
      CALL io_attr(fid, '/StructGridField', 'time',   cur_t)
      CALL io_attr(fid, '/StructGridField', 'cstep',  INT(cur_cs))
      CALL io_attr(fid, '/StructGridField', 'jobnum', cur_job)
      CALL io_attr(fid, '/StructGridField', 'dt',     REAL(dt,dp))
      ! the adaptive step controller (root attributes, next to dt)
      IF (PRESENT(adt_dt_min)) &
        CALL io_attr(fid, '/', 'adaptive_dt_min', REAL(adt_dt_min,dp))
      IF (PRESENT(adt_n_failures)) &
        CALL io_attr(fid, '/', 'adaptive_n_failures', adt_n_failures)
      CALL io_group(fid, '/timeData')
      CALL io_attr(fid, '/timeData', 'vsType', 'time')
      CALL io_attr(fid, '/timeData', 'vsTime', cur_t)
      CALL io_attr(fid, '/timeData', 'vsStep', INT(cur_cs))
      CALL io_group(fid, '/grid')
      DO k = 1, 5
        CALL io_write(fid, '/grid/'//TRIM(ax(k)), axis_coord(ax(k)), (/nc(k)/))
        CALL io_attr(fid, '/grid/'//TRIM(ax(k)), 'description', axis_desc(ax(k)))
        CALL io_attr(fid, '/grid/'//TRIM(ax(k)), 'units', axis_units(ax(k)))
      ENDDO
      CALL io_write_int(fid, '/grid/kx_fft_index', kx_pos)
      CALL io_attr(fid, '/grid/kx_fft_index', 'description', &
        'position in grid/kx of each kx of the code (FFT order), from 1')
      CALL write_meta_io(fid, TRIM(spec_names(ia)), &
        'phase-space state of species '//TRIM(spec_names(ia))//': gyrocenter moments N_a^{pj}(kx,ky,z)', &
        cur_frame(5))
      CALL io_attr(fid, '/', 'species', TRIM(spec_names(ia)))
      CALL io_attr(fid, '/', 'axes', 'kx,ky,z,p,j')
      CALL io_attr(fid, '/', 'components', 're,im')
      CALL io_attr(fid, '/', 'is_complex', 1)
      CALL io_attr(fid, '/', 'kx_order', 'increasing')
      CALL io_attr(fid, '/', 'units', 'normalized code units')
      CALL io_attr(fid, '/', 'contents', 'StructGridField[kx, ky, z, p, j, component]: '// &
        'N_a^pj (re, im); grid/<axis>: coordinates; restart checkpoint (gyacomo -r)')
      ! what gyacomo -r checks
      CALL io_group(fid, '/data/input/grid')
      CALL io_attr(fid, '/data/input/grid', 'Np',  np)
      CALL io_attr(fid, '/data/input/grid', 'Nj',  nj)
      CALL io_attr(fid, '/data/input/grid', 'Nky', nky)
      CALL io_attr(fid, '/data/input/grid', 'Nkx', nkx)
      CALL io_attr(fid, '/data/input/grid', 'Nz',  nz)
      CALL io_attr(fid, '/data/input/grid', 'deltap', g_deltap)
      CALL io_attr(fid, '/', 'prec', 'd')   ! precision of the reals, for futils (openf)
      CALL io_close(fid)
      CALL openf(part, fidf)
      CALL creatg(fidf, '/files', 'files')
      CALL putfile(fidf, TRIM(stdin_name), TRIM(input_fname))
      CALL closef(fidf)
      CALL io_rename(part, fname)
    ENDDO
    DEALLOCATE(w)
    io_seconds = io_seconds + (MPI_WTIME() - w0)
  END SUBROUTINE out_put_moments

  !> <sim>-geometry.h5, the z-dependent geometry (rank 0, once per
  !! run). vals(z, k) is the quantity names(k) on the z grid; it is written as
  !! a legacy Gkeyll frame over z (components = names) and as /geometry/<name>.
  !! The scalars go to the root attributes.
  SUBROUTINE out_write_geometry(names, descs, vals, snames, svals, map_ok)
    USE parallel, ONLY: my_id
    CHARACTER(len=*), INTENT(IN) :: names(:), descs(:), snames(:)
    REAL(xp),         INTENT(IN) :: vals(:,:), svals(:)
    LOGICAL,          INTENT(IN) :: map_ok
    INTEGER(HID_T) :: fid
    CHARACTER(len=512) :: fname, part
    REAL(dp), ALLOCATABLE :: w(:,:)
    REAL(dp) :: lo(1), up(1)
    INTEGER :: nz, nc, k
    IF (my_id .NE. 0) RETURN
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
      CALL io_attr(fid, '/geometry/'//TRIM(names(k)), 'description', TRIM(descs(k)))
    ENDDO
    CALL write_meta_io(fid, 'geometry', 'z-dependent geometry: metric, field-line coordinates and map')
    CALL io_attr(fid, '/', 'axes', 'z')
    CALL io_attr(fid, '/', 'components', join(names))
    CALL io_attr(fid, '/', 'contents', 'StructGridField[z, component]: geometric quantities; '// &
      'geometry/<name>: the same, one dataset each; root: field-line map scalars')
    CALL io_attr(fid, '/StructGridField', 'description', 'z-dependent geometry (components)')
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
  !> The frame to restart from: the one given with -r, or with -r last the
  !! last frame of the first species. Every species must have its
  !! <sim>-<species>_<n>.h5 (else the run stops). Called on all ranks.
  SUBROUTINE out_restart_source(names, n)
    USE parallel, ONLY: my_id
    USE cli,      ONLY: cli_restart_frame
    USE mpi
    CHARACTER(len=*), INTENT(IN) :: names(:)  ! the species of the run
    INTEGER, INTENT(OUT) :: n   ! the frame to restart from (-r N, or the last one)
    INTEGER :: ierr, ia
    CHARACTER(len=512) :: miss
    n = cli_restart_frame()
    IF (my_id .EQ. 0) THEN
      IF (n .EQ. -1) THEN ! last: the last frame of the first species
        DO WHILE (io_exists(out_split_file(TRIM(names(1)), n+1)))
          n = n + 1
        ENDDO
      ENDIF
      miss = ''
      IF (n .LT. 0) THEN
        WRITE(*,'(A)') ' >> ERROR << no '//TRIM(sim_name)//'-'//TRIM(names(1))// &
                       '_<frame>.h5 to restart from in '//TRIM(output_dir)
      ELSE
        DO ia = 1, SIZE(names)
          IF (.NOT. io_exists(out_split_file(TRIM(names(ia)), n))) THEN
            miss = out_split_file(TRIM(names(ia)), n)
            EXIT
          ENDIF
        ENDDO
        IF (LEN_TRIM(miss) .GT. 0) THEN
          WRITE(*,'(A)') ' >> ERROR << restart file not found: '//TRIM(miss)
          n = -1
        ENDIF
      ENDIF
    ENDIF
    CALL MPI_BCAST(n, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
    IF (n .LT. 0) CALL MPI_ABORT(MPI_COMM_WORLD, 3, ierr)
  END SUBROUTINE out_restart_source

  !> Rank 0, before anything is written: make output_dir one timeline.
  !!  - restart at time t_r: the series are cut to t <= t_r and the frames
  !!    with t > t_r are moved aside (superseded_<jobnum>/), so that the run
  !!    continues the timeline of the checkpoint; the frame counters continue
  !!    from the frames kept.
  !!  - fresh run: whatever a previous run left in output_dir is moved aside.
  SUBROUTINE prepare_timeline
    USE basic, ONLY: time, jobnum, iframe0d, iframe2d, iframe3d, iframe5d
    REAL(dp) :: tkeep, t
    INTEGER  :: id, idx, kept(5), nk
    LOGICAL  :: ok, moving
    CHARACTER(len=512) :: f
    IF (restarted) THEN
      ! the samples and frames of the restart time are kept (this run does
      ! not write them again, see out_skip_initial)
      tkeep = REAL(time,dp) + 1.e-9_dp*MAX(1._dp, ABS(REAL(time,dp)))
    ELSE
      tkeep = -HUGE(1._dp)
    ENDIF
    kept = 0
    ! frames: kept while their time is <= tkeep, moved aside from the first later one
    DO id = 1, nframes
      idx = 0
      moving = .FALSE.
      DO
        f = out_split_file(frames(id)%name, idx)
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
        nk = MAX(nk, idx)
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
