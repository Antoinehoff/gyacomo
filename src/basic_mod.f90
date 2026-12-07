MODULE basic
  !   Basic module for time dependent problems
  use, intrinsic :: iso_c_binding
  use prec_const, ONLY : xp
  IMPLICIT none
  PRIVATE
  ! INPUT PARAMETERS: namelist TIME_STEPPING (Gkeyll-like, first group of the
  ! input file). Outputs are evenly spaced in time over [0, t_end]:
  !   3d frames     every t_end/(num_frames*write_3d_frequency)
  !   2d frames     every t_end/(num_frames*write_2d_frequency)
  !   5d frames     every t_end/(num_frames*write_5d_frequency) (restart checkpoints)
  !   time series   every t_end/int_diag_calc_num
  !   terminal line every t_end/(num_frames*print_frequency)
  ! (a frequency or count of 0 turns that output off). The time step is
  ! adaptive unless dt > 0 is given.
  real(xp), PUBLIC, PROTECTED :: t_end              = -1._xp  ! final time (required)
  INTEGER,  PUBLIC, PROTECTED :: num_frames         = 10      ! number of frames over t_end
  real(xp), PUBLIC, PROTECTED :: write_2d_frequency = 1._xp   ! 2d (outboard midplane) frames, per frame
  real(xp), PUBLIC, PROTECTED :: write_3d_frequency = 1._xp   ! 3d frames, per frame
  real(xp), PUBLIC, PROTECTED :: write_5d_frequency = 0.1_xp  ! 5d moments (checkpoints), per frame
  INTEGER,  PUBLIC, PROTECTED :: int_diag_calc_num  = -1      ! time series samples over t_end (default 100 per frame)
  real(xp), PUBLIC, PROTECTED :: print_frequency    = 1._xp   ! terminal progress lines, per frame
  CHARACTER(len=10), PUBLIC, PROTECTED :: time_stepper = 'RK4' ! explicit Runge-Kutta scheme
  real(xp), PUBLIC, PROTECTED :: cfl_frac           = 1._xp   ! fraction of the stability limit (adaptive dt)
  real(xp), PUBLIC, PROTECTED :: dt_input           = -1._xp  ! dt in TIME_STEPPING: > 0 fixed step, else adaptive
  real(xp), PUBLIC, PROTECTED :: dt_failure_tol     = 1.e-4_xp! a step below dt_failure_tol x first dt fails
  INTEGER,  PUBLIC, PROTECTED :: num_failures_max   = 20      ! consecutive failed steps before the run stops
  real(xp), PUBLIC, PROTECTED :: max_runtime        = 1.e9_xp ! wall time limit [s]
  real(xp), PUBLIC, PROTECTED :: dt         = 1.0      ! Time step (current)
  INTEGER,  PUBLIC, PROTECTED :: VERBOSE_LVL= 0        ! tune the amount of std out (0: only time and fluxes, 1: MPI distribution, 2: all stages of init); set in DIAGNOSTICS
  ! Auxiliary variables
  real(xp), PUBLIC, PROTECTED :: time   = 0            ! Current simulation time (Init from restart file)

  INTEGER, PUBLIC, PROTECTED  :: jobnum  = 0           ! Job number
  INTEGER, PUBLIC, PROTECTED  :: step    = 0           ! Calculation step of this run
  INTEGER, PUBLIC, PROTECTED  :: cstep   = 0           ! Current step number (Init from restart file)
  LOGICAL, PUBLIC             :: nlend   = .FALSE.     ! Signal end of run
  LOGICAL, PUBLIC             :: crashed = .FALSE.     ! Signal end of crashed run
  INTEGER, PUBLIC :: iframe0d = 0 ! counting the number of times 0d datasets are outputed (for diagnose)
  INTEGER, PUBLIC :: iframe2d = 0 ! counting the number of times 2d datasets are outputed (for diagnose)
  INTEGER, PUBLIC :: iframe3d = 0 ! counting the number of times 3d datasets are outputed (for diagnose)
  INTEGER, PUBLIC :: iframe5d = 0 ! counting the number of times 5d datasets are outputed (for diagnose)
  ! input file name
  CHARACTER(len=256), PUBLIC, PROTECTED :: input_file = "params.in" 
  !  List of logical file units
  INTEGER, PUBLIC, PROTECTED :: lu_in   = 90 ! File duplicated from STDIN
  INTEGER, PUBLIC, PROTECTED :: lu_stop = 91 ! stop file, see subroutine TESEND
  INTEGER, PUBLIC, PROTECTED :: lu_ttr  = 92 ! time trace text file (txtonly diag mode)
  INTEGER, PUBLIC, PROTECTED :: lu_chk  = 93 ! phi snapshot file, see SPIT_SNAPSHOT_CHECK
  ! To measure computation time
  type :: chrono
    real(xp) :: tstart !start of the chrono
    real(xp) :: tstop  !stop 
    real(xp) :: ttot   !cumulative time
  end type chrono
  ! Define the chronos for each relevant routines
  type(chrono), PUBLIC, PROTECTED :: chrono_runt, chrono_mrhs, chrono_advf, chrono_pois, chrono_sapj,&
   chrono_diag, chrono_chck, chrono_step, chrono_clos, chrono_ghst, chrono_coll, chrono_napj, &
   chrono_grad, chrono_ExBs
#ifdef TEST_SVD
  ! A chrono for SVD tests
  type(chrono), PUBLIC, PROTECTED :: chrono_CLA
#endif
  ! This sets if the outputs is done through a large gather or using parallelization from futils
  !  it is recommended to set it to .true.
  LOGICAL, PUBLIC, PROTECTED :: GATHERV_OUTPUT = .true.
  ! Store as a parameter the path to the main directory of the code 
  ! (the path to gyacomo dir is stored during the compilation)
#ifdef __GYACDIR__
  CHARACTER(len=*), PUBLIC, PARAMETER :: maindir = __GYACDIR__
#else
  CHARACTER(len=*), PUBLIC, PARAMETER :: maindir = ""
#endif
  ! Routines interfaces
  PUBLIC :: allocate_array, basic_outputinputs,basic_data, basic_readinputs, output_period, set_verbose_lvl, show_title,&
            speak, str, increase_step, increase_cstep, increase_time, display_h_min_s,&
            set_basic_cp, daytim, start_chrono, stop_chrono, change_dt, day_and_time_str
  ! Interface for allocating arrays, these routines allocate and initialize directly to zero
  INTERFACE allocate_array
    MODULE PROCEDURE allocate_array_xp1,allocate_array_xp2,allocate_array_xp3, &
                     allocate_array_xp4, allocate_array_xp5, allocate_array_xp6, allocate_array_xp7
    MODULE PROCEDURE allocate_array_dc1,allocate_array_dc2,allocate_array_dc3, &
                     allocate_array_dc4, allocate_array_dc5, allocate_array_dc6, allocate_array_dc7
    MODULE PROCEDURE allocate_array_i1,allocate_array_i2,allocate_array_i3,allocate_array_i4
    MODULE PROCEDURE allocate_array_l1,allocate_array_l2,allocate_array_l3,allocate_array_l4
  END INTERFACE allocate_array

  INTERFACE str
    MODULE PROCEDURE str_xp, str_int
  END INTERFACE

CONTAINS
  !================================================================================
  SUBROUTINE basic_data
    !   Find the input file and init the chronometers (the namelists are read
    !   by readinputs, TIME_STEPPING first through basic_readinputs)
    use prec_const
    IMPLICIT NONE

    CALL find_input_file

    !Init chronometers
    chrono_runt%ttot = 0
    chrono_coll%ttot = 0
    chrono_mrhs%ttot = 0
    chrono_pois%ttot = 0
    chrono_sapj%ttot = 0
    chrono_napj%ttot = 0
    chrono_grad%ttot = 0
    chrono_advf%ttot = 0
    chrono_ghst%ttot = 0
    chrono_clos%ttot = 0
    chrono_chck%ttot = 0
    chrono_diag%ttot = 0
    chrono_step%ttot = 0
    chrono_ExBs%ttot = 0
#ifdef TEST_SVD
    chrono_CLA%ttot = 0
#endif
  END SUBROUTINE basic_data

  !> Read the TIME_STEPPING namelist. It may sit anywhere in the file (the
  !! convention is first); the file is rewound before and after, so that the
  !! groups read next start from the top.
  SUBROUTINE basic_readinputs
    use prec_const
    IMPLICIT NONE
    REAL(xp) :: dt
    INTEGER  :: ios
    CHARACTER(len=256) :: msg
    NAMELIST /TIME_STEPPING/ t_end, num_frames, write_2d_frequency, write_3d_frequency, &
                             write_5d_frequency, int_diag_calc_num, print_frequency, time_stepper, cfl_frac, &
                             dt, dt_failure_tol, num_failures_max, max_runtime
    dt = -1._xp
    REWIND(lu_in)
    READ(lu_in, nml=TIME_STEPPING, iostat=ios, iomsg=msg)
    IF (ios .NE. 0) THEN
      WRITE(*,'(A)') ' >> ERROR << TIME_STEPPING namelist: '//TRIM(msg)
      ERROR STOP '>> ERROR << the input file needs a valid &TIME_STEPPING group (t_end, num_frames, ...)'
    ENDIF
    REWIND(lu_in)
    IF (t_end .LE. 0._xp) ERROR STOP '>> ERROR << TIME_STEPPING: t_end must be given (> 0)'
    IF (num_frames .LT. 0) ERROR STOP '>> ERROR << TIME_STEPPING: num_frames must be >= 0'
    IF ((write_2d_frequency .LT. 0._xp) .OR. (write_3d_frequency .LT. 0._xp) .OR. &
        (write_5d_frequency .LT. 0._xp) .OR. (print_frequency .LT. 0._xp)) &
      ERROR STOP '>> ERROR << TIME_STEPPING: write_*_frequency and print_frequency must be >= 0'
    IF (int_diag_calc_num .LT. 0) int_diag_calc_num = 100*MAX(num_frames,1)
    IF (cfl_frac .LE. 0._xp) ERROR STOP '>> ERROR << TIME_STEPPING: cfl_frac must be > 0'
    ! (the local dt is the namelist key; change_dt sets the module's dt)
    dt_input = dt
    IF (dt_input .GT. 0._xp) CALL change_dt(dt_input)
  END SUBROUTINE basic_readinputs

  !> The interval between two outputs of a kind, from TIME_STEPPING (<= 0: off).
  REAL(xp) FUNCTION output_period(kind)
    IMPLICIT NONE
    CHARACTER(len=*), INTENT(IN) :: kind   ! '0d', '2d', '3d', '5d' or 'print'
    REAL(xp) :: f
    output_period = -1._xp
    SELECT CASE (kind)
    CASE ('0d')
      IF (int_diag_calc_num .GT. 0) output_period = t_end/REAL(int_diag_calc_num,xp)
      RETURN
    CASE ('2d'); f = write_2d_frequency
    CASE ('3d'); f = write_3d_frequency
    CASE ('5d'); f = write_5d_frequency
    CASE ('print'); f = print_frequency
    CASE DEFAULT; f = 0._xp
    END SELECT
    IF ((num_frames .GT. 0) .AND. (f .GT. 0._xp)) output_period = t_end/(REAL(num_frames,xp)*f)
  END FUNCTION output_period

  SUBROUTINE set_verbose_lvl(lvl)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: lvl
    VERBOSE_LVL = lvl
  END SUBROUTINE set_verbose_lvl

  SUBROUTINE basic_outputinputs(fid)
    !
    !    Write the input parameters to the output header
    !
    USE prec_const
    USE futils, ONLY: attach, creatd
    IMPLICIT NONE
    INTEGER, INTENT(in) :: fid
    CHARACTER(len=256)  :: str
    WRITE(str,'(a)') '/data/input/time_stepping'
    CALL creatd(fid, 0,(/0/),TRIM(str),'Time stepping input')
    CALL attach(fid, TRIM(str), "t_end",              t_end)
    CALL attach(fid, TRIM(str), "num_frames",         num_frames)
    CALL attach(fid, TRIM(str), "write_2d_frequency", write_2d_frequency)
    CALL attach(fid, TRIM(str), "write_3d_frequency", write_3d_frequency)
    CALL attach(fid, TRIM(str), "write_5d_frequency", write_5d_frequency)
    CALL attach(fid, TRIM(str), "int_diag_calc_num",  int_diag_calc_num)
    CALL attach(fid, TRIM(str), "print_frequency",    print_frequency)
    CALL attach(fid, TRIM(str), "time_stepper",       TRIM(time_stepper))
    CALL attach(fid, TRIM(str), "cfl_frac",           cfl_frac)
    CALL attach(fid, TRIM(str), "dt",                 dt_input)
    CALL attach(fid, TRIM(str), "dt_failure_tol",     dt_failure_tol)
    CALL attach(fid, TRIM(str), "num_failures_max",   num_failures_max)
    CALL attach(fid, TRIM(str), "max_runtime",        max_runtime)
    CALL attach(fid, TRIM(str), "start_time",         time)
    CALL attach(fid, TRIM(str), "start_cstep",        cstep)
    CALL attach(fid, TRIM(str), "start_jobnum",       jobnum)
  END SUBROUTINE basic_outputinputs
  !! Increments private attributes
  SUBROUTINE increase_step
    IMPLICIT NONE
    step  = step  + 1
  END SUBROUTINE
  SUBROUTINE increase_cstep
    IMPLICIT NONE
    cstep  = cstep  + 1
  END SUBROUTINE
  SUBROUTINE change_dt(new_dt)
    IMPLICIT NONE
    REAL(xp), INTENT(IN) :: new_dt   
    dt = new_dt
  END SUBROUTINE
  SUBROUTINE increase_time
    IMPLICIT NONE
    time  = time  + dt
  END SUBROUTINE
  SUBROUTINE set_basic_cp(cstep_cp,time_cp,jobnum_cp)
    IMPLICIT NONE
    REAL(xp), INTENT(IN) :: time_cp
    INTEGER,  INTENT(IN) :: cstep_cp, jobnum_cp
    cstep  = cstep_cp
    time   = time_cp
    jobnum = jobnum_cp+1
  END SUBROUTINE
  !! Chrono handling
  SUBROUTINE start_chrono(timer)
    IMPLICIT NONE
    type(chrono) :: timer
    CALL cpu_time(timer%tstart)
  END SUBROUTINE
  SUBROUTINE stop_chrono(timer)
    IMPLICIT NONE
    type(chrono) :: timer
    CALL cpu_time(timer%tstop)
    timer%ttot = timer%ttot + (timer%tstop-timer%tstart)
  END SUBROUTINE
  !================================================================================
  ! routine to speak in the terminal according to the verbose level
  ! The larger the verbose level, the more std output
  SUBROUTINE speak(message,priority)
    USE parallel, ONLY: my_id
    IMPLICIT NONE
    ! input variables
    CHARACTER(len=*),  INTENT(IN) :: message
    INTEGER,           INTENT(IN) :: priority
    ! local variables
    CHARACTER(len=16) :: indent
    INTEGER :: i_
    indent = ''
    DO i_ = 1,priority
      indent = trim(indent)//'-'
    ENDDO
    IF (priority .LE. VERBOSE_LVL) THEN
      IF(my_id .EQ. 0) write(*,*) trim(indent)//message
    ENDIF
  END SUBROUTINE
  !================================================================================
  SUBROUTINE find_input_file
    ! The input file is the one given with -i (see the cli module); without
    ! it, params.in or fort.90 in the working directory, as before.
    USE cli, ONLY: cli_input
    IMPLICIT NONE
    LOGICAL :: mlexist, file_found
    file_found = .false. ! to check if the input file was correctly set
    IF (LEN_TRIM(cli_input) .GT. 0) THEN
      input_file = cli_input
      INQUIRE(file=TRIM(input_file), exist=mlexist)
      IF (.NOT. mlexist) THEN
        WRITE(*,*)  'Error stop: input file '//TRIM(input_file)//' not found.'
        ERROR STOP
      ENDIF
      CALL speak('Reading input '//TRIM(input_file),0)
      OPEN(lu_in, file=TRIM(input_file))
      file_found = .true.
    ELSE
      ! Default: a fort.90 or params.in input file is present
      INQUIRE(file='fort.90', exist=mlexist)
      IF ( mlexist ) THEN
        CALL speak('Reading default input file (fort.90)',1)
        input_file = 'fort.90'
        OPEN(lu_in, file='fort.90')
        file_found = .true.
      ENDIF
      ! Test a parameters.in input file
      INQUIRE(file='params.in', exist=mlexist)
      IF ( mlexist ) THEN
        CALL speak('Reading default input file (params.in)',1)
        input_file = 'params.in'
        OPEN(lu_in, file='params.in')
        file_found = .true.
      ENDIF
    ENDIF
    IF(.NOT. file_found) ERROR STOP "Error stop: input file not found (give one with -i, or have params.in or fort.90 in the working directory)"

  END SUBROUTINE find_input_file
  !================================================================================
  SUBROUTINE daytim(str)
    !   Print date and time
    USE parallel, ONLY: my_id
    use prec_const
    IMPLICIT NONE

    CHARACTER(len=*) , INTENT(in) :: str
    CHARACTER(len=16) :: d, t, dat, time
    !________________________________________________________________________________
    !
    CALL DATE_AND_TIME(d,t)
    dat=d(7:8) // '/' // d(5:6) // '/' // d(1:4)
    time=t(1:2) // ':' // t(3:4) // ':' // t(5:10)
    IF (my_id .EQ. 0) &
      WRITE(*,'(a,1x,a,1x,a)') str, dat(1:10), time(1:12)
    !
  END SUBROUTINE daytim
    !================================================================================
  CHARACTER(64) FUNCTION day_and_time_str()
    !   Print date and time
    USE parallel, ONLY: my_id
    use prec_const
    IMPLICIT NONE
    CHARACTER(len=16) :: d, t, dat, time
    !________________________________________________________________________________
    !
    CALL DATE_AND_TIME(d,t)
    dat=d(7:8) // '/' // d(5:6) // '/' // d(1:4)
    time=t(1:2) // ':' // t(3:4) // ':' // t(5:10)
    day_and_time_str = trim(dat(1:10)//' '//trim(time(1:12)))
    RETURN
  END
  !================================================================================
  SUBROUTINE display_h_min_s(time)
    USE parallel, ONLY: my_id
    IMPLICIT NONE
    real(xp) :: time
    integer  :: days, hours, mins, secs
    days = FLOOR(time/24./3600.);
    hours= FLOOR(time/3600.);
    mins = FLOOR(time/60.);
    secs = FLOOR(time);

    IF ( days .GT. 0 ) THEN !display day h min s
      hours = NINT((time/3600./24. - days) * 24)
      mins  = NINT((time/3600. - days*24. - hours) * 60)
      secs  = NINT((time/60. - days*24.*60 - hours*60 - mins) * 60)
      IF (my_id .EQ. 0) WRITE(*,*) 'CPU Time = ', days, '[day]', hours, '[h]', mins, '[min]', secs, '[s]'
      IF (my_id .EQ. 0) WRITE(*,*) '(',time,'[s])'

    ELSEIF ( hours .GT. 0 ) THEN !display h min s
      mins  = NINT((time/3600. - hours) * 60)
      secs  = NINT((time/60. - hours*60 - mins) * 60)
      IF (my_id .EQ. 0) WRITE(*,*) 'CPU Time = ', hours, '[h]', mins, '[min]', secs, '[s]'
      IF (my_id .EQ. 0) WRITE(*,*) '(',time,'[s])'

    ELSEIF ( mins .GT. 0 ) THEN !display min s
      secs  = NINT((time/60. - mins) * 60)
      IF (my_id .EQ. 0) WRITE(*,*) 'CPU Time = ', mins, '[min]', secs, '[s]'
      IF (my_id .EQ. 0) WRITE(*,*) '(',time,'[s])'

    ELSE ! display s
      IF (my_id .EQ. 0) WRITE(*,*) 'CPU Time = ', FLOOR(time), '[s]'

    ENDIF
  END SUBROUTINE display_h_min_s
!================================================================================

  function str_xp(k) result( str_ )
  !   "Convert an integer to string."
      REAL(xp), intent(in) :: k
      character(len=10):: str_
      write (str_, "(G10.2)") k
      str_ = adjustl(str_)
  end function str_xp

  function str_int(k) result( str_ )
  !   "Convert an integer to string."
      integer, intent(in) :: k
      character(len=10)   :: str_
      write (str_, "(I8)") k
      str_ = adjustl(str_)
  end function str_int

! To allocate arrays of doubles, integers, etc. at run time
  SUBROUTINE allocate_array_xp1(a,is1,ie1)
    IMPLICIT NONE
    real(xp), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1
    ALLOCATE(a(is1:ie1))
    a=0.0_xp
  END SUBROUTINE allocate_array_xp1

  SUBROUTINE allocate_array_xp2(a,is1,ie1,is2,ie2)
    IMPLICIT NONE
    real(xp), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2
    ALLOCATE(a(is1:ie1,is2:ie2))
    a=0.0_xp
  END SUBROUTINE allocate_array_xp2

  SUBROUTINE allocate_array_xp3(a,is1,ie1,is2,ie2,is3,ie3)
    IMPLICIT NONE
    real(xp), DIMENSION(:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3))
    a=0.0_xp
  END SUBROUTINE allocate_array_xp3

  SUBROUTINE allocate_array_xp4(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4)
    IMPLICIT NONE
    real(xp), DIMENSION(:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4))
    a=0.0_xp
  END SUBROUTINE allocate_array_xp4

  SUBROUTINE allocate_array_xp5(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5)
    IMPLICIT NONE
    real(xp), DIMENSION(:,:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4,is5:ie5))
    a=0.0_xp
  END SUBROUTINE allocate_array_xp5

  SUBROUTINE allocate_array_xp6(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6)
    IMPLICIT NONE
    real(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4,is5:ie5,is6:ie6))
    a=0.0_xp
  END SUBROUTINE allocate_array_xp6

  SUBROUTINE allocate_array_xp7(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6,is7,ie7)
    IMPLICIT NONE
    REAL(xp), DIMENSION(:,:,:,:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6,is7,ie7
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4,is5:ie5,is6:ie6,is7:ie7))
    a=0.0_xp
  END SUBROUTINE allocate_array_xp7
  !========================================

  SUBROUTINE allocate_array_dc1(a,is1,ie1)
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1
    ALLOCATE(a(is1:ie1))
    a=CMPLX(0.,0.,xp)
  END SUBROUTINE allocate_array_dc1

  SUBROUTINE allocate_array_dc2(a,is1,ie1,is2,ie2)
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2
    ALLOCATE(a(is1:ie1,is2:ie2))
    a=CMPLX(0.,0.,xp)
  END SUBROUTINE allocate_array_dc2

  SUBROUTINE allocate_array_dc3(a,is1,ie1,is2,ie2,is3,ie3)
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3))
    a=CMPLX(0.,0.,xp)
  END SUBROUTINE allocate_array_dc3

  SUBROUTINE allocate_array_dc4(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4)
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4))
    a=CMPLX(0.,0.,xp)
  END SUBROUTINE allocate_array_dc4

  SUBROUTINE allocate_array_dc5(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5)
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(:,:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4,is5:ie5))
    a=CMPLX(0.,0.,xp)
  END SUBROUTINE allocate_array_dc5

  SUBROUTINE allocate_array_dc6(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6)
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4,is5:ie5,is6:ie6))
    a=CMPLX(0.,0.,xp)
  END SUBROUTINE allocate_array_dc6

  SUBROUTINE allocate_array_dc7(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6,is7,ie7)
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(:,:,:,:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4,is5,ie5,is6,ie6,is7,ie7
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4,is5:ie5,is6:ie6,is7:ie7))
    a=CMPLX(0.,0.,xp)
  END SUBROUTINE allocate_array_dc7
  !========================================

  SUBROUTINE allocate_array_i1(a,is1,ie1)
    IMPLICIT NONE
    INTEGER, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1
    ALLOCATE(a(is1:ie1))
    a=0
  END SUBROUTINE allocate_array_i1

  SUBROUTINE allocate_array_i2(a,is1,ie1,is2,ie2)
    IMPLICIT NONE
    INTEGER, DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2
    ALLOCATE(a(is1:ie1,is2:ie2))
    a=0
  END SUBROUTINE allocate_array_i2

  SUBROUTINE allocate_array_i3(a,is1,ie1,is2,ie2,is3,ie3)
    IMPLICIT NONE
    INTEGER, DIMENSION(:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3))
    a=0
  END SUBROUTINE allocate_array_i3

  SUBROUTINE allocate_array_i4(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4)
    IMPLICIT NONE
    INTEGER, DIMENSION(:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4))
    a=0
  END SUBROUTINE allocate_array_i4

  !========================================

  SUBROUTINE allocate_array_l1(a,is1,ie1)
    IMPLICIT NONE
    LOGICAL, DIMENSION(:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1
    ALLOCATE(a(is1:ie1))
    a=.false.
  END SUBROUTINE allocate_array_l1

  SUBROUTINE allocate_array_l2(a,is1,ie1,is2,ie2)
    IMPLICIT NONE
    LOGICAL, DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2
    ALLOCATE(a(is1:ie1,is2:ie2))
    a=.false.
  END SUBROUTINE allocate_array_l2

  SUBROUTINE allocate_array_l3(a,is1,ie1,is2,ie2,is3,ie3)
    IMPLICIT NONE
    LOGICAL, DIMENSION(:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3))
    a=.false.
  END SUBROUTINE allocate_array_l3

  SUBROUTINE allocate_array_l4(a,is1,ie1,is2,ie2,is3,ie3,is4,ie4)
    IMPLICIT NONE
    LOGICAL, DIMENSION(:,:,:,:), ALLOCATABLE, INTENT(INOUT) :: a
    INTEGER, INTENT(IN) :: is1,ie1,is2,ie2,is3,ie3,is4,ie4
    ALLOCATE(a(is1:ie1,is2:ie2,is3:ie3,is4:ie4))
    a=.false.
  END SUBROUTINE allocate_array_l4

  SUBROUTINE show_title
  USE parallel, ONLY: my_id
  IMPLICIT NONE
  INCLUDE 'srcinfo/srcinfo.h' ! for the code version
  IF(my_id .EQ. 0) THEN
    write(*,*) "=============================================="
    write(*,*) "   ______                                     "
    write(*,*) "  / ____/_  ______ __________  ____ ___  ____ "
    write(*,*) " / / __/ / / / __ `/ ___/ __ \/ __ `__ \/ __ \"
    write(*,*) "/ /_/ / /_/ / /_/ / /__/ /_/ / / / / / / /_/ /"
    write(*,*) "\____/\__, /\__,_/\___/\____/_/ /_/ /_/\____/ "
    write(*,*) "     /____/                                   "
    write(*,*) " "
    write(*,*) 'This is the GYACOMO code'
    write(*,*) 'version: ', VERSION
    write(*,*) '(github.com/Antoinehoff/gyacomo)'
    write(*,*) "=============================================="
  ENDIF
  END SUBROUTINE show_title

END MODULE basic
