MODULE cli
  !   Command line of the gyacomo executable.
  !
  !   gyacomo [-i FILE] [-r N|last] [--dp N] [--dy N] [--dz N] [-h] [--version]
  !
  !   Only options are accepted (any order, "--opt value" or "--opt=value").
  !   The arguments are parsed once by cli_parse, before MPI is initialised;
  !   errors, -h and --version are acted upon by ppinit once the rank is known.
  !   Unit tests do not call cli_parse: they read their own arguments and set
  !   what they need with cli_set_decomposition and cli_set_input.
  !   This module uses no other module of the code.
  IMPLICIT NONE
  PRIVATE

  CHARACTER(len=256), PUBLIC, PROTECTED :: cli_input   = ''  ! input namelist file ('' = default)
  CHARACTER(len=32),  PUBLIC, PROTECTED :: cli_restart = ''  ! '' (fresh run), 'last' or a frame number
  INTEGER,            PUBLIC, PROTECTED :: cli_dp = 0, cli_dy = 0, cli_dz = 0 ! 0 = not given
  LOGICAL,            PUBLIC, PROTECTED :: cli_help    = .FALSE.
  LOGICAL,            PUBLIC, PROTECTED :: cli_version = .FALSE.
  CHARACTER(len=512), PUBLIC, PROTECTED :: cli_error   = ''  ! '' = the command line is valid

  PUBLIC :: cli_parse, cli_set_decomposition, cli_set_input, cli_set_restart, &
            cli_print_usage, cli_print_version, cli_restart_frame

CONTAINS

  SUBROUTINE cli_parse
    IMPLICIT NONE
    INTEGER :: nargs, i, ieq, l, ierr
    CHARACTER(len=512) :: arg, opt, val
    LOGICAL :: has_val, all_num
    nargs = COMMAND_ARGUMENT_COUNT()
    all_num = (nargs .GT. 0)
    i = 1
    DO WHILE (i .LE. nargs)
      CALL GET_COMMAND_ARGUMENT(i, arg, l, ierr)
      IF (ierr .NE. 0) THEN
        CALL set_error('argument '//TRIM(int2str(i))//' is too long')
        RETURN
      ENDIF
      IF (.NOT. is_integer(arg)) all_num = .FALSE.
      ! --opt=value form
      ieq = INDEX(arg, '=')
      has_val = (arg(1:1) .EQ. '-') .AND. (ieq .GT. 0)
      IF (has_val) THEN
        opt = arg(1:ieq-1)
        val = arg(ieq+1:)
      ELSE
        opt = arg
        val = ''
      ENDIF
      SELECT CASE (TRIM(opt))
      CASE ('-h', '--help')
        cli_help = .TRUE.
      CASE ('--version')
        cli_version = .TRUE.
      CASE ('-i', '--input')
        CALL take_value(i, has_val, val, opt); IF (LEN_TRIM(cli_error) .GT. 0) RETURN
        cli_input = val
      CASE ('-r', '--restart')
        CALL take_value(i, has_val, val, opt); IF (LEN_TRIM(cli_error) .GT. 0) RETURN
        IF ((TRIM(val) .NE. 'last') .AND. (.NOT. is_integer(val))) THEN
          CALL set_error('-r expects a frame number or "last", got "'//TRIM(val)//'"')
          RETURN
        ENDIF
        IF (is_integer(val)) THEN
          IF (str2int(val) .LT. 0) THEN
            CALL set_error('-r expects a frame number >= 0, got "'//TRIM(val)//'"')
            RETURN
          ENDIF
        ENDIF
        cli_restart = val
      CASE ('--dp', '--dy', '--dz')
        CALL take_value(i, has_val, val, opt); IF (LEN_TRIM(cli_error) .GT. 0) RETURN
        IF (.NOT. is_integer(val)) THEN
          CALL set_error(TRIM(opt)//' expects a positive integer, got "'//TRIM(val)//'"')
          RETURN
        ENDIF
        IF (str2int(val) .LT. 1) THEN
          CALL set_error(TRIM(opt)//' expects a positive integer, got "'//TRIM(val)//'"')
          RETURN
        ENDIF
        SELECT CASE (TRIM(opt))
        CASE ('--dp'); cli_dp = str2int(val)
        CASE ('--dy'); cli_dy = str2int(val)
        CASE ('--dz'); cli_dz = str2int(val)
        END SELECT
      CASE DEFAULT
        IF (arg(1:1) .EQ. '-' .AND. .NOT. is_integer(arg)) THEN
          CALL set_error('unknown option "'//TRIM(arg)//'"')
        ELSE
          CALL set_error('positional arguments are not accepted ("'//TRIM(arg)//'")')
        ENDIF
        EXIT
      END SELECT
      i = i + 1
    ENDDO
    ! Name the replacement of the old positional call "gyacomo Np Nky Nz [id]"
    IF ((LEN_TRIM(cli_error) .GT. 0) .AND. all_num .AND. &
        ((nargs .EQ. 1) .OR. (nargs .EQ. 3) .OR. (nargs .EQ. 4))) &
      CALL old_form_hint(nargs)

  CONTAINS

    SUBROUTINE take_value(i, has_val, val, opt)
      INTEGER,            INTENT(INOUT) :: i
      LOGICAL,            INTENT(IN)    :: has_val
      CHARACTER(len=*),   INTENT(INOUT) :: val
      CHARACTER(len=*),   INTENT(IN)    :: opt
      INTEGER :: l, ierr
      IF (has_val) RETURN
      IF (i .GE. COMMAND_ARGUMENT_COUNT()) THEN
        CALL set_error(TRIM(opt)//' needs a value')
        RETURN
      ENDIF
      i = i + 1
      CALL GET_COMMAND_ARGUMENT(i, val, l, ierr)
      IF (LEN_TRIM(val) .EQ. 0) CALL set_error(TRIM(opt)//' needs a value')
    END SUBROUTINE take_value

    SUBROUTINE old_form_hint(nargs)
      INTEGER, INTENT(IN) :: nargs
      CHARACTER(len=32) :: a(4)
      INTEGER :: k, l, ierr
      DO k = 1, nargs
        CALL GET_COMMAND_ARGUMENT(k, a(k), l, ierr)
      ENDDO
      SELECT CASE (nargs)
      CASE (1)
        cli_error = TRIM(cli_error)//'; the old call "gyacomo '//TRIM(a(1))// &
                    '" is now "gyacomo -i fort_'//TRIM(pad2(a(1)))//'.90" (or params_'//TRIM(pad2(a(1)))//'.in)'
      CASE (3)
        cli_error = TRIM(cli_error)//'; the old call "gyacomo '//TRIM(a(1))//' '//TRIM(a(2))//' '//TRIM(a(3))// &
                    '" is now "gyacomo --dp '//TRIM(a(1))//' --dy '//TRIM(a(2))//' --dz '//TRIM(a(3))//'"'
      CASE (4)
        cli_error = TRIM(cli_error)//'; the old call "gyacomo '//TRIM(a(1))//' '//TRIM(a(2))//' '//TRIM(a(3))//' '// &
                    TRIM(a(4))//'" is now "gyacomo --dp '//TRIM(a(1))//' --dy '//TRIM(a(2))//' --dz '//TRIM(a(3))// &
                    ' -i fort_'//TRIM(pad2(a(4)))//'.90" (or params_'//TRIM(pad2(a(4)))//'.in)'
      END SELECT
    END SUBROUTINE old_form_hint

  END SUBROUTINE cli_parse

  !> For unit tests (which do not call cli_parse): set the MPI decomposition.
  SUBROUTINE cli_set_decomposition(dp, dy, dz)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: dp, dy, dz
    cli_dp = dp; cli_dy = dy; cli_dz = dz
  END SUBROUTINE cli_set_decomposition

  !> For unit tests (which do not call cli_parse): set the input file.
  SUBROUTINE cli_set_input(fname)
    IMPLICIT NONE
    CHARACTER(len=*), INTENT(IN) :: fname
    cli_input = fname
  END SUBROUTINE cli_set_input

  !> For unit tests (which do not call cli_parse): ask a restart ('last' or N).
  SUBROUTINE cli_set_restart(frame)
    IMPLICIT NONE
    CHARACTER(len=*), INTENT(IN) :: frame
    cli_restart = frame
  END SUBROUTINE cli_set_restart

  !> Frame number given with -r (-1 for 'last', -2 when no restart was asked)
  INTEGER FUNCTION cli_restart_frame()
    IMPLICIT NONE
    IF (LEN_TRIM(cli_restart) .EQ. 0) THEN
      cli_restart_frame = -2
    ELSEIF (TRIM(cli_restart) .EQ. 'last') THEN
      cli_restart_frame = -1
    ELSE
      cli_restart_frame = str2int(cli_restart)
    ENDIF
  END FUNCTION cli_restart_frame

  SUBROUTINE cli_print_usage(unit)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: unit
    WRITE(unit,'(A)') 'usage: gyacomo [-i FILE] [-r N|last] [--dp N] [--dy N] [--dz N] [-h] [--version]'
    WRITE(unit,'(A)') ''
    WRITE(unit,'(A)') '  -i, --input FILE   input namelist file (default: params.in, else fort.90)'
    WRITE(unit,'(A)') '  -r, --restart N    restart from frame N: <output_dir>/<sim_name>-<species>_<N>.h5'
    WRITE(unit,'(A)') '                     of every species ("last" = the highest existing frame)'
    WRITE(unit,'(A)') '  --dp N             MPI processes along p   (default 1)'
    WRITE(unit,'(A)') '  --dy N             MPI processes along ky  (default num_procs/(dp*dz))'
    WRITE(unit,'(A)') '  --dz N             MPI processes along z   (default 1)'
    WRITE(unit,'(A)') '  -h, --help         print this message and exit'
    WRITE(unit,'(A)') '  --version          print the code version and exit'
    WRITE(unit,'(A)') ''
    WRITE(unit,'(A)') 'example: mpirun -np 8 gyacomo -i params.in --dy 4 --dz 2 -r last'
  END SUBROUTINE cli_print_usage

  SUBROUTINE cli_print_version(unit)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: unit
    INCLUDE 'srcinfo/srcinfo.h'
    WRITE(unit,'(A)') 'gyacomo '//TRIM(VERSION)
    WRITE(unit,'(A)') '  commit    : '//TRIM(COMMIT)
    WRITE(unit,'(A)') '  branch    : '//TRIM(BRANCH)
    WRITE(unit,'(A)') '  builddate : '//TRIM(EXECDATE)
    WRITE(unit,'(A)') '  host      : '//TRIM(HOST)
  END SUBROUTINE cli_print_version

  !----------------------------------------------------------------- helpers
  SUBROUTINE set_error(msg)
    CHARACTER(len=*), INTENT(IN) :: msg
    IF (LEN_TRIM(cli_error) .EQ. 0) cli_error = msg
  END SUBROUTINE set_error

  LOGICAL FUNCTION is_integer(s)
    CHARACTER(len=*), INTENT(IN) :: s
    INTEGER :: k, n, i0
    n = LEN_TRIM(s)
    is_integer = (n .GT. 0)
    IF (n .EQ. 0) RETURN
    i0 = 1
    IF ((s(1:1) .EQ. '-') .OR. (s(1:1) .EQ. '+')) i0 = 2
    IF (i0 .GT. n) THEN
      is_integer = .FALSE.
      RETURN
    ENDIF
    DO k = i0, n
      IF ((s(k:k) .LT. '0') .OR. (s(k:k) .GT. '9')) THEN
        is_integer = .FALSE.
        RETURN
      ENDIF
    ENDDO
  END FUNCTION is_integer

  INTEGER FUNCTION str2int(s)
    CHARACTER(len=*), INTENT(IN) :: s
    INTEGER :: ios
    READ(s,*,iostat=ios) str2int
    IF (ios .NE. 0) str2int = -1
  END FUNCTION str2int

  FUNCTION int2str(i) RESULT(s)
    INTEGER, INTENT(IN) :: i
    CHARACTER(len=16) :: s
    WRITE(s,'(I0)') i
  END FUNCTION int2str

  ! "1" -> "01" (the old fort_XX.90 naming)
  FUNCTION pad2(s) RESULT(p)
    CHARACTER(len=*), INTENT(IN) :: s
    CHARACTER(len=16) :: p
    INTEGER :: i, ios
    READ(s,*,iostat=ios) i
    IF ((ios .EQ. 0) .AND. (i .GE. 0) .AND. (i .LE. 99)) THEN
      WRITE(p,'(I2.2)') i
    ELSE
      p = s
    ENDIF
  END FUNCTION pad2

END MODULE cli
