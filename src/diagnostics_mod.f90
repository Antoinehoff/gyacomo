MODULE diagnostics
  !   Module for diagnostic parameters
  !
  !   What is output and when. Every quantity the run has is written: the
  !   cadences come from TIME_STEPPING (basic module: num_frames, the
  !   write_*_frequency and int_diag_calc_num). The quantities are computed and
  !   gathered here, then handed to the output module (output_mod.f90), which
  !   writes the files. Nothing in this module opens or writes a file.

  USE prec_const
  IMPLICIT NONE
  PRIVATE

  ! Namelist DIAGNOSTICS: where and how the output is written
  LOGICAL,            PUBLIC, PROTECTED :: write_doubleprecision = .TRUE.
  CHARACTER(len=256), PUBLIC, PROTECTED :: output_dir    = 'outputs' ! folder of the output files
  CHARACTER(len=64),  PUBLIC, PROTECTED :: sim_name      = 'gyacomo' ! prefix of the output files
  INTEGER,            PUBLIC, PROTECTED :: flush_every   = 100       ! time-series samples between flushes
  REAL(xp),           PUBLIC, PROTECTED :: flush_seconds = 60._xp    ! wall-clock seconds between flushes
  CHARACTER(len=256), PUBLIC :: input_fname

  ! stream ids of the output module (per species: index ia, the moment
  ! files of species ia: f2_mom/f3_mom(1:num_diag_moments(ia), ia))
  INTEGER :: id_prof = 0, id_dt = 0, id_dtest = 0, id_omnl = 0, id_lgam = 0, id_lom = 0, id_llns = 0
  INTEGER, ALLOCATABLE :: id_gflux(:), id_pflux(:), id_hflux(:), id_parnlW(:), id_parnldW(:)
  INTEGER :: f2_phi, f2_psi, f2_dbpar, f3_phi, f3_psi, f3_dbpar
  INTEGER, ALLOCATABLE :: f2_napj(:), f3_napjz(:), f5_state(:), f2_mom(:,:), f3_mom(:,:)
  INTEGER :: last_5d_cstep = -1  ! cstep of the last 5d frame (no duplicate at the end)

  PUBLIC :: diag_readinputs, diag_outputinputs, diagnose, spit_snapshot_check

CONTAINS

  SUBROUTINE diag_readinputs
    !    Read the input parameters
    USE basic,  ONLY : lu_in, set_verbose_lvl
    USE output, ONLY : out_configure
    USE prec_const
    IMPLICIT NONE
    INTEGER :: VERBOSE_LVL
    NAMELIST /DIAGNOSTICS/ output_dir, sim_name, flush_every, flush_seconds, &
                           write_doubleprecision, VERBOSE_LVL
    VERBOSE_LVL = 0
    READ(lu_in,diagnostics)
    CALL set_verbose_lvl(VERBOSE_LVL)
    CALL out_configure(output_dir, sim_name, flush_every, flush_seconds, &
                       write_doubleprecision)
  END SUBROUTINE diag_readinputs

  !> Input parameters, code information and the input file, into the header
  !! file (split) or the outputs_XX.h5 file (single).
  SUBROUTINE write_header_inputs(fid)
    USE basic,           ONLY: jobnum, basic_outputinputs
    USE grid,            ONLY: grid_outputinputs
    USE geometry,        ONLY: geometry_outputinputs
    USE model,           ONLY: model_outputinputs
    USE closure,         ONLY: closure_outputinputs
    USE species,         ONLY: species_outputinputs
    USE collision,       ONLY: coll_outputinputs
    USE initial,         ONLY: initial_outputinputs
    USE time_integration,ONLY: time_integration_outputinputs
    USE parallel,        ONLY: parallel_outputinputs
    USE units,           ONLY: units_outputinputs
    USE linear_growth,   ONLY: linear_growth_outputinputs => lin_outputinputs
    USE adaptive_dt,     ONLY: adaptive_dt_outputinputs
    USE futils,          ONLY: creatg, creatd, attach, putfile, isgroup
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: fid
    CHARACTER(len=256)  :: str
    INCLUDE 'srcinfo/srcinfo.h'
    !  basic data group
    IF (.NOT. isgroup(fid, "/data")) CALL creatg(fid, "/data", "data")
    !  File group
    CALL creatg(fid, "/files", "files")
    CALL attach(fid, "/files",  "jobnum", jobnum)
    ! Add the code info and parameters to the file
    CALL creatg(fid, "/data/input", "input")
    CALL creatd(fid, 0,(/0/),"/data/input/codeinfo",'Code Information')
    CALL attach(fid, "/data/input/codeinfo",  "version",  VERSION) !defined in srcinfo.h
    CALL attach(fid, "/data/input/codeinfo",   "commit",   COMMIT) !defined in srcinfo.h
    CALL attach(fid, "/data/input/codeinfo",   "branch",   BRANCH) !defined in srcinfo.h
    CALL attach(fid, "/data/input/codeinfo",   "author",   AUTHOR) !defined in srcinfo.h
    CALL attach(fid, "/data/input/codeinfo", "execdate", EXECDATE) !defined in srcinfo.h
    CALL attach(fid, "/data/input/codeinfo",     "host",     HOST) !defined in srcinfo.h
    CALL            basic_outputinputs(fid)
    CALL             grid_outputinputs(fid)
    CALL         geometry_outputinputs(fid)
    CALL             diag_outputinputs(fid)
    CALL            model_outputinputs(fid)
    CALL          closure_outputinputs(fid)
    CALL          species_outputinputs(fid)
    CALL             coll_outputinputs(fid)
    CALL          initial_outputinputs(fid)
    CALL time_integration_outputinputs(fid)
    CALL         parallel_outputinputs(fid)
    CALL            units_outputinputs(fid)
    CALL    linear_growth_outputinputs(fid)
    CALL      adaptive_dt_outputinputs(fid)
    !  Save STDIN (input file) of this run
    IF(jobnum .LE. 99) THEN
       WRITE(str,'(a,i2.2)') "/files/STDIN.",jobnum
    ELSE
       WRITE(str,'(a,i3.2)') "/files/STDIN.",jobnum
    END IF
    CALL putfile(fid, TRIM(str), TRIM(input_fname),ionode=0)
  END SUBROUTINE write_header_inputs

  SUBROUTINE diagnose(kstep)
    !   Diagnostics, writing simulation state to disk
    USE basic,           ONLY: lu_in, chrono_runt, time, dt, display_h_min_s, t_end
    USE processing,      ONLY: pflux_x, hflux_x, compute_radial_transport, compute_radial_heatflux
    USE parallel,        ONLY: my_id
    USE units,           ONLY: WRITE_MW, pow_ref
    USE linear_growth,   ONLY: LIN_GROWTH, lin_measure, lin_print
    USE adaptive_dt,     ONLY: use_adaptive_dt
    USE output,          ONLY: out_skip_initial
    IMPLICIT NONE
    INTEGER, INTENT(in) :: kstep
    LOGICAL :: sample_0d, print_now
    CHARACTER(len=5)   :: pct
    CHARACTER(len=256) :: line
    !! Basic diagnose loop for reading input file, displaying advancement and ending
    IF ((kstep .EQ. 0)) THEN
      INQUIRE(unit=lu_in, name=input_fname)
      CLOSE(lu_in)
    ENDIF
    !! End diag
    IF (kstep .EQ. -1) THEN
       ! Display total run time
       CALL display_h_min_s(chrono_runt%ttot)
    END IF
    ! Is a time-series sample taken now
    sample_0d = (kstep .GE. 0)
    IF (sample_0d) sample_0d = is_due('0d')
    !! Linear eigenvalue measurement
    !  Collective, so it sits outside the rank 0 terminal block below, and ahead
    !  of the writing calls so that the values they store are the current ones.
    !  The time-series period is what sets the interval between two measurements.
    IF (LIN_GROWTH .AND. sample_0d) CALL lin_measure
    CALL diagnose_full(kstep)
    ! (not at kstep 0 of a restart, whose sample the previous run took)
    IF ((kstep .EQ. 0) .AND. out_skip_initial()) sample_0d = .FALSE.
    ! Terminal line, every t_end/(num_frames*print_frequency) (not at kstep 0
    ! of a restart: the previous run printed that time)
    print_now = (kstep .GE. 0)
    IF (print_now) print_now = is_due('print')
    IF ((kstep .EQ. 0) .AND. out_skip_initial()) print_now = .FALSE.
    ! the fluxes printed are those of the current state: computed here when
    ! no time-series sample was taken now (collective)
    IF (print_now .AND. (.NOT. sample_0d)) THEN
      CALL compute_radial_transport
      CALL compute_radial_heatflux
    ENDIF

    ! Terminal info, e.g. (two species)
    ! |t =    1.25e+01 ( 12.5%)| Pxe =    3.02e-08    | Qxi =    2.28e-08    | Qxe =    2.24e-08    |
    IF (print_now .AND. (my_id .EQ. 0)) THEN
      WRITE(pct,'(F5.1)') 100._xp*time/t_end
      line = '|t = '//es(time)//' ('//pct//'%)'
      IF (WRITE_MW) THEN ! Display MW
        line = TRIM(line)//'| Qxi = '//es(hflux_x(1)*pow_ref)//' MW |'
        IF (SIZE(hflux_x) .GT. 1) line = TRIM(line)//' Qxe = '//es(hflux_x(2)*pow_ref)//' MW |'
      ELSE ! Display normalized code values
        IF (SIZE(pflux_x) .GT. 1) THEN
          line = TRIM(line)//'| Pxe = '//es(pflux_x(2))//'    | Qxi = '//es(hflux_x(1))// &
                 '    | Qxe = '//es(hflux_x(2))//'    |'
        ELSE
          line = TRIM(line)//'| Qxi = '//es(hflux_x(1))//'    |'
        ENDIF
      ENDIF
      IF (use_adaptive_dt) line = TRIM(line)//' dt = '//es(dt)//'    |'
      WRITE(*,'(A)') TRIM(line)
      IF (LIN_GROWTH) CALL lin_print
    ENDIF

  CONTAINS
    !> x as ' X.XXe+XX' in an 11 character field (lowercase exponent)
    FUNCTION es(x) RESULT(str)
      REAL(xp), INTENT(IN) :: x
      CHARACTER(len=11) :: str
      INTEGER :: k
      WRITE(str,'(ES11.2E2)') x
      k = INDEX(str, 'E')
      IF (k .GT. 0) str(k:k) = 'e'
    END FUNCTION es
  END SUBROUTINE diagnose

  SUBROUTINE diagnose_full(kstep)
    USE basic,           ONLY: chrono_runt,cstep,crashed
    USE adaptive_dt,     ONLY: use_adaptive_dt, adaptive_dt_finalize_output
    USE parallel,        ONLY: my_id
    USE futils,          ONLY: attach
    USE output,          ONLY: out_skip_initial, out_close_begin, out_close_end, &
                               out_header_writer, fidres
    IMPLICIT NONE
    INTEGER, INTENT(in) :: kstep
    !____________________________________________________________________________
    !                   1.   Initial diagnostics
    IF ((kstep .EQ. 0)) CALL open_output
    !_____________________________________________________________________________
    !                   2.   Periodic diagnostics
    !
    IF (kstep .GE. 0) THEN
      ! a restart continues the timeline of the checkpoint: the samples and
      ! frames of the restart time are already in it
      IF ((kstep .EQ. 0) .AND. out_skip_initial()) RETURN
      IF (is_due('0d')) CALL diagnose_0d
      IF (is_due('2d')) CALL diagnose_2d
      IF (is_due('3d')) THEN
        CALL diagnose_3d
        ! Looks at the folder if the file check_phi exists and spits a snapshot
        ! of the current electrostatic potential in a basic text file
        CALL spit_snapshot_check
      ENDIF
      IF (is_due('5d')) CALL diagnose_5d
    !_____________________________________________________________________________
    !                   3.   Final diagnostics
    ELSEIF (kstep .EQ. -1) THEN
      ! the last state is always saved (restart checkpoint), unless the run
      ! crashed or it was just saved
      IF(.NOT. crashed) THEN
        IF (cstep .NE. last_5d_cstep) THEN
          IF(my_id .EQ. 0) write(*,*) 'Saving last state'
          CALL diagnose_5d
        ENDIF
      ENDIF
      ! final attributes of the header, then close
      CALL out_close_begin
      IF (out_header_writer()) THEN
        CALL attach(fidres, "/data/input","cpu_time",chrono_runt%ttot)
        IF (use_adaptive_dt) CALL adaptive_dt_finalize_output(fidres)
      ENDIF
      CALL out_close_end
    END IF
  END SUBROUTINE diagnose_full

  !> Open the output, declare every stream and write the header (inputs,
  !! grids and metric). Called on all ranks at kstep = 0.
  SUBROUTINE open_output
    USE basic,         ONLY: speak
    USE grid,          ONLY: kxarray_full, kyarray_full, zarray_full, parray_full, jarray_full, &
                             deltap, pmax, jmax, total_na
    USE species,       ONLY: name
    USE geometry,      ONLY: geom, q0, shear, eps
    USE model,         ONLY: LINEARITY, beta
    USE units,         ONLY: R_ref, B_ref, T_ref, n_ref, m_ref, q_ref
    USE adaptive_dt,   ONLY: adaptive_dt_gather_map
    USE output,        ONLY: out_open, out_set_grids, out_meta, out_start, &
                             out_header_writer, out_header_done, fidres
    IMPLICIT NONE
    INTEGER :: ia
    CHARACTER(len=512) :: spl
    CALL out_open
    ! the grids and species of the frames, and the run metadata of every file
    CALL out_set_grids(kxarray_full, kyarray_full, zarray_full, REAL(parray_full,xp), &
                       REAL(jarray_full,xp), name, deltap)
    spl = ''
    DO ia = 1, total_na
      IF (ia .EQ. 1) THEN
        spl = TRIM(name(ia))
      ELSE
        spl = TRIM(spl)//','//TRIM(name(ia))
      ENDIF
    ENDDO
    CALL out_meta('species',   TRIM(spl))
    CALL out_meta('Na',        total_na)
    CALL out_meta('pmax',      pmax)
    CALL out_meta('jmax',      jmax)
    CALL out_meta('geometry',  TRIM(geom))
    CALL out_meta('q0',        q0)
    CALL out_meta('shear',     shear)
    CALL out_meta('eps',       eps)
    CALL out_meta('LINEARITY', TRIM(LINEARITY))
    CALL out_meta('beta',      beta)
    CALL out_meta('normalization', 'lengths: k in 1/rho_s, z in rad (parallel angle), '// &
                                   'times in R/c_s (see /data/input/units in the header for references)')
    CALL out_meta('R_ref', R_ref); CALL out_meta('B_ref', B_ref); CALL out_meta('T_ref', T_ref)
    CALL out_meta('n_ref', n_ref); CALL out_meta('m_ref', m_ref); CALL out_meta('q_ref', q_ref)
    ! every stream the code knows (the ones not written now too)
    CALL register_streams
    ! split: the timeline is prepared and the header created
    CALL out_start
    ! header content (the gathers inside are collective)
    CALL adaptive_dt_gather_map
    IF (out_header_writer()) CALL write_header_inputs(fidres)
    CALL write_static
    CALL write_geometry_file
    CALL out_header_done
    CALL speak('output opened in '//TRIM(output_dir),2)
  END SUBROUTINE open_output

  !> Declare every output stream of the code to the output module (the ones
  !! the run does not have, e.g. psi without EM, are declared inactive).
  SUBROUTINE register_streams
    USE basic,         ONLY: speak
    USE grid,          ONLY: total_na, total_nky, kyarray_full, deltap
    USE species,       ONLY: name, diag_moments, num_diag_moments
    USE model,         ONLY: EM, BPAR, PARNL
    USE linear_growth, ONLY: LIN_GROWTH
    USE adaptive_dt,   ONLY: use_adaptive_dt
    USE output,        ONLY: out_register_series, out_register_frame, SH_FIELD, SH_KYKX, SH_PJ
    IMPLICIT NONE
    CHARACTER(len=64), ALLOCATABLE :: kyc(:), comps(:)
    CHARACTER(len=64) :: one(1) = (/'value'/)
    CHARACTER(len=64) :: prof(15), sp
    CHARACTER(len=512) :: desc, defn, units, skipped
    LOGICAL :: pnl
    CHARACTER(len=*), PARAMETER :: CODE = 'normalized code units'
    CHARACTER(len=*), PARAMETER :: GB_P = 'gyroBohm: n_ref c_s rho_s^2/L_ref^2'
    CHARACTER(len=*), PARAMETER :: GB_Q = 'gyroBohm: n_ref T_ref c_s rho_s^2/L_ref^2'
    CHARACTER(len=*), PARAMETER :: DBPAR_UNITS = '(delta B_par/B0(z)) (L_ref/rho_s)'
    INTEGER :: ia, iky, np, k, nmax
    ALLOCATE(kyc(total_nky))
    DO iky = 1, total_nky
      WRITE(kyc(iky),'(A,G0.6)') 'ky=', kyarray_full(iky)
    ENDDO
    pnl = (TRIM(PARNL) .NE. 'none')
    !------------------------------------------------------- time series
    np = 14
    prof(1:14) = (/'Tc_rhs       ','Tc_adv_field ','Tc_clos      ','Tc_ghost     ', &
                   'Tc_coll      ','Tc_poisson   ','Tc_Sapj      ','Tc_checkfield', &
                   'Tc_diag      ','Tc_grad      ','Tc_nadiab    ','Tc_ExBshear  ', &
                   'Tc_step      ','Tc_io        '/)
#ifdef TEST_SVD
    np = np + 1; prof(np) = 'Tc_CLA'
#endif
    id_prof    = out_register_series('profiler', &
      'cumulative CPU time spent in each part of the code (Tc_io: wall time of the output)', &
      prof(1:np), .TRUE., 's')
    id_dt      = out_register_series('dt', 'time step that produced the state', one, use_adaptive_dt, 'L_ref/c_s')
    id_dtest   = out_register_series('dt_est', &
      'stability limit of the state the step started from (cfl_frac = 1)', one, use_adaptive_dt, 'L_ref/c_s')
    id_omnl    = out_register_series('omega_nl', &
      'ExB CFL frequency of the state the step started from', one, use_adaptive_dt, 'c_s/L_ref')
    id_lgam    = out_register_series('lin_gamma', 'linear growth rate, per ky', kyc, LIN_GROWTH, 'c_s/L_ref')
    id_lom     = out_register_series('lin_omega', 'linear frequency, per ky',   kyc, LIN_GROWTH, 'c_s/L_ref')
    ! The fields written out are renormalised; multiplying them by
    ! EXP(lin_lnscale) recovers the amplitude the run would have had.
    id_llns    = out_register_series('lin_lnscale', &
      'cumulative log of the rescaling of the fields: multiply them by exp(lin_lnscale) '// &
      'for the amplitude the run would have had', one, LIN_GROWTH, '-')
    ALLOCATE(id_gflux(total_na), id_pflux(total_na), id_hflux(total_na), &
             id_parnlW(total_na), id_parnldW(total_na))
    DO ia = 1, total_na
      sp = name(ia)
      id_gflux(ia)   = out_register_series(TRIM(sp)//'_gflux_x', &
        'radial gyrocenter particle flux of species '//TRIM(sp), (/'gflux_x'/), .TRUE., GB_P, TRIM(sp))
      id_pflux(ia)   = out_register_series(TRIM(sp)//'_pflux_x', &
        'radial particle flux of species '//TRIM(sp), (/'pflux_x'/), .TRUE., GB_P, TRIM(sp))
      id_hflux(ia)   = out_register_series(TRIM(sp)//'_hflux_x', &
        'radial heat flux of species '//TRIM(sp), (/'hflux_x'/), .TRUE., GB_Q, TRIM(sp))
      id_parnlW(ia)  = out_register_series(TRIM(sp)//'_parnl_W', &
        'sum of |N_a^pj|^2 over p, j, kx, ky (z average) of species '//TRIM(sp), &
        (/'parnl_W'/), pnl, CODE, TRIM(sp))
      id_parnldW(ia) = out_register_series(TRIM(sp)//'_parnl_dWdt', &
        'rate of change of parnl_W due to the parallel nonlinearity, species '//TRIM(sp), &
        (/'parnl_dWdt'/), pnl, 'normalized code units per L_ref/c_s', TRIM(sp))
    ENDDO
    !------------------------------------------------------------ fields
    f2_phi   = out_register_frame('obmp_field', 'electrostatic potential phi(ky,kx) at the outboard midplane (z = 0)', &
                                  2, SH_FIELD, .TRUE., 'e phi/T_e (L_ref/rho_s)')
    f2_psi   = out_register_frame('obmp_apar',  'parallel magnetic vector potential A_par = psi(ky,kx) at the outboard midplane', &
                                  2, SH_FIELD, EM, CODE)
    f2_dbpar = out_register_frame('obmp_dbpar', 'parallel magnetic fluctuation delta B_par(ky,kx) at the outboard midplane', &
                                  2, SH_FIELD, BPAR, DBPAR_UNITS)
    f3_phi   = out_register_frame('field', 'electrostatic potential phi(ky,kx,z)', 3, SH_FIELD, .TRUE., &
                                  'e phi/T_e (L_ref/rho_s)')
    f3_psi   = out_register_frame('apar',  'parallel magnetic vector potential A_par = psi(ky,kx,z)', &
                                  3, SH_FIELD, EM, CODE)
    f3_dbpar = out_register_frame('dbpar', 'parallel magnetic fluctuation delta B_par(ky,kx,z)', &
                                  3, SH_FIELD, BPAR, DBPAR_UNITS)
    !--------------------------------------------- per species: moments and state
    nmax = MAXVAL(num_diag_moments(1:total_na))
    ALLOCATE(f2_napj(total_na), f3_napjz(total_na), f5_state(total_na), &
             f2_mom(nmax,total_na), f3_mom(nmax,total_na))
    f2_mom = 0; f3_mom = 0
    skipped = ''
    DO ia = 1, total_na
      sp = name(ia)
      DO k = 1, num_diag_moments(ia)
        ! Without odd Hermite moments (deltap = 2: Nz = 1 and no EM, the odd
        ! and even hierarchies separate and only the even one is evolved) the
        ! moments made of odd p only are zero: they are not written (the sets
        ! keep their components, as in Gkeyll)
        IF ((deltap .EQ. 2) .AND. odd_p_only(diag_moments(k,ia))) THEN
          IF (INDEX(','//TRIM(skipped)//',', ','//TRIM(diag_moments(k,ia))//',') .EQ. 0) THEN
            IF (LEN_TRIM(skipped) .GT. 0) skipped = TRIM(skipped)//','
            skipped = TRIM(skipped)//TRIM(diag_moments(k,ia))
          ENDIF
          CYCLE
        ENDIF
        CALL moment_set(diag_moments(k,ia), comps, desc, defn, units)
        f3_mom(k,ia) = out_register_frame(TRIM(sp)//'_'//TRIM(diag_moments(k,ia)), &
          TRIM(desc)//', species '//TRIM(sp), 3, SH_KYKX, .TRUE., TRIM(units), comps, TRIM(sp), &
          TRIM(defn))
        f2_mom(k,ia) = out_register_frame(TRIM(sp)//'_obmp_'//TRIM(diag_moments(k,ia)), &
          TRIM(desc)//', species '//TRIM(sp)//', at the outboard midplane (z = 0)', &
          2, SH_KYKX, .TRUE., TRIM(units), comps, TRIM(sp), TRIM(defn))
      ENDDO
      f3_napjz(ia) = out_register_frame(TRIM(sp)//'_Napjz', &
        'moment spectrum sum_{kx,ky} |N_a^{pj}|^2 at each z, species '//TRIM(sp)// &
        ' (real: the imaginary part is zero)', 3, SH_PJ, .TRUE., CODE, species=TRIM(sp))
      f2_napj(ia)  = out_register_frame(TRIM(sp)//'_obmp_Napj', &
        'moment spectrum sum_{kx,ky} |N_a^{pj}|^2 at the outboard midplane, species '//TRIM(sp)// &
        ' (real: the imaginary part is zero)', 2, SH_PJ, .TRUE., CODE, species=TRIM(sp))
      ! the phase-space state, <sim>-<sp>_<frame>.h5 (written by out_put_moments)
      f5_state(ia) = out_register_frame(TRIM(sp), 'phase-space state N_a^{pj}(ky,kx,z), restart checkpoint', &
        5, SH_PJ, .TRUE., CODE, species=TRIM(sp))
    ENDDO
    IF (LEN_TRIM(skipped) .GT. 0) CALL speak('gk moments '//TRIM(skipped)// &
      ' not written: the odd Hermite moments are not evolved (Nz = 1, no EM), they are zero',0)
    DEALLOCATE(kyc)
  END SUBROUTINE register_streams

  !> The gk moments made of odd Hermite degrees only (zero when deltap = 2)
  LOGICAL FUNCTION odd_p_only(mname)
    CHARACTER(len=*), INTENT(IN) :: mname
    odd_p_only = ANY(TRIM(mname) .EQ. [CHARACTER(len=8) :: 'M1', 'M3par', 'M3perp', 'M3'])
  END FUNCTION odd_p_only

  !> Components, description, definition and units of the gk moment file
  !! mname of a species (Gkeyll's names, gkyl_mom_type.h). See build_moment.
  SUBROUTINE moment_set(mname, comps, desc, defn, units)
    CHARACTER(len=*),               INTENT(IN)  :: mname
    CHARACTER(len=64), ALLOCATABLE, INTENT(OUT) :: comps(:)
    CHARACTER(len=*),               INTENT(OUT) :: desc, defn, units
    CHARACTER(len=*), PARAMETER :: GC = 'gyrocenter moment (no gyroaverage) of the delta f '// &
                                        'fluctuation, Fourier coefficients: '
    CHARACTER(len=*), PARAMETER :: LIN = 'linearized about the background Maxwellian F_M (delta f), '// &
                                         'T_0/m = v_th^2: '
    SELECT CASE (TRIM(mname))
    CASE ('M0')
      comps = [CHARACTER(len=64) :: 'M0'];     desc = 'gyrocenter density M0'
      defn  = GC//'M0 = int f';                units = 'n_0'
    CASE ('M1')
      comps = [CHARACTER(len=64) :: 'M1'];     desc = 'parallel momentum density M1'
      defn  = GC//'M1 = int v_par f';          units = 'n_0 c_s'
    CASE ('M2par')
      comps = [CHARACTER(len=64) :: 'M2par'];  desc = 'parallel energy moment M2par'
      defn  = GC//'M2par = int v_par^2 f';     units = 'n_0 c_s^2'
    CASE ('M2perp')
      comps = [CHARACTER(len=64) :: 'M2perp']; desc = 'perpendicular energy moment M2perp'
      defn  = GC//'M2perp = int (2 mu B/m) f'; units = 'n_0 c_s^2'
    CASE ('M2')
      comps = [CHARACTER(len=64) :: 'M2'];     desc = 'energy moment M2'
      defn  = GC//'M2 = M2par + M2perp';       units = 'n_0 c_s^2'
    CASE ('M3par')
      comps = [CHARACTER(len=64) :: 'M3par'];  desc = 'parallel heat moment M3par'
      defn  = GC//'M3par = int v_par^3 f';     units = 'n_0 c_s^3'
    CASE ('M3perp')
      comps = [CHARACTER(len=64) :: 'M3perp']; desc = 'perpendicular heat moment M3perp'
      defn  = GC//'M3perp = int v_par (2 mu B/m) f'; units = 'n_0 c_s^3'
    CASE ('M3')
      comps = [CHARACTER(len=64) :: 'M3'];     desc = 'heat moment M3'
      defn  = GC//'M3 = M3par + M3perp';       units = 'n_0 c_s^3'
    CASE ('M0M1M2')
      comps = [CHARACTER(len=64) :: 'M0', 'M1', 'M2'];  desc = 'moments M0, M1, M2'
      defn  = GC//'M0 = int f, M1 = int v_par f, M2 = int (v_par^2 + 2 mu B/m) f'
      units = 'n_0 c_s^k for M_k'
    CASE ('M0M1M2M3')
      comps = [CHARACTER(len=64) :: 'M0', 'M1', 'M2', 'M3'];  desc = 'moments M0, M1, M2, M3'
      defn  = GC//'M0 = int f, M1 = int v_par f, M2 = int (v_par^2 + 2 mu B/m) f, '// &
              'M3 = int v_par (v_par^2 + 2 mu B/m) f'
      units = 'n_0 c_s^k for M_k'
    CASE ('M0M1M2parM2perp')
      comps = [CHARACTER(len=64) :: 'M0', 'M1', 'M2par', 'M2perp']
      desc  = 'moments M0, M1, M2par, M2perp'
      defn  = GC//'M0 = int f, M1 = int v_par f, M2par = int v_par^2 f, M2perp = int (2 mu B/m) f'
      units = 'n_0 c_s^k for M_k'
    CASE ('M0M1M2parM2perpM3parM3perp')
      comps = [CHARACTER(len=64) :: 'M0', 'M1', 'M2par', 'M2perp', 'M3par', 'M3perp']
      desc  = 'moments M0, M1, M2par, M2perp, M3par, M3perp'
      defn  = GC//'M0 = int f, M1 = int v_par f, M2par = int v_par^2 f, M2perp = int (2 mu B/m) f, '// &
              'M3par = int v_par^3 f, M3perp = int v_par (2 mu B/m) f'
      units = 'n_0 c_s^k for M_k'
    CASE ('MaxwellianMoments')
      comps = [CHARACTER(len=64) :: 'n', 'upar', 'T/m']
      desc  = 'Maxwellian moments n, u_par, T/m'
      defn  = LIN//'n = M0, u_par = M1/n_0, T/m = M2/(3 n_0) - (T_0/m) M0/n_0'
      units = 'n: n_0, upar: c_s, T/m: c_s^2'
    CASE ('BiMaxwellianMoments')
      comps = [CHARACTER(len=64) :: 'n', 'upar', 'Tpar/m', 'Tperp/m']
      desc  = 'bi-Maxwellian moments n, u_par, Tpar/m, Tperp/m'
      defn  = LIN//'n = M0, u_par = M1/n_0, Tpar/m = M2par/n_0 - (T_0/m) M0/n_0, '// &
              'Tperp/m = M2perp/(2 n_0) - (T_0/m) M0/n_0'
      units = 'n: n_0, upar: c_s, Tpar/m and Tperp/m: c_s^2'
    CASE ('HamiltonianMoments')
      comps = [CHARACTER(len=64) :: 'M0', 'mM1', 'H']
      desc  = 'Hamiltonian moments M0, m M1, H'
      defn  = 'H = int (m v_par^2/2 + mu B + q phi) f, '//LIN//'H = m M2/2 + q n_0 phi '// &
              '(phi not gyroaveraged, as in Gkeyll; the quadratic q phi delta n is left out)'
      units = 'M0: n_0, mM1: n_0 m_i c_s, H: n_0 T_e'
    CASE DEFAULT
      ERROR STOP '>> ERROR << diagnostics: unknown gk moment'
    END SELECT
  END SUBROUTINE moment_set

  !> The gk moment file mname of species ia, on the full grid (rank 0), from
  !! the gathered basic moments b(1:6,ky,kx,z) = M0, M1, M2par, M2perp, M3par,
  !! M3perp (compute_gk_moments) and phi(ky,kx,z). out(c,ky,kx,z).
  SUBROUTINE build_moment(mname, ia, b, phi, out)
    USE species,    ONLY: tau, sigma, q
    USE processing, ONLY: GKM_M0, GKM_M1, GKM_M2PAR, GKM_M2PERP, GKM_M3PAR, GKM_M3PERP
    CHARACTER(len=*), INTENT(IN) :: mname
    INTEGER,          INTENT(IN) :: ia
    COMPLEX(xp),      INTENT(IN) :: b(:,:,:,:), phi(:,:,:)
    COMPLEX(xp), ALLOCATABLE, INTENT(OUT) :: out(:,:,:,:)
    REAL(xp) :: v2, m
    INTEGER  :: n2, n3, n4
    n2 = SIZE(b,2); n3 = SIZE(b,3); n4 = SIZE(b,4)
    v2 = tau(ia)/sigma(ia)**2   ! (v_th,a/c_s)^2 = T_0/m in c_s^2
    m  = sigma(ia)**2           ! m_a/m_i
    SELECT CASE (TRIM(mname))
    CASE ('M0');     ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M0,:,:,:)
    CASE ('M1');     ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M1,:,:,:)
    CASE ('M2par');  ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M2PAR,:,:,:)
    CASE ('M2perp'); ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M2PERP,:,:,:)
    CASE ('M2');     ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M2PAR,:,:,:) + b(GKM_M2PERP,:,:,:)
    CASE ('M3par');  ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M3PAR,:,:,:)
    CASE ('M3perp'); ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M3PERP,:,:,:)
    CASE ('M3');     ALLOCATE(out(1,n2,n3,n4)); out(1,:,:,:) = b(GKM_M3PAR,:,:,:) + b(GKM_M3PERP,:,:,:)
    CASE ('M0M1M2')
      ALLOCATE(out(3,n2,n3,n4))
      out(1,:,:,:) = b(GKM_M0,:,:,:); out(2,:,:,:) = b(GKM_M1,:,:,:)
      out(3,:,:,:) = b(GKM_M2PAR,:,:,:) + b(GKM_M2PERP,:,:,:)
    CASE ('M0M1M2M3')
      ALLOCATE(out(4,n2,n3,n4))
      out(1,:,:,:) = b(GKM_M0,:,:,:); out(2,:,:,:) = b(GKM_M1,:,:,:)
      out(3,:,:,:) = b(GKM_M2PAR,:,:,:) + b(GKM_M2PERP,:,:,:)
      out(4,:,:,:) = b(GKM_M3PAR,:,:,:) + b(GKM_M3PERP,:,:,:)
    CASE ('M0M1M2parM2perp')
      ALLOCATE(out(4,n2,n3,n4)); out = b(1:4,:,:,:)
    CASE ('M0M1M2parM2perpM3parM3perp')
      ALLOCATE(out(6,n2,n3,n4)); out = b(1:6,:,:,:)
    CASE ('MaxwellianMoments')
      ALLOCATE(out(3,n2,n3,n4))
      out(1,:,:,:) = b(GKM_M0,:,:,:); out(2,:,:,:) = b(GKM_M1,:,:,:)
      out(3,:,:,:) = (b(GKM_M2PAR,:,:,:) + b(GKM_M2PERP,:,:,:))/3._xp - v2*b(GKM_M0,:,:,:)
    CASE ('BiMaxwellianMoments')
      ALLOCATE(out(4,n2,n3,n4))
      out(1,:,:,:) = b(GKM_M0,:,:,:); out(2,:,:,:) = b(GKM_M1,:,:,:)
      out(3,:,:,:) = b(GKM_M2PAR,:,:,:) - v2*b(GKM_M0,:,:,:)
      out(4,:,:,:) = 0.5_xp*b(GKM_M2PERP,:,:,:) - v2*b(GKM_M0,:,:,:)
    CASE ('HamiltonianMoments')
      ALLOCATE(out(3,n2,n3,n4))
      out(1,:,:,:) = b(GKM_M0,:,:,:); out(2,:,:,:) = m*b(GKM_M1,:,:,:)
      out(3,:,:,:) = 0.5_xp*m*(b(GKM_M2PAR,:,:,:) + b(GKM_M2PERP,:,:,:)) + q(ia)*phi
    CASE DEFAULT
      ERROR STOP '>> ERROR << diagnostics: unknown gk moment'
    END SELECT
  END SUBROUTINE build_moment

  !> Grid and metric data (the gathers are collective, the writes on the
  !! ranks where out_header_writer() is true).
  SUBROUTINE write_static
    USE grid,     ONLY: parray_full,jarray_full, kparray, kyarray_full,kxarray_full,zarray_full, &
                        ngz_o2, total_nz, local_nz, ieven, local_Nky, local_Nkx, total_nky, total_nkx
    USE geometry, ONLY: gxx, gxy, gxz, gyy, gyz, gzz, &
                        hatR, hatZ, hatB, dBdx, dBdy, dBdz, Jacobian, gradz_coeff,&
                        dlnBdz, zeta_arr, theta_arr
    USE futils,   ONLY: creatg, putarr
    USE parallel, ONLY: gather_z, gather_xyz_real
    USE output,   ONLY: out_header_writer, fidres
    IMPLICIT NONE
    REAL(xp), DIMENSION(total_nz) :: Az_full ! full z array for metric output
    REAL(xp), DIMENSION(total_nky,total_nkx,total_nz) :: kp_full
    LOGICAL :: hw
    hw = out_header_writer()
    ! Grid info
    IF (hw) THEN
      CALL creatg(fidres, "/data/grid", "Grid data")
      CALL putarr(fidres, "/data/grid/coordkx",   kxarray_full,  "kx*rho_s0", ionode=0)
      CALL putarr(fidres, "/data/grid/coordky",   kyarray_full,  "ky*rho_s0", ionode=0)
      CALL putarr(fidres, "/data/grid/coordz",    zarray_full,   "z/R", ionode=0)
      CALL putarr(fidres, "/data/grid/coordp" ,   parray_full,   "p", ionode=0)
      CALL putarr(fidres, "/data/grid/coordj" ,   jarray_full,   "j", ionode=0)
    ENDIF
    CALL gather_xyz_real(kparray(1:local_Nky,1:local_Nkx,1:local_nz,ieven),kp_full,local_nky,total_nky,total_nkx,local_nz,total_nz)
    IF (hw) CALL putarr(fidres, "/data/grid/coordkp" ,      kp_full,   "kp", ionode=0)
    ! Metric info
    IF (hw) CALL   creatg(fidres, "/data/metric", "Metric data")
    CALL metric("gxx", gxx)
    CALL metric("gxy", gxy)
    CALL metric("gxz", gxz)
    CALL metric("gyy", gyy)
    CALL metric("gyz", gyz)
    CALL metric("gzz", gzz)
    CALL metric("hatR", hatR)
    CALL metric("hatZ", hatZ)
    CALL metric("hatB", hatB)
    CALL metric("dBdx", dBdx)
    CALL metric("dBdy", dBdy)
    CALL metric("dBdz", dBdz)
    CALL metric("Jacobian", Jacobian)
    CALL metric("gradz_coeff", gradz_coeff)
    CALL metric("dlnBdz", dlnBdz)
    CALL metric("zeta", zeta_arr)
    CALL metric("theta", theta_arr)
  CONTAINS
    SUBROUTINE metric(nm, arr)
      CHARACTER(len=*), INTENT(IN) :: nm
      REAL(xp),         INTENT(IN) :: arr(:,:)
      CALL gather_z(arr((1+ngz_o2):(local_nz+ngz_o2),ieven),Az_full,local_nz,total_nz)
      IF (hw) CALL putarr(fidres, "/data/metric/"//nm, Az_full, nm, ionode =0)
    END SUBROUTINE metric
  END SUBROUTINE write_static

  !> Split output: <sim>-geometry.h5, the metric and the map of the flux tube
  !! to (R, Z, toroidal angle) used to draw it on the torus (e.g. with
  !! postgkyl's map_to_torus_* through pgyac torus, python/postgyac):
  !!   R(x,y,z)   = R(z)   + x rho_star dRdx(z)     (e_x = d(R,Z)/dx at fixed y,z)
  !!   Z(x,y,z)   = Z(z)   + x rho_star dZdx(z)
  !!   phi(x,y,z) = phi(z) + x rho_star dphidx(z) + y rho_star dphidy
  !! with x, y in rho_s and R, Z in L_ref (the unit of hatR). phi(z) = q0 z
  !! and dphidx = dq/dx z (z is the straight field line angle), dphidy =
  !! -1/C_y (y = C_y (q z - phi)). Known for s-alpha and Miller only
  !! (attribute fieldline_map = 1); the gathers are collective.
  SUBROUTINE write_geometry_file
    USE grid,     ONLY: ngz_o2, total_nz, local_nz, ieven, zarray_full
    USE geometry, ONLY: gxx, gxy, gxz, gyy, gyz, gzz, hatR, hatZ, hatB, dBdx, dBdy, dBdz, &
                        Jacobian, gradz_coeff, dlnBdz, zeta_arr, theta_arr, dxdR, dxdZ, &
                        dRdx_fl, dZdx_fl, fieldline_map_ok, geom, q0, shear, eps, major_R, &
                        C_y, C_xy, Npol
    USE units,    ONLY: R_ref, B_ref, T_ref, m_ref, q_ref, r_s0
    USE parallel, ONLY: gather_z
    USE output,   ONLY: out_write_geometry
    IMPLICIT NONE
    INTEGER, PARAMETER :: NG = 23
    CHARACTER(len=16) :: names(NG)
    CHARACTER(len=96) :: descs(NG)
    REAL(xp) :: vals(total_nz, NG)
    REAL(xp) :: r0, dq_dx, cy_map, rho_star
    INTEGER  :: k
    names = (/'gxx        ','gxy        ','gxz        ','gyy        ','gyz        ', &
              'gzz        ','hatB       ','dBdx       ','dBdy       ','dBdz       ', &
              'Jacobian   ','gradz_coeff','dlnBdz     ','zeta       ','theta      ', &
              'dxdR       ','dxdZ       ','R          ','Z          ','dRdx       ', &
              'dZdx       ','phi        ','dphidx     '/)
    k = 0
    CALL put(gxx);  CALL put(gxy); CALL put(gxz); CALL put(gyy); CALL put(gyz)
    CALL put(gzz);  CALL put(hatB); CALL put(dBdx); CALL put(dBdy); CALL put(dBdz)
    CALL put(Jacobian); CALL put(gradz_coeff); CALL put(dlnBdz); CALL put(zeta_arr); CALL put(theta_arr)
    CALL put(dxdR); CALL put(dxdZ); CALL put(hatR); CALL put(hatZ); CALL put(dRdx_fl)
    CALL put(dZdx_fl)
    ! field-line angle and radial scales (lengths in L_ref, the unit of hatR)
    IF ((TRIM(geom) .EQ. 's-alpha') .OR. (TRIM(geom) .EQ. 'salpha')) THEN
      r0     = eps            ! hatR = 1 + eps cos z
      cy_map = r0/q0          ! the code's C_y = 1 is a placeholder in s-alpha
    ELSE
      r0     = eps*major_R
      cy_map = C_y
    ENDIF
    dq_dx = shear*q0/r0
    vals(:,22) = q0*zarray_full          ! phi(z)
    vals(:,23) = dq_dx*zarray_full       ! dphi/dx at fixed (y,z)
    ! rho_s / L_ref when the reference values are given in &UNITS
    rho_star = -1._xp
    IF ((R_ref .GT. 0._xp) .AND. (B_ref .GT. 0._xp) .AND. (T_ref .GT. 0._xp) .AND. &
        (m_ref .GT. 0._xp) .AND. (q_ref .GT. 0._xp)) rho_star = r_s0/R_ref
    descs = (/ CHARACTER(len=96) :: &
      'contravariant metric g^xx', 'contravariant metric g^xy', 'contravariant metric g^xz', &
      'contravariant metric g^yy', 'contravariant metric g^yz', 'contravariant metric g^zz', &
      'normalized magnetic field strength hatB', 'dB/dx', 'dB/dy', 'dB/dz', &
      'Jacobian of the (x,y,z) coordinates', 'coefficient of the parallel derivative', &
      'd ln B/dz', 'toroidal angle zeta (vmec; z otherwise)', 'poloidal angle theta (vmec; z otherwise)', &
      'dx/dR (grad x . e_R)', 'dx/dZ (grad x . e_Z)', &
      'major radius R of the reference field line [L_ref]', 'height Z of the reference field line [L_ref]', &
      'dR/dx at fixed (y,z): R(x) = R + x rho_star dRdx', 'dZ/dx at fixed (y,z): Z(x) = Z + x rho_star dZdx', &
      'toroidal angle of the reference field line, phi = q0 z [rad]', &
      'dphi/dx at fixed (y,z): phi(x,y) = phi + x rho_star dphidx + y rho_star dphidy' /)
    CALL out_write_geometry(names, descs, vals, &
         (/'q0        ','shear     ','eps       ','L_ref     ','r0        ','dq_dx     ', &
           'C_y       ','C_xy      ','dphidy    ','rho_star  ','Npol      '/), &
         (/q0, shear, eps, major_R, r0, dq_dx, cy_map, C_xy, -1._xp/cy_map, rho_star, REAL(Npol,xp)/), &
         fieldline_map_ok)
  CONTAINS
    SUBROUTINE put(arr)
      REAL(xp), INTENT(IN) :: arr(:,:)
      REAL(xp) :: Az(total_nz)
      k = k + 1
      CALL gather_z(arr((1+ngz_o2):(local_nz+ngz_o2),ieven),Az,local_nz,total_nz)
      vals(:,k) = Az
    END SUBROUTINE put
  END SUBROUTINE write_geometry_file


  !!-------------- Auxiliary routines -----------------!!
  SUBROUTINE diagnose_0d
    USE basic
    USE prec_const
    USE processing
    USE linear_growth, ONLY: LIN_GROWTH, gamma_ky, omega_ky, lin_lnscale
    USE adaptive_dt,   ONLY: use_adaptive_dt, dt_est, omega_nl
    USE model,         ONLY: PARNL
    USE nonlinear,     ONLY: compute_parnl_budget, parnl_W, parnl_dWdt
    USE output,        ONLY: out_point, out_push, out_io_seconds
    IMPLICIT NONE
    REAL(xp) :: prof(15)
    INTEGER  :: np, ia
    CALL out_point
    ! Time measurement data
    prof(1:14) = (/chrono_mrhs%ttot, chrono_advf%ttot, chrono_clos%ttot, chrono_ghst%ttot, &
                   chrono_coll%ttot, chrono_pois%ttot, chrono_sapj%ttot, chrono_chck%ttot, &
                   chrono_diag%ttot, chrono_grad%ttot, chrono_napj%ttot, chrono_ExBs%ttot, &
                   chrono_step%ttot, REAL(out_io_seconds(),xp)/)
    np = 14
#ifdef TEST_SVD
    np = np + 1; prof(np) = chrono_CLA%ttot
#endif
    CALL out_push(id_prof, prof(1:np))
    ! Transport
    CALL compute_radial_transport
    CALL compute_radial_heatflux
    DO ia = 1, SIZE(id_gflux)
      CALL out_push(id_gflux(ia), gflux_x(ia:ia))
      CALL out_push(id_pflux(ia), pflux_x(ia:ia))
      CALL out_push(id_hflux(ia), hflux_x(ia:ia))
    ENDDO
    ! Budget of the parallel nonlinearity in sum |N|^2 of each species (one
    ! more evaluation of the term per sample)
    IF (TRIM(PARNL) .NE. 'none') THEN
      CALL compute_parnl_budget
      DO ia = 1, SIZE(id_parnlW)
        CALL out_push(id_parnlW(ia),  parnl_W(ia:ia))
        CALL out_push(id_parnldW(ia), parnl_dWdt(ia:ia))
      ENDDO
    ENDIF
    ! Adaptive time step data (dt is the one that produced this state, the
    ! limit and CFL frequency those of the state the step started from)
    IF (use_adaptive_dt) THEN
      CALL out_push(id_dt,    (/dt/))
      CALL out_push(id_dtest, (/dt_est/))
      CALL out_push(id_omnl,  (/omega_nl/))
    ENDIF
    ! Linear eigenvalue data (measured in diagnose, just above this call)
    IF (LIN_GROWTH) THEN
      CALL out_push(id_lgam, gamma_ky)
      CALL out_push(id_lom,  omega_ky)
      CALL out_push(id_llns, (/lin_lnscale/))
    ENDIF
  END SUBROUTINE diagnose_0d

  SUBROUTINE diagnose_2d
    CALL write_field_frame(2)
  END SUBROUTINE diagnose_2d

  SUBROUTINE diagnose_3d
    CALL write_field_frame(3)
  END SUBROUTINE diagnose_3d

  !> A 2d (outboard midplane, z = z(iz_obmp)) or 3d frame: the fields, and
  !! per species its gk moments (diag_moments of &SPECIES) and |N^pj|^2
  !! spectrum. The gathers are collective; the files are written on rank 0.
  SUBROUTINE write_field_frame(kind)
    USE fields, ONLY: phi, psi, dBpar
    USE array,  ONLY: Napjz, gk_moms
    USE grid,   ONLY: total_na, total_np, total_nj, total_nky, total_nkx, total_nz, &
                      local_nz, ngz_o2, iz_obmp
    USE species,    ONLY: diag_moments, num_diag_moments
    USE processing, ONLY: compute_gk_moments, compute_Napjz_spectrum, GKM_N
    USE model,      ONLY: EM, BPAR
    USE output,     ONLY: out_frame_begin, out_frame_end, out_put_frame
    INTEGER, INTENT(IN) :: kind
    COMPLEX(xp), ALLOCATABLE :: phi_f(:,:,:), f3(:,:,:), b(:,:,:,:), fpj(:,:,:,:), mom(:,:,:,:)
    INTEGER :: ia, k
    ALLOCATE(phi_f(total_nky,total_nkx,total_nz), f3(total_nky,total_nkx,total_nz))
    ALLOCATE(b(GKM_N,total_nky,total_nkx,total_nz), fpj(total_na,total_np,total_nj,total_nz))
    CALL out_frame_begin(kind)
    ! fields: phi (field), psi (apar), dBpar (dbpar)
    CALL gather_kykxz(phi(:,:,(1+ngz_o2):(local_nz+ngz_o2)), phi_f)
    CALL put_field(f2_phi, f3_phi, phi_f)
    IF (EM) THEN
      CALL gather_kykxz(psi(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL put_field(f2_psi, f3_psi, f3)
    ENDIF
    IF (BPAR) THEN
      CALL gather_kykxz(dBpar(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL put_field(f2_dbpar, f3_dbpar, f3)
    ENDIF
    ! per species: gk moments and the <<Napj>x>y spectrum
    CALL compute_gk_moments
    CALL compute_Napjz_spectrum
    CALL gather_apjz(Napjz, fpj)
    DO ia = 1, total_na
      DO k = 1, GKM_N
        CALL gather_kykxz(gk_moms(ia,k,:,:,:), f3)
        b(k,:,:,:) = f3
      ENDDO
      DO k = 1, num_diag_moments(ia)
        IF (f3_mom(k,ia) .EQ. 0) CYCLE   ! not written (odd p only, see register_streams)
        CALL build_moment(diag_moments(k,ia), ia, b, phi_f, mom)
        IF (kind .EQ. 2) THEN
          CALL out_put_frame(f2_mom(k,ia), mom(:,:,:,iz_obmp))
        ELSE
          CALL out_put_frame(f3_mom(k,ia), mom)
        ENDIF
        DEALLOCATE(mom)
      ENDDO
      IF (kind .EQ. 2) THEN
        CALL out_put_frame(f2_napj(ia), fpj(ia:ia,:,:,iz_obmp))
      ELSE
        CALL out_put_frame(f3_napjz(ia), fpj(ia:ia,:,:,:))
      ENDIF
    ENDDO
    CALL out_frame_end(kind)
    DEALLOCATE(phi_f, f3, b, fpj)
  CONTAINS
    SUBROUTINE put_field(id2, id3, f)
      INTEGER,     INTENT(IN) :: id2, id3
      COMPLEX(xp), INTENT(IN) :: f(:,:,:)
      IF (kind .EQ. 2) THEN
        CALL out_put_frame(id2, f(:,:,iz_obmp))
      ELSE
        CALL out_put_frame(id3, f)
      ENDIF
    END SUBROUTINE put_field
  END SUBROUTINE write_field_frame

  SUBROUTINE diagnose_5d
    USE basic,  ONLY: cstep
    USE fields, ONLY: moments
    USE grid,   ONLY:total_np, total_nj, total_nky, total_nkx, total_nz, &
                     local_np, local_nj, local_nky, local_nkx, local_nz, &
                     ngp, ngj, ngz_o2, total_na
    USE parallel, ONLY: gather_pjxyz, num_procs
    USE output,   ONLY: out_frame_begin, out_frame_end, out_put_moments
    USE prec_const, ONLY: xp
    IMPLICIT NONE
    CALL out_frame_begin(5)
    CALL write_field5d(moments)
    last_5d_cstep = cstep
    CALL out_frame_end(5)
  CONTAINS
    SUBROUTINE write_field5d(field)
      COMPLEX(xp), DIMENSION(:,:,:,:,:,:,:), INTENT(IN) :: field
      COMPLEX(xp), DIMENSION(total_na,local_np,local_nj,local_nky,local_nkx,local_nz) :: field_sub
      COMPLEX(xp), DIMENSION(total_na,total_np,total_nj,total_nky,total_nkx,total_nz) :: field_full
      field_sub  = field(1:total_na,(1+ngp/2):(local_np+ngp/2),(1+ngj/2):(local_nj+ngj/2),&
                            1:local_nky,1:local_nkx,(1+ngz_o2):(local_nz+ngz_o2),1)
      IF (num_procs .EQ. 1) THEN
        CALL put(field_sub)
      ELSE
        field_full = 0;
        CALL gather_pjxyz(field_sub,field_full,total_na,local_np,total_np,total_nj,local_nky,total_nky,total_nkx,local_nz,total_nz)
        CALL put(field_full)
      ENDIF
    END SUBROUTINE write_field5d
    !> The checkpoint, with the state of the adaptive step controller
    SUBROUTINE put(full)
      USE adaptive_dt, ONLY: use_adaptive_dt, dt_min, n_failures
      COMPLEX(xp), INTENT(IN) :: full(:,:,:,:,:,:)
      IF (use_adaptive_dt) THEN
        CALL out_put_moments(full, input_fname, dt_min, n_failures)
      ELSE
        CALL out_put_moments(full, input_fname)
      ENDIF
    END SUBROUTINE put
  END SUBROUTINE diagnose_5d

  !---------------------------------------------------------- gather helpers
  ! Collective: every rank calls them; the full array is valid on rank 0.
  SUBROUTINE gather_kykxz(field, full)
    USE parallel, ONLY: gather_xyz, num_procs
    USE grid,     ONLY: local_nky, total_nky, total_nkx, local_nz, total_nz
    COMPLEX(xp), INTENT(IN)  :: field(:,:,:)
    COMPLEX(xp), INTENT(OUT) :: full(:,:,:)
    full = 0._xp
    IF (num_procs .EQ. 1) THEN ! no data distribution
      full = field
    ELSE
      CALL gather_xyz(field,full,local_nky,total_nky,total_nkx,local_nz,total_nz)
    ENDIF
  END SUBROUTINE gather_kykxz

  SUBROUTINE gather_akykxz(field, full)
    USE parallel, ONLY: gather_xyz, num_procs
    USE grid,     ONLY: total_na, local_nky, total_nky, total_nkx, local_nz, total_nz
    COMPLEX(xp), INTENT(IN)  :: field(:,:,:,:)
    COMPLEX(xp), INTENT(OUT) :: full(:,:,:,:)
    COMPLEX(xp), DIMENSION(local_nky,total_nkx,local_nz) :: buff_local
    COMPLEX(xp), DIMENSION(total_nky,total_nkx,total_nz) :: buff_full
    INTEGER :: ia
    full = 0._xp
    IF (num_procs .EQ. 1) THEN ! no data distribution
      full = field
    ELSE
      DO ia = 1,total_Na
        buff_local = field(ia,:,:,:)
        CALL gather_xyz(buff_local,buff_full,local_nky,total_nky,total_nkx,local_nz,total_nz)
        full(ia,:,:,:) = buff_full
      ENDDO
    ENDIF
  END SUBROUTINE gather_akykxz

  SUBROUTINE gather_apjz(field, full)
    USE parallel, ONLY: gather_pjz, num_procs
    USE grid,     ONLY: total_na, local_np, total_np, total_nj, local_nz, total_nz
    COMPLEX(xp), INTENT(IN)  :: field(:,:,:,:)
    COMPLEX(xp), INTENT(OUT) :: full(:,:,:,:)
    full = 0._xp
    IF (num_procs .EQ. 1) THEN ! no data distribution
      full = field
    ELSE
      CALL gather_pjz(field,full,total_na,local_np,total_np,total_nj,local_nz,total_nz)
    ENDIF
  END SUBROUTINE gather_apjz

  SUBROUTINE spit_snapshot_check
    USE fields, ONLY: phi
    USE grid, ONLY: total_nkx,total_nky,total_nz,&
                    local_nky,local_nz, ngz_o2
    USE parallel, ONLY: gather_xyz, my_id
    USE basic
    USE prec_const, ONLY: xp
    IMPLICIT NONE
    LOGICAL :: file_exist
    INTEGER :: ikx, iky, iz
    CHARACTER(len=*), PARAMETER :: check_filename = 'check_phi.out'
    COMPLEX(xp), DIMENSION(total_nky,total_nkx,total_nz) :: field_to_check
    !! Spit a snapshot of PHI if requested (triggered by creating a file named "check_phi")
    INQUIRE(file='check_phi', exist=file_exist)
    IF( file_exist ) THEN
       IF(my_id.EQ. 0) WRITE(*,*) 'Check file found -> gather phi..'
       CALL gather_xyz(phi(:,:,(1+ngz_o2):(local_nz+ngz_o2)), field_to_check,local_nky,total_nky,total_nkx,local_nz,total_nz)
       IF(my_id.EQ. 0) THEN
         OPEN(lu_chk, file=check_filename, form='formatted', status='replace')
         WRITE(*,*) 'Check file found -> output phi ..'
         WRITE(lu_chk,*) total_nky, total_nkx, total_nz
         DO iky = 1,total_nky; DO ikx = 1, total_nkx; DO iz = 1,total_nz
           WRITE(lu_chk,*) real(field_to_check(iky,ikx,iz)), ',' , imag(field_to_check(iky,ikx,iz))
         ENDDO; ENDDO; ENDDO
         CLOSE(lu_chk)
         WRITE(*,*) 'Check file found -> done.'
         ! delete the check_phi flagfile
         OPEN(lu_chk, file='check_phi')
         CLOSE(lu_chk, status='delete')
       ENDIF
    ENDIF
  END SUBROUTINE spit_snapshot_check



  !> Whether an output of a kind ('0d', '2d', '3d', '5d') is due at the
  !! current step: the step that just ended crossed a multiple of its period
  !! (basic::output_period, from TIME_STEPPING), so that the outputs stay on
  !! the same time grid whatever dt does, across restarts too. At t = 0 all
  !! of them are due. A period <= 0 turns the output off.
  LOGICAL FUNCTION is_due(kind)
    USE basic, ONLY: time, dt, output_period
    IMPLICIT NONE
    CHARACTER(len=*), INTENT(IN) :: kind
    REAL(xp) :: per, eps
    per = output_period(kind)
    IF (per .LE. 0._xp) THEN
      is_due = .FALSE.
    ELSE
      eps    = 1.0e-6_xp*per
      is_due = FLOOR((time+eps)/per) .NE. FLOOR((time-dt+eps)/per)
    ENDIF
  END FUNCTION is_due

  SUBROUTINE diag_outputinputs(fid)
    !
    !    Write the input parameters to the output header
    !
    USE prec_const
    USE futils, ONLY: attach, creatd
    IMPLICIT NONE
    INTEGER, INTENT(in) :: fid
    CHARACTER(len=256)  :: str
    WRITE(str,'(a)') '/data/input/diagnostics'
    CALL creatd(fid, 0,(/0/),TRIM(str),'Diagnostics Parameters Input')
    CALL attach(fid, TRIM(str), "write_doubleprecision", write_doubleprecision)
    CALL attach(fid, TRIM(str), "output_dir",    TRIM(output_dir))
    CALL attach(fid, TRIM(str), "sim_name",      TRIM(sim_name))
    CALL attach(fid, TRIM(str), "flush_every",   flush_every)
    CALL attach(fid, TRIM(str), "flush_seconds", flush_seconds)
  END SUBROUTINE diag_outputinputs


END MODULE diagnostics
