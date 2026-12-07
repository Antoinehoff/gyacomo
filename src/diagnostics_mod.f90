MODULE diagnostics
  !   Module for diagnostic parameters
  !
  !   What is output and when. The quantities are computed and gathered here,
  !   then handed to the output module (output_mod.f90), which decides where
  !   they go (output_style = 'split' or 'single'). Nothing in this module
  !   opens or writes a file.

  USE prec_const
  IMPLICIT NONE
  PRIVATE

  LOGICAL, PUBLIC, PROTECTED :: write_doubleprecision = .TRUE.
  LOGICAL, PUBLIC, PROTECTED :: write_gamma = .TRUE.  ! output particle transport and heat flux
  LOGICAL, PUBLIC, PROTECTED :: write_hf    = .TRUE.   ! output particle transport and heat flux
  LOGICAL, PUBLIC, PROTECTED :: write_phi   = .TRUE.
  LOGICAL, PUBLIC, PROTECTED :: write_Na00  = .TRUE.
  LOGICAL, PUBLIC, PROTECTED :: write_Napj  = .TRUE.
  LOGICAL, PUBLIC, PROTECTED :: write_Sapj  = .TRUE.
  LOGICAL, PUBLIC, PROTECTED :: write_dens  = .TRUE.
  LOGICAL, PUBLIC, PROTECTED :: write_fvel  = .TRUE.
  LOGICAL, PUBLIC, PROTECTED :: write_temp  = .TRUE.

  ! save data every n step (<= 0 disables the corresponding output)
  INTEGER, PUBLIC, PROTECTED :: nsave_0d = 0, nsave_1d = 0, nsave_2d = 0, nsave_3d = 0, nsave_5d = 0
  ! save data every dt time unit (<= 0 disables the corresponding output).
  ! These must have the same kind as dt, otherwise the CEILING below rounds up
  ! on values such as dtsave/dt = 0.1/0.01 that are not exact in binary32.
  REAL(xp), PUBLIC, PROTECTED :: dtsave_0d = -1._xp, dtsave_1d = -1._xp, dtsave_2d = -1._xp, &
                                 dtsave_3d = -1._xp, dtsave_5d = -1._xp
  ! Change diagnostic mode (full/txtonly)
  CHARACTER(len=256), PUBLIC, PROTECTED :: diag_mode = "full"
  ! Output style and its settings (see output_mod.f90)
  CHARACTER(len=16),  PUBLIC, PROTECTED :: output_style  = 'split'   ! 'split' or 'single'
  CHARACTER(len=256), PUBLIC, PROTECTED :: output_dir    = 'outputs' ! folder of the split files
  CHARACTER(len=64),  PUBLIC, PROTECTED :: sim_name      = 'gyacomo' ! prefix of the split files
  INTEGER,            PUBLIC, PROTECTED :: flush_every   = 100       ! 0d samples between series flushes
  REAL(xp),           PUBLIC, PROTECTED :: flush_seconds = 60._xp    ! wall-clock seconds between flushes
  ! Text file of the txtonly mode
  CHARACTER(len=256), PUBLIC :: ttrfile0 = "time_traces"        ! Head of time traces (gamma_x,Q_x)
  CHARACTER(len=256), PUBLIC :: input_fname

  ! stream ids of the output module
  INTEGER :: id_prof = 0, id_gflux = 0, id_pflux = 0, id_hflux = 0, id_parnlW = 0, id_parnldW = 0
  INTEGER :: id_dt = 0, id_dtest = 0, id_omnl = 0, id_lgam = 0, id_lom = 0, id_llns = 0
  INTEGER :: f2_phi, f2_psi, f2_dbpar, f2_na00, f2_napj, f2_dens, f2_upar, f2_temp
  INTEGER :: f3_phi, f3_psi, f3_dbpar, f3_na00, f3_napjz, f3_dens, f3_upar, f3_uper, &
             f3_tpar, f3_tper, f3_temp
  INTEGER :: f5_mom
  INTEGER :: last_5d_cstep = -1  ! cstep of the last 5d frame (no duplicate at the end)

  PUBLIC :: diag_readinputs, diag_outputinputs, diagnose, spit_snapshot_check

CONTAINS

  SUBROUTINE diag_readinputs
    !    Read the input parameters

    USE basic,  ONLY : lu_in, dt
    USE output, ONLY : out_configure
    USE prec_const
    IMPLICIT NONE

    NAMELIST /DIAGNOSTICS/ dtsave_0d, dtsave_1d, dtsave_2d, dtsave_3d, dtsave_5d
    NAMELIST /DIAGNOSTICS/ write_doubleprecision, write_gamma, write_hf, write_phi
    NAMELIST /DIAGNOSTICS/ write_Na00, write_Napj, write_Sapj
    NAMELIST /DIAGNOSTICS/ write_dens, write_fvel, write_temp
    NAMELIST /DIAGNOSTICS/ diag_mode
    NAMELIST /DIAGNOSTICS/ output_style, output_dir, sim_name, flush_every, flush_seconds

    READ(lu_in,diagnostics)

    ! set nsave variables from dtsave ones (time unit to steps)
    nsave_0d = CEILING(dtsave_0d/dt)
    nsave_1d = CEILING(dtsave_1d/dt)
    nsave_2d = CEILING(dtsave_2d/dt)
    nsave_3d = CEILING(dtsave_3d/dt)
    nsave_5d = CEILING(dtsave_5d/dt)

    CALL out_configure(output_style, output_dir, sim_name, flush_every, flush_seconds, &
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
    USE basic,           ONLY: lu_in, chrono_runt, cstep, time, dt, display_h_min_s
    USE processing,      ONLY: pflux_x, hflux_x
    USE parallel,        ONLY: my_id
    USE units,           ONLY: WRITE_MW, pow_ref
    USE linear_growth,   ONLY: LIN_GROWTH, lin_measure, lin_print
    USE adaptive_dt,     ONLY: use_adaptive_dt
    USE output,          ONLY: out_skip_initial
    IMPLICIT NONE
    INTEGER, INTENT(in) :: kstep
    LOGICAL :: sample_0d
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
    ! Is a 0d sample taken now (not at kstep 0 of a split restart, whose
    ! sample the run that wrote the checkpoint took already)
    sample_0d = (kstep .GE. 0) .AND. (nsave_0d .GT. 0)
    IF (sample_0d) sample_0d = is_due(nsave_0d, dtsave_0d)
    !! Linear eigenvalue measurement
    !  Collective, so it sits outside the rank 0 terminal block below, and ahead
    !  of the writing calls so that the values they store are the current ones.
    !  The 0d period is what sets the interval between two measurements.
    IF (LIN_GROWTH .AND. sample_0d) CALL lin_measure
    !! Specific diagnostic calls
    SELECT CASE(diag_mode)
    CASE('full')
      CALL diagnose_full(kstep)
    CASE('txtonly')
      CALL diagnose_txtonly(kstep)
    END SELECT
    IF ((kstep .EQ. 0) .AND. out_skip_initial()) sample_0d = .FALSE.

    ! Terminal info
    IF (sample_0d .AND. (my_id .EQ. 0)) THEN
      IF (WRITE_MW) THEN ! Display MW
        if(SIZE(pflux_x) .GT. 1) THEN
          WRITE(*,"(A,F8.2,A8,G10.3,A14,G10.3,A7)")&
          '|t = ', time,'| Qxi = ',hflux_x(1)*pow_ref,' [MW] | Qxe = ',hflux_x(2)*pow_Ref,' [MW] |'
        else
          WRITE(*,"(A,F8.2,A8,G10.3,A8,G10.3,A)")&
          '|t = ', time,'| Qxi = ',hflux_x(1)*pow_ref,' [MW]|'
        endif
      ELSE ! Display normalized code values
          if(SIZE(pflux_x) .GT. 1) THEN
            WRITE(*,"(A,F8.2,A8,G10.3,A8,G10.3,A8,G10.3,A8,G10.3,A)",advance='no')&
            '|t = ', time,'| Pxi = ',pflux_x(1),'| Qxi = ',hflux_x(1),'| Pxe = ',pflux_x(2),'| Qxe = ',hflux_x(2),'|'
          else
            WRITE(*,"(A,F8.2,A8,G10.3,A8,G10.3,A)",advance='no')&
            '|t = ', time,'| Pxi = ',pflux_x(1),'| Qxi = ',hflux_x(1),'|'
          endif
          IF (use_adaptive_dt) WRITE(*,"(A7,ES9.2,A)",advance='no') ' dt = ', dt, '|'
          WRITE(*,'(A)') ''
      ENDIF
      IF (LIN_GROWTH) CALL lin_print
    ENDIF

  END SUBROUTINE diagnose

  SUBROUTINE diagnose_full(kstep)
    USE basic,           ONLY: speak,chrono_runt,cstep,crashed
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
      ! a split restart continues the timeline of the checkpoint: the samples
      ! and frames of the restart time are already in it
      IF ((kstep .EQ. 0) .AND. out_skip_initial()) RETURN
      !                       2.1   0d history arrays
      IF (nsave_0d .GT. 0) THEN
        IF ( is_due(nsave_0d, dtsave_0d) ) THEN
          CALL diagnose_0d
        END IF
      END IF
      !                       2.2   2d profiles
      IF (nsave_2d .GT. 0) THEN
        IF (is_due(nsave_2d, dtsave_2d)) THEN
          CALL diagnose_2d
        ENDIF
      ENDIF
      !                       2.3   3d profiles
      IF (nsave_3d .GT. 0) THEN
        IF (is_due(nsave_3d, dtsave_3d)) THEN
          CALL diagnose_3d
          ! Looks at the folder if the file check_phi exists and spits a snapshot
          ! of the current electrostatic potential in a basic text file
          CALL spit_snapshot_check
        ENDIF
      ENDIF
      !                       2.4   5d profiles
      IF (nsave_5d .GT. 0) THEN
        IF (is_due(nsave_5d, dtsave_5d)) THEN
          CALL diagnose_5d
        END IF
      END IF
    !_____________________________________________________________________________
    !                   3.   Final diagnostics
    ELSEIF (kstep .EQ. -1) THEN
      ! make a checkpoint at last timestep if not crashed (and not just made)
      IF(.NOT. crashed) THEN
        IF(my_id .EQ. 0) write(*,*) 'Saving last state'
        IF ((nsave_5d .GT. 0) .AND. (cstep .NE. last_5d_cstep)) CALL diagnose_5d
      ENDIF
      ! final attributes of the header ('single': of the outputs file) and close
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
    CALL speak('output opened ('//TRIM(output_style)//')',2)
  END SUBROUTINE open_output

  !> Declare every output stream of the code to the output module.
  SUBROUTINE register_streams
    USE grid,          ONLY: total_na, total_nky, kyarray_full
    USE species,       ONLY: name
    USE model,         ONLY: EM, BPAR, PARNL
    USE linear_growth, ONLY: LIN_GROWTH
    USE adaptive_dt,   ONLY: use_adaptive_dt
    USE output,        ONLY: out_is_split, out_declare_group, out_register_series, &
                             out_register_frame, LAY_SCALAR, LAY_FLAT, LAY_MATRIX, &
                             LAY_PERCOMP, SH_FIELD, SH_SPEC_KYKX, SH_SPEC_PJ
    IMPLICIT NONE
    CHARACTER(len=64), ALLOCATABLE :: spec(:), kyc(:)
    CHARACTER(len=64) :: one(1) = (/'value'/)
    CHARACTER(len=64) :: prof(15), pdesc(15)
    LOGICAL :: on0
    INTEGER :: ia, iky, np
    ALLOCATE(spec(total_na), kyc(total_nky))
    DO ia = 1, total_na
      spec(ia) = name(ia)
    ENDDO
    DO iky = 1, total_nky
      WRITE(kyc(iky),'(A,G0.6)') 'ky=', kyarray_full(iky)
    ENDDO
    !------------------------------------------------------------- profiler
    np = 13
    prof(1:13) = (/'Tc_rhs       ','Tc_adv_field ','Tc_clos      ','Tc_ghost     ', &
                   'Tc_coll      ','Tc_poisson   ','Tc_Sapj      ','Tc_checkfield', &
                   'Tc_diag      ','Tc_grad      ','Tc_nadiab    ','Tc_ExBshear  ', &
                   'Tc_step      '/)
    pdesc(1:13) = (/'cumulative rhs computation time            ', 'cumulative adv. fields computation time    ', &
                    'cumulative closure computation time        ', 'cumulative communication time              ', &
                    'cumulative collision computation time      ', 'cumulative poisson computation time        ', &
                    'cumulative Sapj computation time           ', 'cumulative checkfield computation time     ', &
                    'cumulative diagnostic time                 ', 'cumulative grad computation time           ', &
                    'cumulative nadiab moments computation time ', 'cumulative ExB shear time                  ', &
                    'cumulative total step computation time     '/)
#ifdef TEST_SVD
    np = np + 1; prof(np) = 'Tc_CLA'; pdesc(np) = 'cumulative total CLA computation time'
#endif
    IF (out_is_split()) THEN
      np = np + 1; prof(np) = 'Tc_io'; pdesc(np) = 'wall time spent writing the split files (rank 0)'
    ENDIF
    CALL out_declare_group('profiler')
    id_prof = out_register_series('profiler', 'cumulative computation times [s]', prof(1:np), &
                                  LAY_PERCOMP, 'profiler', .TRUE., comp_desc=pdesc(1:np))
    !------------------------------------------------------------------- 0d
    on0 = (nsave_0d .GT. 0)
    IF (on0) CALL out_declare_group('var0d')
    id_gflux   = out_register_series('gflux_x', 'Radial gyro transport', spec, LAY_FLAT, 'var0d', on0 .AND. write_gamma)
    id_pflux   = out_register_series('pflux_x', 'Radial part transport', spec, LAY_FLAT, 'var0d', on0 .AND. write_gamma)
    id_hflux   = out_register_series('hflux_x', 'Radial part heat flux', spec, LAY_FLAT, 'var0d', on0 .AND. write_hf)
    id_parnlW  = out_register_series('parnl_W', 'sum |N|^2 per species (z average, all p, j, kx, ky)', &
                                     spec, LAY_FLAT, 'var0d', on0 .AND. (TRIM(PARNL) .NE. 'none'))
    id_parnldW = out_register_series('parnl_dWdt', 'd/dt of sum |N|^2 per species by the parallel nonlinearity', &
                                     spec, LAY_FLAT, 'var0d', on0 .AND. (TRIM(PARNL) .NE. 'none'))
    id_dt      = out_register_series('dt', 'Time step that produced the state', &
                                     one, LAY_SCALAR, 'var0d', on0 .AND. use_adaptive_dt)
    id_dtest   = out_register_series('dt_est', 'Stability limit of the state the step started from (cfl_frac=1)', &
                                     one, LAY_SCALAR, 'var0d', on0 .AND. use_adaptive_dt)
    id_omnl    = out_register_series('omega_nl', 'ExB CFL frequency of the state the step started from', &
                                     one, LAY_SCALAR, 'var0d', on0 .AND. use_adaptive_dt)
    id_lgam    = out_register_series('lin_gamma', 'Growth rate per ky', kyc, LAY_MATRIX, 'var0d', on0 .AND. LIN_GROWTH)
    id_lom     = out_register_series('lin_omega', 'Frequency per ky',   kyc, LAY_MATRIX, 'var0d', on0 .AND. LIN_GROWTH)
    ! The fields written out are renormalised; multiplying them by
    ! EXP(lin_lnscale) recovers the amplitude the run would have had.
    id_llns    = out_register_series('lin_lnscale', 'Cumulative log rescaling', &
                                     one, LAY_SCALAR, 'var0d', on0 .AND. LIN_GROWTH)
    !------------------------------------------------------------------- 2d
    IF (nsave_2d .GT. 0) CALL out_declare_group('var2d')
    on0 = (nsave_2d .GT. 0)
    f2_phi   = out_register_frame('phi_obmp',   'phi out board midplane', 2, SH_FIELD, on0 .AND. write_phi, &
                                  split_name='obmp_phi')
    f2_psi   = out_register_frame('psi_obmp',   'psi out board midplane', 2, SH_FIELD, on0 .AND. write_phi .AND. EM, &
                                  split_name='obmp_psi')
    f2_dbpar = out_register_frame('dBpar_obmp', 'delta B_par out board midplane', 2, SH_FIELD, &
                                  on0 .AND. write_phi .AND. BPAR, &
                                  split_name='obmp_dBpar')
    f2_na00  = out_register_frame('Na00_obmp',  'gyrocenter density out board midplane', 2, SH_SPEC_KYKX, &
                                  on0 .AND. write_Na00, &
                                  split_name='obmp_Na00')
    f2_napj  = out_register_frame('Napj_obmp',  'p,j moment spectrum out board midplane', 2, SH_SPEC_PJ, &
                                  on0 .AND. write_Na00, time_attr=.TRUE., &
                                  split_name='obmp_Napj')
    f2_dens  = out_register_frame('dens_obmp',  'density out board midplane', 2, SH_SPEC_KYKX, on0 .AND. write_dens, &
                                  split_name='obmp_dens')
    f2_upar  = out_register_frame('upar_obmp',  'parallel velocity out board midplane', 2, SH_SPEC_KYKX, &
                                  on0 .AND. write_fvel, &
                                  split_name='obmp_upar')
    f2_temp  = out_register_frame('temp_obmp',  'temperature out board midplane', 2, SH_SPEC_KYKX, on0 .AND. write_temp, &
                                  split_name='obmp_temp')
    !------------------------------------------------------------------- 3d
    IF (nsave_3d .GT. 0) CALL out_declare_group('var3d')
    on0 = (nsave_3d .GT. 0)
    f3_phi   = out_register_frame('phi',   'phi', 3, SH_FIELD, on0 .AND. write_phi)
    f3_psi   = out_register_frame('psi',   'psi', 3, SH_FIELD, on0 .AND. write_phi .AND. EM)
    f3_dbpar = out_register_frame('dBpar', 'delta B_par (local B normalisation)', 3, SH_FIELD, &
                                  on0 .AND. write_phi .AND. BPAR)
    f3_na00  = out_register_frame('Na00',  'gyrocenter density ', 3, SH_SPEC_KYKX, on0 .AND. write_Na00)
    f3_napjz = out_register_frame('Napjz', 'pj(z) moment spectrum ', 3, SH_SPEC_PJ, on0 .AND. write_Na00, &
                                  time_attr=.TRUE.)
    f3_dens  = out_register_frame('dens',  'density ', 3, SH_SPEC_KYKX, on0 .AND. write_dens)
    f3_upar  = out_register_frame('upar',  'parallel fluid velocity ', 3, SH_SPEC_KYKX, on0 .AND. write_fvel)
    f3_uper  = out_register_frame('uper',  'perpendicular fluid velocity ', 3, SH_SPEC_KYKX, on0 .AND. write_fvel)
    f3_tper  = out_register_frame('Tper',  'perpendicular temperature ', 3, SH_SPEC_KYKX, on0 .AND. write_temp)
    f3_tpar  = out_register_frame('Tpar',  'parallel temperature ', 3, SH_SPEC_KYKX, on0 .AND. write_temp)
    f3_temp  = out_register_frame('temp',  'tiotal temperature ', 3, SH_SPEC_KYKX, on0 .AND. write_temp)
    !------------------------------------------------------------------- 5d
    IF (nsave_5d .GT. 0) CALL out_declare_group('var5d', with_moments=write_Napj)
    f5_mom   = out_register_frame('moments', 'full moments array', 5, SH_SPEC_PJ, write_Napj)
    DEALLOCATE(spec, kyc)
  END SUBROUTINE register_streams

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
  !! postgkyl's map_to_torus_* through scripts/python_utilities/gyacomo_torus.py):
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
    USE output,   ONLY: out_is_split, out_write_geometry
    IMPLICIT NONE
    INTEGER, PARAMETER :: NG = 23
    CHARACTER(len=16) :: names(NG)
    REAL(xp) :: vals(total_nz, NG)
    REAL(xp) :: r0, dq_dx, cy_map, rho_star
    INTEGER  :: k
    IF (.NOT. out_is_split()) RETURN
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
    CALL out_write_geometry(names, vals, &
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

  !! This routine outputs only txt file 0D data (flux and time)
  SUBROUTINE diagnose_txtonly(kstep)
    USE basic
    USE processing,      ONLY: pflux_x, hflux_x, compute_radial_transport, compute_radial_heatflux
    USE parallel,        ONLY: my_id
    USE futils,          ONLY: attach
    USE adaptive_dt,     ONLY: use_adaptive_dt, adaptive_dt_finalize_output
    USE output,          ONLY: out_close_begin, out_close_end, out_header_writer, fidres
    IMPLICIT NONE
    INTEGER, INTENT(in) :: kstep
    IF (kstep .EQ. 0) THEN
      ! open the time trace text file on a unit we own
      IF (my_id .EQ. 0) &
        OPEN(lu_ttr, file=TRIM(ttrfile0)//'.txt', form='formatted', status='replace')
      iframe5d = 0
    ENDIF
    IF (kstep .GE. 0) THEN
      ! output the transport in a txt file
      IF ( nsave_0d .GT. 0 ) THEN
       IF ( is_due(nsave_0d, dtsave_0d) ) THEN
        CALL compute_radial_transport
        CALL compute_radial_heatflux
        IF (my_id .EQ. 0) &
          WRITE(lu_ttr,*) time, pflux_x(1), hflux_x(1)
       END IF
      END IF
    !! Save the last state
    ELSEIF (kstep .EQ. -1) THEN
      IF (my_id .EQ. 0) CLOSE(lu_ttr)
      ! only the 5d output is kept from the full mode
      nsave_0d = 0; nsave_2d = 0; nsave_3d = 0; nsave_5d = 1
      CALL open_output
      CALL diagnose_5d
      CALL out_close_begin
      IF (out_header_writer()) THEN
        IF (use_adaptive_dt) CALL adaptive_dt_finalize_output(fidres)
      ENDIF
      CALL out_close_end
    ENDIF
  END SUBROUTINE diagnose_txtonly

  !!-------------- Auxiliary routines -----------------!!
  SUBROUTINE diagnose_0d
    USE basic
    USE prec_const
    USE processing
    USE linear_growth, ONLY: LIN_GROWTH, gamma_ky, omega_ky, lin_lnscale
    USE adaptive_dt,   ONLY: use_adaptive_dt, dt_est, omega_nl
    USE model,         ONLY: PARNL
    USE nonlinear,     ONLY: compute_parnl_budget, parnl_W, parnl_dWdt
    USE output,        ONLY: out_point, out_push, out_is_split, out_io_seconds
    IMPLICIT NONE
    REAL(xp) :: prof(15)
    INTEGER  :: np
    ! Time measurement data
    prof(1:13) = (/chrono_mrhs%ttot, chrono_advf%ttot, chrono_clos%ttot, chrono_ghst%ttot, &
                   chrono_coll%ttot, chrono_pois%ttot, chrono_sapj%ttot, chrono_chck%ttot, &
                   chrono_diag%ttot, chrono_grad%ttot, chrono_napj%ttot, chrono_ExBs%ttot, &
                   chrono_step%ttot/)
    np = 13
#ifdef TEST_SVD
    np = np + 1; prof(np) = chrono_CLA%ttot
#endif
    IF (out_is_split()) THEN
      np = np + 1; prof(np) = REAL(out_io_seconds(),xp)
    ENDIF
    CALL out_point('profiler')
    CALL out_push(id_prof, prof(1:np))
    ! Processing data
    CALL out_point('var0d')
    ! Ion transport data
    IF (write_gamma) THEN
      CALL compute_radial_transport
      CALL out_push(id_gflux, gflux_x)
      CALL out_push(id_pflux, pflux_x)
    ENDIF
    IF (write_hf) THEN
      CALL compute_radial_heatflux
      CALL out_push(id_hflux, hflux_x)
    ENDIF
    ! Budget of the parallel nonlinearity in sum |N|^2 of each species (one
    ! more evaluation of the term per 0d output)
    IF (TRIM(PARNL) .NE. 'none') THEN
      CALL compute_parnl_budget
      CALL out_push(id_parnlW,  parnl_W)
      CALL out_push(id_parnldW, parnl_dWdt)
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
    USE prec_const
    USE basic
    USE fields, ONLY: phi, psi, dBpar, moments
    USE array,  ONLY: Napjz,dens,upar,temp
    USE grid, ONLY: CONTAINSp0, ip0,ij0, local_na, total_na,&
         total_np, total_nj, total_nky, total_nkx, total_nz, &
         local_np, local_nky, local_nkx, local_nz, &
         ngz_o2, iz_obmp
    USE time_integration, ONLY: moment_tlevel
    USE processing, ONLY: compute_fluid_moments, compute_Napjz_spectrum
    USE model,      ONLY: EM, BPAR
    USE output,     ONLY: out_frame_begin, out_frame_end, out_put_frame
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(local_na,local_nky,local_nkx,local_nz) :: Na00_
    COMPLEX(xp), DIMENSION(total_nky,total_nkx,total_nz)          :: f3
    COMPLEX(xp), DIMENSION(total_na,total_nky,total_nkx,total_nz) :: f4
    COMPLEX(xp), DIMENSION(total_na,total_np,total_nj,total_nz)   :: fpj
    CALL out_frame_begin(2)
    ! Write current EM fields
    IF (write_phi) THEN
      CALL gather_kykxz(phi(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL out_put_frame(f2_phi, f3(:,:,iz_obmp))
    ENDIF
    IF (write_phi.AND.EM) THEN
      CALL gather_kykxz(psi(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL out_put_frame(f2_psi, f3(:,:,iz_obmp))
    ENDIF
    IF (write_phi.AND.BPAR) THEN
      CALL gather_kykxz(dBpar(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL out_put_frame(f2_dbpar, f3(:,:,iz_obmp))
    ENDIF
    IF (write_Na00) THEN
      CALL compute_Napjz_spectrum
      IF (CONTAINSp0) THEN
        ! gyrocenter density
        Na00_    = moments(:,ip0,ij0,:,:,(1+ngz_o2):(local_nz+ngz_o2),moment_tlevel)
      ELSE
        Na00_    = 0._xp
      ENDIF
      CALL gather_akykxz(Na00_, f4)
      CALL out_put_frame(f2_na00, f4(:,:,:,iz_obmp))
      ! <<Napj>x>y spectrum
      CALL gather_apjz(Napjz, fpj)
      CALL out_put_frame(f2_napj, fpj(:,:,:,iz_obmp))
    ENDIF
    !! Fuid moments
    IF (write_dens .OR. write_fvel .OR. write_temp) &
    CALL compute_fluid_moments
    IF (write_dens) THEN
      CALL gather_akykxz(dens, f4); CALL out_put_frame(f2_dens, f4(:,:,:,iz_obmp))
    ENDIF
    IF (write_fvel) THEN
      CALL gather_akykxz(upar, f4); CALL out_put_frame(f2_upar, f4(:,:,:,iz_obmp))
    ENDIF
    IF (write_temp) THEN
      CALL gather_akykxz(temp, f4); CALL out_put_frame(f2_temp, f4(:,:,:,iz_obmp))
    ENDIF
    CALL out_frame_end(2)
  END SUBROUTINE diagnose_2d

  SUBROUTINE diagnose_3d
    USE basic
    USE fields, ONLY: phi, psi, dBpar, moments
    USE array,  ONLY: Napjz,dens,upar,uper,Tpar,Tper,temp
    USE grid, ONLY: CONTAINSp0, ip0,ij0, local_na, total_na,&
                    total_np, total_nj, total_nky, total_nkx, total_nz, &
                    local_np, local_nky, local_nkx, local_nz, &
                    ngz_o2
    USE time_integration, ONLY: moment_tlevel
    USE prec_const
    USE processing, ONLY: compute_fluid_moments, compute_Napjz_spectrum
    USE model,      ONLY: EM, BPAR
    USE output,     ONLY: out_frame_begin, out_frame_end, out_put_frame
    IMPLICIT NONE
    COMPLEX(xp), DIMENSION(local_na,local_nky,local_nkx,local_nz) :: Na00_
    COMPLEX(xp), DIMENSION(total_nky,total_nkx,total_nz)          :: f3
    COMPLEX(xp), DIMENSION(total_na,total_nky,total_nkx,total_nz) :: f4
    COMPLEX(xp), DIMENSION(total_na,total_np,total_nj,total_nz)   :: fpj
    CALL out_frame_begin(3)
    ! Write current EM fields
    IF (write_phi) THEN
      CALL gather_kykxz(phi(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL out_put_frame(f3_phi, f3)
    ENDIF
    IF (write_phi.AND.EM) THEN
      CALL gather_kykxz(psi(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL out_put_frame(f3_psi, f3)
    ENDIF
    IF (write_phi.AND.BPAR) THEN
      CALL gather_kykxz(dBpar(:,:,(1+ngz_o2):(local_nz+ngz_o2)), f3)
      CALL out_put_frame(f3_dbpar, f3)
    ENDIF
    IF (write_Na00) THEN
      CALL compute_Napjz_spectrum
      IF (CONTAINSp0) THEN
        ! gyrocenter density
        Na00_    = moments(:,ip0,ij0,:,:,(1+ngz_o2):(local_nz+ngz_o2),moment_tlevel)
      ELSE
        Na00_    = 0._xp
      ENDIF
      CALL gather_akykxz(Na00_, f4); CALL out_put_frame(f3_na00, f4)
      ! <<Napj>x>y spectrum
      CALL gather_apjz(Napjz, fpj);  CALL out_put_frame(f3_napjz, fpj)
    ENDIF
    !! Fuid moments
    IF (write_dens .OR. write_fvel .OR. write_temp) &
    CALL compute_fluid_moments
    IF (write_dens) THEN
      CALL gather_akykxz(dens, f4); CALL out_put_frame(f3_dens, f4)
    ENDIF
    IF (write_fvel) THEN
      CALL gather_akykxz(upar, f4); CALL out_put_frame(f3_upar, f4)
      CALL gather_akykxz(uper, f4); CALL out_put_frame(f3_uper, f4)
    ENDIF
    IF (write_temp) THEN
      CALL gather_akykxz(Tpar, f4); CALL out_put_frame(f3_tpar, f4)
      CALL gather_akykxz(Tper, f4); CALL out_put_frame(f3_tper, f4)
      CALL gather_akykxz(temp, f4); CALL out_put_frame(f3_temp, f4)
    ENDIF
    CALL out_frame_end(3)
  END SUBROUTINE diagnose_3d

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
    IF (write_Napj) CALL write_field5d(moments)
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
        CALL out_put_moments(field_sub, input_fname)
      ELSE
        field_full = 0;
        CALL gather_pjxyz(field_sub,field_full,total_na,local_np,total_np,total_nj,local_nky,total_nky,total_nkx,local_nz,total_nz)
        CALL out_put_moments(field_full, input_fname)
      ENDIF
    END SUBROUTINE write_field5d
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



  !> Whether an output with the given cadence is due at the current step.
  !! With a fixed dt the cadence is the step count nsave (= CEILING(dtsave/dt))
  !! as it always was. With an adaptive dt the step count means nothing, so
  !! the output is due when the step that just ended crossed a multiple of
  !! dtsave: the samples then stay about dtsave apart in time whatever dt does.
  !! nsave <= 0 disables the output in both cases.
  LOGICAL FUNCTION is_due(nsave, dtsave)
    USE basic,       ONLY: cstep, time, dt
    USE adaptive_dt, ONLY: use_adaptive_dt
    IMPLICIT NONE
    INTEGER,  INTENT(IN) :: nsave
    REAL(xp), INTENT(IN) :: dtsave
    REAL(xp) :: eps
    IF (nsave .LE. 0) THEN
      is_due = .FALSE.
    ELSE IF (use_adaptive_dt) THEN
      eps    = 1.0e-6_xp*dtsave
      is_due = FLOOR((time+eps)/dtsave) .NE. FLOOR((time-dt+eps)/dtsave)
    ELSE
      is_due = MOD(cstep, nsave) .EQ. 0
    ENDIF
  END FUNCTION is_due

  SUBROUTINE diag_outputinputs(fid)
    !
    !    Write the input parameters to the results_xx.h5 file
    !
    USE prec_const
    USE futils, ONLY: attach, creatd
    IMPLICIT NONE
    INTEGER, INTENT(in) :: fid
    CHARACTER(len=256)  :: str
    WRITE(str,'(a)') '/data/input/diagnostics'
    CALL creatd(fid, 0,(/0/),TRIM(str),'Diagnostics Parameters Input')
    CALL attach(fid, TRIM(str), "write_doubleprecision", write_doubleprecision)
    CALL attach(fid, TRIM(str), "nsave_0d", nsave_0d)
    CALL attach(fid, TRIM(str), "nsave_1d", nsave_1d)
    CALL attach(fid, TRIM(str), "nsave_2d", nsave_2d)
    CALL attach(fid, TRIM(str), "nsave_3d", nsave_3d)
    CALL attach(fid, TRIM(str), "nsave_5d", nsave_5d)
    CALL attach(fid, TRIM(str), "write_gamma", write_gamma)
    CALL attach(fid, TRIM(str),    "write_hf",    write_hf)
    CALL attach(fid, TRIM(str),   "write_phi",   write_phi)
    CALL attach(fid, TRIM(str),  "write_Na00",  write_Na00)
    CALL attach(fid, TRIM(str),  "write_Napj",  write_Napj)
    CALL attach(fid, TRIM(str),  "write_Sapj",  write_Sapj)
    CALL attach(fid, TRIM(str),  "write_dens",  write_dens)
    CALL attach(fid, TRIM(str),  "write_fvel",  write_fvel)
    CALL attach(fid, TRIM(str),  "write_temp",  write_temp)
    CALL attach(fid, TRIM(str),  "dtsave_0d",   dtsave_0d)
    CALL attach(fid, TRIM(str),  "dtsave_2d",   dtsave_2d)
    CALL attach(fid, TRIM(str),  "dtsave_3d",   dtsave_3d)
    CALL attach(fid, TRIM(str),  "dtsave_5d",   dtsave_5d)
    CALL attach(fid, TRIM(str),  "diag_mode",   TRIM(diag_mode))
    CALL attach(fid, TRIM(str),  "output_style",TRIM(output_style))
    CALL attach(fid, TRIM(str),  "output_dir",  TRIM(output_dir))
    CALL attach(fid, TRIM(str),  "sim_name",    TRIM(sim_name))
    CALL attach(fid, TRIM(str),  "flush_every", flush_every)
    CALL attach(fid, TRIM(str),  "flush_seconds", flush_seconds)

  END SUBROUTINE diag_outputinputs


END MODULE diagnostics
