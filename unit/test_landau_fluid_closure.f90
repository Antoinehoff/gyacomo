PROGRAM test_landau_fluid_closure
  ! Pins down the Landau-fluid closure of closure_mod (hierarchy_closure =
  ! 'landau_fluid'):
  !
  !  1. the special functions it is built on (Faddeeva, E_1, Ei) and the exact
  !     causal moments of the three phase-mixing ladders against values from an
  !     independent implementation (scipy: wofz, exp1, expi, same recursions);
  !  2. the fitted closure coefficients against the same fits done with numpy
  !     (lstsq on the identical sample sets), for the parallel, curvature and
  !     grad-B ladders, including the odd-P curvature ladder;
  !  3. on a sheared s-alpha tube: the sign(k_par) operator of the parallel
  !     closure on a single mode of a ballooning chain built here from the
  !     parallel boundary map (both signs of k_par and a z-constant mode), the
  !     curvature and grad-B ghosts against the closure formulas with the sign
  !     of omega_d taken from the curvature array, the subtraction of the field
  !     part of the p = 0 ghost, and the structural conservation property: the
  !     RHS of every moment with p <= P-2 and j <= J-1 (density, parallel
  !     momentum, both energies for P >= 4, J >= 2) is the same with the closure
  !     ghosts and with truncation, while the p = P and j = J rows differ.
  !
  ! Single rank: the parallel closure requires num_procs_z = 1 anyway.
  USE prec_const, ONLY: xp, imagu, PI
  USE basic,      ONLY: lu_in, basic_readinputs
  USE parallel,   ONLY: ppinit
  USE grid,       ONLY: total_nkx, total_nky, local_nkx, local_nky, local_na, local_np, local_nj, &
                        local_nz, ngj_o2, ngp_o2, ngz_o2, jarray, parray, kyarray, pmax, jmax, &
                        ieven, iodd, deltap
  USE fields,     ONLY: moments, phi
  USE array,      ONLY: moments_rhs, kernel
  USE geometry,   ONLY: ikx_zBC_R, ikx_zBC_L, pb_phase_R, Ckxky
  USE species,    ONLY: tau, q, q_tau
  USE model,      ONLY: k_cB, k_gB
  USE closure
  USE stepper,    ONLY: assemble_RHS
  USE ghosts,     ONLY: update_ghosts_moments
  USE time_integration, ONLY: set_updatetlevel, updatetlevel
  USE adaptive_dt, ONLY: adaptive_dt_init, adaptive_dt_readinputs
  USE test_harness
  IMPLICIT NONE

  INTEGER, PARAMETER :: dp = KIND(1.0d0)
  INTEGER,  PARAMETER :: T_PMAX = 4, T_JMAX = 2
  INTEGER,  PARAMETER :: T_NX = 8, T_NY = 4, T_NZ = 8
  REAL(xp), PARAMETER :: T_LX = 100._xp, T_LY = 40._xp
  REAL(xp) :: tol, tolfit
  COMPLEX(dp), DIMENSION(0:8) :: h
  COMPLEX(dp), DIMENSION(0:82) :: high_h
  COMPLEX(xp), ALLOCATABLE :: saved_drift(:,:,:,:,:)
  COMPLEX(xp), DIMENSION(4)   :: c
  COMPLEX(xp), ALLOCATABLE :: rhs_lf(:,:,:,:,:,:), expect(:,:), got(:,:), nsrc(:,:,:)
  COMPLEX(xp) :: want, ph, acc, cm
  REAL(xp) :: wd, sg, zl, kz
  INTEGER  :: ip, ij, iky, ikx, iz, izi, ipmax, ijmax, m, ic, l, L_, head, cur, nsteps
  INTEGER  :: ipg1, ipg2, ijg1, n_differ_top, n_differ_lowp, n_differ_lowj
  INTEGER, ALLOCATABLE :: chain(:)
  LOGICAL  :: ok, ok2

  CALL ppinit
  CALL start_suite('landau_fluid_closure')
  tol    = tol_of(1.0e3_xp)
  tolfit = 1.0e-6_xp

  !=============================================================== 1. functions
  CALL section('special functions against scipy')
  CALL check_cmpx('w(1)', CMPLX(lf_faddeeva_w(CMPLX(1._dp,0._dp,dp)),KIND=xp), &
                  CMPLX(0.36787944117144233_xp, 0.6071577058413937_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('w(2i)', CMPLX(lf_faddeeva_w(CMPLX(0._dp,2._dp,dp)),KIND=xp), &
                  CMPLX(0.2553956763105058_xp, 0._xp, xp), 1.0e-12_xp)
  CALL check_cmpx('w(0.5+0.5i)', CMPLX(lf_faddeeva_w(CMPLX(0.5_dp,0.5_dp,dp)),KIND=xp), &
                  CMPLX(0.5331567079121748_xp, 0.23048823138445848_xp, xp), 1.0e-12_xp)
  CALL check_real('E1(0.5)', REAL(lf_expint_e1(0.5_dp),xp), 0.5597735947761608_xp, 1.0e-12_xp)
  CALL check_real('E1(3.0)', REAL(lf_expint_e1(3.0_dp),xp), 0.013048381094197039_xp, 1.0e-12_xp)
  CALL check_real('E1(12.)', REAL(lf_expint_e1(12.0_dp),xp), 4.7510818246724936e-07_xp, 1.0e-12_xp)
  CALL check_real('Ei(0.5)', REAL(lf_expint_ei(0.5_dp),xp), 0.45421990486317354_xp, 1.0e-12_xp)
  CALL check_real('Ei(3.0)', REAL(lf_expint_ei(3.0_dp),xp), 9.933832570625416_xp, 1.0e-12_xp)
  CALL check_real('Ei(12.)', REAL(lf_expint_ei(12.0_dp),xp), 14959.532666397537_xp, 1.0e-12_xp)
  CALL check_real('Ei(30.)', REAL(lf_expint_ei(30.0_dp),xp), 368973209407.27386_xp, 1.0e-11_xp)

  CALL section('exact causal ladder moments against scipy')
  CALL lf_hermite_stream_moments(1.3_dp, 6, h(0:6))
  CALL check_cmpx('h_0(1.3)', CMPLX(h(0),KIND=xp), CMPLX(-0.7651336532238449_xp, 0.5383703098334177_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('h_1(1.3)', CMPLX(h(1),KIND=xp), CMPLX( 0.00532625080900162_xp, 0.699881402783443_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('h_3(1.3)', CMPLX(h(3),KIND=xp), CMPLX( 0.4053997835124258_xp,-0.3743002559400662_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('h_6(1.3)', CMPLX(h(6),KIND=xp), CMPLX(-0.06596997296601947_xp, 0.46217760253816215_xp, xp), 1.0e-12_xp)
  CALL lf_hermite_drift_moments(2.7_dp, 6, 0, h(0:6))
  CALL check_cmpx('m_0(2.7)', CMPLX(h(0),KIND=xp), CMPLX( 0.4433988595403039_xp,-0.19773361481208568_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('m_2(2.7)', CMPLX(h(2),KIND=xp), CMPLX(-0.17410520258928583_xp,-0.23769192583366272_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('m_6(2.7)', CMPLX(h(6),KIND=xp), CMPLX( 0.18536008493069184_xp,-0.12404400535612937_xp, xp), 1.0e-12_xp)
  CALL lf_hermite_drift_moments(-1.5_dp, 5, 1, h(0:5))
  CALL check_cmpx('m_1(-1.5) odd', CMPLX(h(1),KIND=xp), CMPLX(-0.2829120827211221_xp, 0._xp, xp), 1.0e-12_xp)
  CALL check_cmpx('m_5(-1.5) odd', CMPLX(h(5),KIND=xp), CMPLX(-0.05695535624806757_xp, 0._xp, xp), 1.0e-12_xp)
  CALL lf_laguerre_drift_moments(2.2_dp, 4, h(0:4))
  CALL check_cmpx('l_0(2.2)', CMPLX(h(0),KIND=xp), CMPLX( 0.6351918144137759_xp,-0.34809838830565454_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('l_2(2.2)', CMPLX(h(2),KIND=xp), CMPLX(-0.22248797812550047_xp, 0.3411364205395414_xp, xp), 1.0e-12_xp)
  CALL check_cmpx('l_4(2.2)', CMPLX(h(4),KIND=xp), CMPLX(-0.27253641006921014_xp,-0.2079539771737981_xp, xp), 1.0e-12_xp)
  CALL lf_laguerre_drift_moments(-0.7_dp, 3, h(0:3))
  CALL check_cmpx('l_0(-0.7)', CMPLX(h(0),KIND=xp), CMPLX(-0.752678020029587_xp, 0._xp, xp), 1.0e-12_xp)
  CALL check_cmpx('l_3(-0.7)', CMPLX(h(3),KIND=xp), CMPLX(-0.08121496695849087_xp, 0._xp, xp), 1.0e-12_xp)

  !=============================================================== 2. fits
  CALL section('fitted coefficients against the numpy least squares')
  CALL lf_fit_parallel(2, 2, c(1:2))
  CALL check_cmpx('parallel P=2 q=2 c_0', c(1), CMPLX(0._xp,-1.4922657674433988_xp,xp), tolfit)
  CALL check_cmpx('parallel P=2 q=2 c_1', c(2), CMPLX(0.5715146644539112_xp,0._xp,xp), tolfit)
  CALL lf_fit_parallel(4, 3, c(1:3))
  CALL check_cmpx('parallel P=4 q=3 c_0', c(1), CMPLX(0._xp,-2.3094216765677658_xp,xp), tolfit)
  CALL check_cmpx('parallel P=4 q=3 c_1', c(2), CMPLX(1.8068139902930134_xp,0._xp,xp), tolfit)
  CALL check_cmpx('parallel P=4 q=3 c_2', c(3), CMPLX(0._xp,0.4836990774324984_xp,xp), tolfit)
  CALL lf_fit_parallel(16, 3, c(1:3))
  CALL check_cmpx('parallel P=16 q=3 c_0', c(1), CMPLX(0._xp,-2.8060240043802356_xp,xp), tolfit)
  CALL check_cmpx('parallel P=16 q=3 c_1', c(2), CMPLX(2.654120655356021_xp,0._xp,xp), tolfit)
  CALL check_cmpx('parallel P=16 q=3 c_2', c(3), CMPLX(0._xp,0.847194636959599_xp,xp), tolfit)
  CALL lf_fit_parallel(32, 4, c(1:4))
  CALL check_cmpx('parallel P=32 q=4 c_0', c(1), CMPLX(0._xp,-3.8236166507401905_xp,xp), tolfit)
  CALL check_cmpx('parallel P=32 q=4 c_3', c(4), CMPLX(-0.8664548850650705_xp,0._xp,xp), tolfit)
  CALL check('parallel closure is dissipative (Im c_0 < 0)', AIMAG(c(1)) .LT. 0._xp)
  CALL lf_fit_drift_hermite(4, 2, c(1:2))
  CALL check_cmpx('curvature P=4 q=2 c_0', c(1), CMPLX(-1.4621066615087615_xp,-0.38730418259467014_xp,xp), tolfit)
  CALL check_cmpx('curvature P=4 q=2 c_1', c(2), CMPLX(-0.466235196596247_xp,-0.3227446172561158_xp,xp), tolfit)
  CALL lf_fit_drift_hermite(3, 2, c(1:2))
  CALL check_cmpx('curvature P=3 (odd ladder) q=2 c_0', c(1), CMPLX(-1.086054107091155_xp,-0.6677906339873805_xp,xp), tolfit)
  CALL check_cmpx('curvature P=3 (odd ladder) q=2 c_1', c(2), CMPLX(-0.10753700243827286_xp,-0.3643214486837406_xp,xp), tolfit)
  CALL lf_fit_drift_hermite(16, 2, c(1:2))
  CALL check_cmpx('curvature P=16 q=2 c_0', c(1), CMPLX(-1.825520793550453_xp,-0.29377661699634994_xp,xp), tolfit)
  CALL lf_fit_drift_laguerre(1, 2, c(1:2))
  CALL check_cmpx('grad-B J=1 q=2 c_0', c(1), CMPLX(1.0889213985922037_xp,0.5486245746666447_xp,xp), tolfit)
  CALL check_cmpx('grad-B J=1 q=2 c_1', c(2), CMPLX(-0.1320149442742867_xp,-0.3103971275577484_xp,xp), tolfit)
  CALL lf_fit_drift_laguerre(4, 2, c(1:2))
  CALL check_cmpx('grad-B J=4 q=2 c_0', c(1), CMPLX(1.6092027542643255_xp,0.562697778666573_xp,xp), tolfit)
  CALL lf_fit_drift_laguerre(8, 2, c(1:2))
  CALL check_cmpx('grad-B J=8 q=2 c_1', c(2), CMPLX(-0.7411013092904628_xp,-0.44493411613372624_xp,xp), tolfit)

  ! 90-decimal-digit response integrals and NumPy QR/SVD fits; regenerate with
  ! unit/landau_fluid_reference.py. The former double forward recurrence
  ! produced an unstable even P=80 ladder (max Im omega = +1.58), and an
  ! unstable odd P=73 ladder. These tests exercise the evanescent region too.
  CALL section('high-order curvature response and isolated spectra')
  CALL lf_hermite_drift_moments(-3.999_dp,82,0,high_h)
  CALL check_cmpx('m_80(-3.999), evanescent response', CMPLX(high_h(80),KIND=xp), &
    CMPLX(-7.872536108812223e-9_xp,0._xp,xp),1.e-12_xp)
  CALL lf_hermite_drift_moments(164.001_dp,82,0,high_h)
  CALL check('large-frequency m_82 remains small instead of amplifying round-off', ABS(high_h(82)) .LT. 1.e-12_dp)
  CALL lf_fit_drift_hermite(80,2,c(1:2))
  CALL check_cmpx('curvature P=80 c_0',c(1),CMPLX(-1.9535131657863256_xp,-0.1645061154400037_xp,xp),1.e-8_xp)
  CALL check_cmpx('curvature P=80 c_1',c(2),CMPLX(-0.9510020878249972_xp,-0.1620659294189999_xp,xp),1.e-8_xp)
  CALL check('P=80 isolated curvature ladder is stable',lf_ladder_growth('curvature',80,c(1:2)) .LT. 0._dp)
  CALL lf_fit_drift_hermite(73,2,c(1:2))
  CALL check_cmpx('curvature P=73 c_0',c(1),CMPLX(-1.9329414558839000_xp,-0.3310872559998432_xp,xp),1.e-8_xp)
  CALL check_cmpx('curvature P=73 c_1',c(2),CMPLX(-0.9115407478767822_xp,-0.3242432806256200_xp,xp),1.e-8_xp)
  CALL check('P=73 isolated curvature ladder is stable',lf_ladder_growth('curvature',73,c(1:2)) .LT. 0._dp)
  c(1) = CMPLX(0._xp,1._xp,xp)
  CALL check('spectral diagnostic detects an anti-damping closure',lf_ladder_growth('streaming',4,c(1:1)) .GT. 0._dp)
  DO m = 1,4
    ip = 32*m
    CALL lf_fit_parallel(ip,3,c(1:3))
    CALL check('streaming spectrum through P=128',lf_ladder_growth('streaming',ip,c(1:3)) .LE. 1.e-10_dp)
    CALL lf_fit_drift_hermite(ip,2,c(1:2))
    CALL check('even curvature spectrum through P=128',lf_ladder_growth('curvature',ip,c(1:2)) .LE. 1.e-10_dp)
    CALL lf_fit_drift_hermite(ip-1,2,c(1:2))
    CALL check('odd curvature spectrum through P=127',lf_ladder_growth('curvature',ip-1,c(1:2)) .LE. 1.e-10_dp)
    CALL lf_fit_drift_laguerre(ip/2,2,c(1:2))
    CALL check('grad-B spectrum through J=64',lf_ladder_growth('grad-B',ip/2,c(1:2)) .LE. 1.e-10_dp)
  ENDDO

  !=============================================================== 3. on a tube
  CALL write_input_deck
  CALL readinputs
  CALL auxval
  CALL set_updatetlevel(1)
  ipmax = local_np + ngp_o2
  ijmax = local_nj + ngj_o2
  ipg1 = -1; ipg2 = -1; ijg1 = -1
  DO ip = ipmax+1, SIZE(parray)
    IF (parray(ip) .EQ. pmax+1) ipg1 = ip
    IF (parray(ip) .EQ. pmax+2) ipg2 = ip
  ENDDO
  DO ij = 1, SIZE(jarray)
    IF (jarray(ij) .EQ. jmax+1) ijg1 = ij
  ENDDO
  CALL section('the run was configured the way the test assumes')
  CALL check('closure is landau_fluid', TRIM(hierarchy_closure) .EQ. 'landau_fluid')
  CALL check('all three closures are on', lf_par .AND. lf_drift .AND. lf_perp)
  CALL check_int('lf_qpar', lf_qpar, 3)
  CALL check_int('lf_qdrift', lf_qdrift, 2)
  CALL check_int('lf_qperp', lf_qperp, 2)
  CALL check_int('deltap = 1', deltap, 1)
  CALL check('ghost indices found', (ipg1 .GT. 0) .AND. (ipg2 .GT. 0) .AND. (ijg1 .GT. 0))
  CALL check_int('single rank in kx', local_nkx, total_nkx)
  CALL check_int('single rank in ky', local_nky, total_nky)
  CALL check('the tube is sheared (chains longer than one mode exist)', &
             ANY(ikx_zBC_R(2,:) .NE. (/ (ikx, ikx=1,total_nkx) /)))

  !------------------------------------------------- 3a. sign(k_par) on a chain
  ! Build a chain of the ky row 2 from the boundary map, independently of the
  ! module: start from a mode with a Dirichlet left end and follow ikx_zBC_R.
  CALL section('parallel closure: sign(k_par) along a ballooning chain')
  iky = 2
  head = -1
  DO ikx = 1,total_nkx
    IF (ikx_zBC_L(iky,ikx) .EQ. -99) THEN
      head = ikx; EXIT
    ENDIF
  ENDDO
  CALL check('found a chain head (Dirichlet left end)', head .GT. 0)
  ALLOCATE(chain(total_nkx))
  L_ = 0; cur = head; nsteps = 0
  DO
    L_ = L_ + 1; chain(L_) = cur
    cur = ikx_zBC_R(iky,cur)
    nsteps = nsteps + 1
    IF ((cur .EQ. -99) .OR. (nsteps .GT. total_nkx)) EXIT
  ENDDO
  CALL check('the chain has more than one member', L_ .GT. 1)
  ALLOCATE(expect(total_nkx,local_nz), got(total_nkx,local_nz))
  ! The extended field exp(i kz zeta) along the chain, zeta = (l-1) 2 pi + z + pi,
  ! member l carrying the conjugate of the accumulated twist-and-shift phase so
  ! that the ghost relation N(ikx_l, z + 2 pi) = phase * N(ikx_{l+1}, z) holds.
  ! Only N_P is set, so the ghost must be c_0 sgn(kz) times the same field.
  DO m = 1,3
    SELECT CASE (m)
    CASE (1); kz =  2._xp/REAL(L_,xp)   ! two periods over the extended domain, k > 0
    CASE (2); kz = -3._xp/REAL(L_,xp)   ! k < 0
    CASE (3); kz =  0._xp               ! z-constant: no closure contribution
    END SELECT
    moments(:,:,:,:,:,:,updatetlevel) = 0._xp
    phi = 0._xp
    ph = 1._xp
    expect = 0._xp
    DO l = 1,L_
      ikx = chain(l)
      DO iz = 1,local_nz
        zl = REAL((l-1)*local_nz + (iz-1), xp)*2._xp*PI/REAL(local_nz,xp)
        moments(1,ipmax,1+ngj_o2,iky,ikx,iz+ngz_o2,updatetlevel) = CONJG(ph)*EXP(imagu*kz*zl)
        expect(ikx,iz) = lf_cpar(1)*SIGN(1._xp,kz)*CONJG(ph)*EXP(imagu*kz*zl)
        IF (kz .EQ. 0._xp) expect(ikx,iz) = 0._xp
      ENDDO
      ph = ph*pb_phase_R(iky)
    ENDDO
    CALL update_ghosts_moments
    CALL apply_landau_fluid_closure
    got = 0._xp
    DO l = 1,L_
      ikx = chain(l)
      DO iz = 1,local_nz
        got(ikx,iz) = moments(1,ipg1,1+ngj_o2,iky,ikx,iz+ngz_o2,updatetlevel)
      ENDDO
    ENDDO
    ok = MAXVAL(ABS(got - expect)) .LE. 1.0e3_xp*EPSILON(1._xp)*MAX(1._xp, MAXVAL(ABS(expect)))
    SELECT CASE (m)
    CASE (1); CALL check('N_{P+1} = c_0 N_P on a k_par > 0 chain mode', ok)
    CASE (2); CALL check('N_{P+1} = -c_0 N_P on a k_par < 0 chain mode', ok)
    CASE (3); CALL check('N_{P+1} = 0 on a z-constant chain mode', ok)
    END SELECT
    ! modes outside the chain must stay untouched (zero)
    ok = .TRUE.
    DO ikx = 1,total_nkx
      IF (ANY(chain(1:L_) .EQ. ikx)) CYCLE
      ok = ok .AND. (MAXVAL(ABS(moments(1,ipg1,1+ngj_o2,iky,ikx,1+ngz_o2:local_nz+ngz_o2,updatetlevel))) .EQ. 0._xp)
    ENDDO
    CALL check('modes off the chain are left at zero', ok)
  ENDDO
  ! the odd terms of the closure are local: with N_{P-1} alone the ghost is c_1 N_{P-1}
  moments(:,:,:,:,:,:,updatetlevel) = 0._xp
  CALL random_fill(moments(1,ipmax-1,1+ngj_o2,:,:,1+ngz_o2:local_nz+ngz_o2,updatetlevel))
  CALL update_ghosts_moments
  CALL apply_landau_fluid_closure
  ok = .TRUE.
  DO iky = 1,local_nky
    DO ikx = 1,local_nkx
      DO iz = 1,local_nz
        want = lf_cpar(2)*moments(1,ipmax-1,1+ngj_o2,iky,ikx,iz+ngz_o2,updatetlevel)
        ok = ok .AND. (ABS(moments(1,ipg1,1+ngj_o2,iky,ikx,iz+ngz_o2,updatetlevel) - want) .LE. 1.0e3_xp*EPSILON(1._xp))
      ENDDO
    ENDDO
  ENDDO
  CALL check('N_{P+1} = c_1 N_{P-1} (local term) on random N_{P-1}', ok)

  !------------------------------------------------- 3b. curvature and grad-B ghosts
  CALL section('curvature and grad-B ghosts on random moments and fields')
  moments(:,:,:,:,:,:,updatetlevel) = 0._xp
  DO ip = 1+ngp_o2, ipmax
    DO ij = 1+ngj_o2, ijmax
      CALL random_fill(moments(1,ip,ij,:,:,1+ngz_o2:local_nz+ngz_o2,updatetlevel))
    ENDDO
  ENDDO
  CALL random_fill(phi(:,:,1+ngz_o2:local_nz+ngz_o2))
  CALL update_ghosts_moments
  CALL apply_landau_fluid_closure
  ! curvature: N_{P+2,j} = sum_m c_m(sgn) N_{P-2m,j}, p >= 2 so n = N
  ok = .TRUE.; ok2 = .TRUE.
  DO ij = 1+ngj_o2, ijmax
    DO iky = 1,local_nky
      DO ikx = 1,local_nkx
        DO iz = 1,local_nz
          izi = iz + ngz_o2
          wd = tau(1)/q(1)*k_cB*Ckxky(iky,ikx,izi,ieven)
          sg = SIGN(1._xp, wd)
          acc = 0._xp
          DO m = 0,lf_qdrift-1
            cm = lf_cdrift(m+1)
            IF (sg .LT. 0._xp) cm = CONJG(cm)
            acc = acc + cm*moments(1,ipmax-2*m,ij,iky,ikx,izi,updatetlevel)
          ENDDO
          ok = ok .AND. (ABS(moments(1,ipg2,ij,iky,ikx,izi,updatetlevel) - acc) .LE. 1.0e3_xp*EPSILON(1._xp)*MAX(1._xp,ABS(acc)))
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  CALL check('N_{P+2,j} follows the curvature closure with sign(omega_d), zonal row included', ok)
  ! curvature closure of the p = P-1 row (its own ladder, parity P-1): lf_gdrift
  ok = .TRUE.
  CALL check('lf_gdrift is active', lf_drift1_active)
  DO ij = 1, local_nj
    DO iky = 1,local_nky
      DO ikx = 1,local_nkx
        DO iz = 1,local_nz
          izi = iz + ngz_o2
          wd = tau(1)/q(1)*k_cB*Ckxky(iky,ikx,izi,ieven)
          sg = SIGN(1._xp, wd)
          acc = 0._xp
          DO m = 0,lf_qdrift1-1
            cm = lf_cdrift1(m+1)
            IF (sg .LT. 0._xp) cm = CONJG(cm)
            acc = acc + cm*moments(1,ipmax-1-2*m,ij+ngj_o2,iky,ikx,izi,updatetlevel)
          ENDDO
          ok = ok .AND. (ABS(lf_gdrift(1,ij,iky,ikx,iz) - acc) .LE. 1.0e3_xp*EPSILON(1._xp)*MAX(1._xp,ABS(acc)))
        ENDDO
      ENDDO
    ENDDO
  ENDDO
  CALL check('N_{P+1,j} of the p = P-1 curvature term follows the odd-ladder closure', ok)
  CALL check('both signs of omega_d occur on the tube', &
             (MINVAL(Ckxky(:,:,1+ngz_o2:local_nz+ngz_o2,ieven)) .LT. 0._xp) .AND. &
             (MAXVAL(Ckxky(:,:,1+ngz_o2:local_nz+ngz_o2,ieven)) .GT. 0._xp))
  ! grad-B at p = 2: N_{2,J+1} = sum_m c_m(sgn) N_{2,J-m}
  ok = .TRUE.
  ip = -1
  DO m = 1+ngp_o2, ipmax
    IF (parray(m) .EQ. 2) ip = m
  ENDDO
  DO iky = 1,local_nky
    IF (kyarray(iky) .EQ. 0._xp) CYCLE
    DO ikx = 1,local_nkx
      DO iz = 1,local_nz
        izi = iz + ngz_o2
        wd = tau(1)/q(1)*k_gB*Ckxky(iky,ikx,izi,ieven)
        sg = SIGN(1._xp, wd)
        acc = 0._xp
        DO m = 0,lf_qperp-1
          cm = lf_cperp(m+1)
          IF (sg .LT. 0._xp) cm = CONJG(cm)
          acc = acc + cm*moments(1,ip,ijmax-m,iky,ikx,izi,updatetlevel)
        ENDDO
        ok = ok .AND. (ABS(moments(1,ip,ijg1,iky,ikx,izi,updatetlevel) - acc) .LE. 1.0e3_xp*EPSILON(1._xp)*MAX(1._xp,ABS(acc)))
      ENDDO
    ENDDO
  ENDDO
  CALL check('N_{2,J+1} follows the grad-B closure with sign(omega_d)', ok)
  ok2 = .TRUE.
  DO iky = 1,local_nky
    IF (kyarray(iky) .NE. 0._xp) CYCLE
    ok2 = ok2 .AND. (MAXVAL(ABS(moments(1,:,ijg1,iky,:,1+ngz_o2:local_nz+ngz_o2,updatetlevel))) .EQ. 0._xp)
  ENDDO
  CALL check('N_{p,J+1} is truncated on the zonal row (lf_zonal = .f.)', ok2)
  ! grad-B at p = 0: acts on n = N + (q/tau) K_j phi and the ghost N excludes its own field part
  ok = .TRUE.
  ip = -1
  DO m = 1+ngp_o2, ipmax
    IF (parray(m) .EQ. 0) ip = m
  ENDDO
  DO iky = 1,local_nky
    IF (kyarray(iky) .EQ. 0._xp) CYCLE
    DO ikx = 1,local_nkx
      DO iz = 1,local_nz
        izi = iz + ngz_o2
        wd = tau(1)/q(1)*k_gB*Ckxky(iky,ikx,izi,ieven)
        sg = SIGN(1._xp, wd)
        acc = 0._xp
        DO m = 0,lf_qperp-1
          cm = lf_cperp(m+1)
          IF (sg .LT. 0._xp) cm = CONJG(cm)
          acc = acc + cm*(moments(1,ip,ijmax-m,iky,ikx,izi,updatetlevel) &
                          + q_tau(1)*kernel(1,ijmax-m,iky,ikx,izi,ieven)*phi(iky,ikx,izi))
        ENDDO
        acc = acc - q_tau(1)*kernel(1,ijg1,iky,ikx,izi,ieven)*phi(iky,ikx,izi)
        ok = ok .AND. (ABS(moments(1,ip,ijg1,iky,ikx,izi,updatetlevel) - acc) .LE. 1.0e3_xp*EPSILON(1._xp)*MAX(1._xp,ABS(acc)))
      ENDDO
    ENDDO
  ENDDO
  CALL check('N_{0,J+1} closes the non adiabatic n_{0,j} and removes its own phi term', ok)
  CALL check('phi enters the p = 0 ghost (kernel K_J nonzero somewhere)', MAXVAL(ABS(kernel(1,ijmax,:,:,:,ieven))) .GT. 0._xp)

  !------------------------------------------------- 3c. structural conservation
  CALL section('closure ghosts change only the p = P-1, P and j = J equations')
  ! RHS with the closure ghosts (state as left by apply_landau_fluid_closure + ghosts)
  CALL update_ghosts_moments
  CALL assemble_RHS(skip_nonlinear=.TRUE.)
  ALLOCATE(rhs_lf, MOLD=moments_rhs(:,:,:,:,:,:,updatetlevel))
  rhs_lf = moments_rhs(:,:,:,:,:,:,updatetlevel)
  ! RHS with truncation: zero the ghosts, same state otherwise
  moments(1,ipg1,:,:,:,:,updatetlevel) = 0._xp
  moments(1,ipg2,:,:,:,:,updatetlevel) = 0._xp
  moments(1,:,ijg1,:,:,:,updatetlevel) = 0._xp
  CALL update_ghosts_moments
  CALL assemble_RHS(skip_nonlinear=.TRUE.)
  n_differ_lowp = 0; n_differ_lowj = 0; n_differ_top = 0
  DO ip = 1,local_np
    DO ij = 1,local_nj
      ok = MAXVAL(ABS(rhs_lf(1,ip,ij,:,:,:) - moments_rhs(1,ip,ij,:,:,:,updatetlevel))) .GT. &
           1.0e3_xp*EPSILON(1._xp)*MAX(1._xp, MAXVAL(ABS(rhs_lf(1,ip,ij,:,:,:))))
      IF (ok) THEN
        IF ((parray(ip+ngp_o2) .LE. pmax-2) .AND. (jarray(ij+ngj_o2) .LE. jmax-1)) THEN
          n_differ_lowp = n_differ_lowp + 1
        ELSE
          n_differ_top = n_differ_top + 1
        ENDIF
      ENDIF
    ENDDO
  ENDDO
  CALL check_int('rows p <= P-2, j <= J-1 (n, u_par, T_par, T_perp, ...) are untouched', n_differ_lowp, 0)
  CALL check('the closure does act (top rows differ from truncation)', n_differ_top .GT. 0)

  CALL section('adaptive initialization restores curvature closure and the first RHS')
  moments = 0._xp; phi = 0._xp
  DO iz = 1,local_nz
    DO ikx = 1,local_nkx
      DO iky = 1,local_nky
        moments(1,ipmax-1,1+ngj_o2,iky,ikx,iz+ngz_o2,updatetlevel) = &
          CMPLX(SIN(REAL(iky+2*ikx+iz,xp)),COS(REAL(2*iky+ikx+iz,xp)),xp)
      ENDDO
    ENDDO
  ENDDO
  CALL apply_landau_fluid_closure
  CALL update_ghosts_moments
  saved_drift = lf_gdrift
  CALL assemble_RHS(skip_nonlinear=.TRUE.)
  rhs_lf = moments_rhs(:,:,:,:,:,:,updatetlevel)
  OPEN(UNIT=lu_in, STATUS='SCRATCH', ACTION='READWRITE', FORM='FORMATTED')
  ! no dt in TIME_STEPPING: the adaptive time step is on
  WRITE(lu_in,'(A)') "&TIME_STEPPING t_end=1.0, time_stepper='RK4' /"
  WRITE(lu_in,'(A)') '&ADAPTIVE_DT krylov_dim=8 /'
  REWIND(lu_in)
  CALL basic_readinputs
  CALL adaptive_dt_readinputs
  CLOSE(lu_in)
  CALL adaptive_dt_init
  CALL check('operator-specific curvature ghost restored exactly',MAXVAL(ABS(lf_gdrift-saved_drift)) .EQ. 0._xp)
  CALL assemble_RHS(skip_nonlinear=.TRUE.)
  CALL check('first physical RHS unchanged after Arnoldi trial states', &
    MAXVAL(ABS(rhs_lf-moments_rhs(:,:,:,:,:,:,updatetlevel))) .LT. tol_of(1.e3_xp))

  CALL finish_suite

CONTAINS

  SUBROUTINE random_fill(a)
    COMPLEX(xp), DIMENSION(:,:,:), INTENT(OUT) :: a
    REAL(xp), DIMENSION(SIZE(a,1),SIZE(a,2),SIZE(a,3)) :: r1, r2
    CALL RANDOM_NUMBER(r1); CALL RANDOM_NUMBER(r2)
    a = CMPLX(r1-0.5_xp, r2-0.5_xp, xp)
  END SUBROUTINE random_fill

  SUBROUTINE write_input_deck
    OPEN(UNIT=lu_in, STATUS='SCRATCH', ACTION='READWRITE', FORM='FORMATTED')
    WRITE(lu_in,'(A)')       '&GRID'
    WRITE(lu_in,'(A,I0)')    '  pmax = ', T_PMAX
    WRITE(lu_in,'(A,I0)')    '  jmax = ', T_JMAX
    WRITE(lu_in,'(A,I0)')    '  Nx   = ', T_NX
    WRITE(lu_in,'(A,F8.2)')  '  Lx   = ', T_LX
    WRITE(lu_in,'(A,I0)')    '  Ny   = ', T_NY
    WRITE(lu_in,'(A,F8.2)')  '  Ly   = ', T_LY
    WRITE(lu_in,'(A,I0)')    '  Nz   = ', T_NZ
    WRITE(lu_in,'(A)')       '  SG   = .false.'
    WRITE(lu_in,'(A)')       '  Nexc = 1'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&GEOMETRY'
    WRITE(lu_in,'(A)')       "  geom  = 's-alpha'"
    WRITE(lu_in,'(A)')       '  q0    = 1.4'
    WRITE(lu_in,'(A)')       '  shear = 0.8'
    WRITE(lu_in,'(A)')       '  eps   = 0.18'
    WRITE(lu_in,'(A)')       "  parallel_bc = 'dirichlet'"
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&DIAGNOSTICS'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&MODEL'
    WRITE(lu_in,'(A)')       "  LINEARITY = 'linear'"
    WRITE(lu_in,'(A)')       '  Na      = 1'
    WRITE(lu_in,'(A)')       '  ADIAB_E = .true.'
    WRITE(lu_in,'(A)')       '  beta    = 0.0'
    WRITE(lu_in,'(A)')       '  nu      = 0.0'
    WRITE(lu_in,'(A)')       '  mu_z    = 0.0'
    WRITE(lu_in,'(A)')       "  HYP_V   = 'none'"
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&CLOSURE'
    WRITE(lu_in,'(A)')       "  hierarchy_closure = 'landau_fluid'"
    WRITE(lu_in,'(A)')       "  nonlinear_closure = 'truncation'"
    WRITE(lu_in,'(A)')       '  nmax = 0'
    WRITE(lu_in,'(A)')       '  lf_qpar = 3'
    WRITE(lu_in,'(A)')       '  lf_qdrift = 2'
    WRITE(lu_in,'(A)')       '  lf_qperp = 2'
    WRITE(lu_in,'(A)')       '  lf_perp  = .true.'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&SPECIES'
    WRITE(lu_in,'(A)')       "  name_  = 'ion'"
    WRITE(lu_in,'(A)')       '  tau_   = 1.0'
    WRITE(lu_in,'(A)')       '  sigma_ = 1.0'
    WRITE(lu_in,'(A)')       '  q_     = 1.0'
    WRITE(lu_in,'(A)')       '  k_N_   = 2.22'
    WRITE(lu_in,'(A)')       '  k_T_   = 6.96'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&COLLISION'
    WRITE(lu_in,'(A)')       "  collision_model = 'DG'"
    WRITE(lu_in,'(A)')       '  GK_CO           = .true.'
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&INITIAL'
    WRITE(lu_in,'(A)')       "  INIT_OPT = 'phi'"
    WRITE(lu_in,'(A)')       '/'
    WRITE(lu_in,'(A)')       '&TIME_STEPPING'
    WRITE(lu_in,'(A)')       '  t_end        = 1.0'
    WRITE(lu_in,'(A)')       '  dt           = 0.01'
    WRITE(lu_in,'(A)')       "  time_stepper = 'RK4'"
    WRITE(lu_in,'(A)')       '/'
    REWIND(lu_in)
  END SUBROUTINE write_input_deck

END PROGRAM test_landau_fluid_closure
