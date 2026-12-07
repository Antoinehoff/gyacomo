PROGRAM test_coulomb_matrices
  ! Verifies the drift-kinetic Landau / Sugama / improved Sugama / pitch-angle
  ! collision matrices that coulomb_matrices builds in the code.
  !
  !  * against reference matrices (unit/fixtures/coulomb_matrices_ref.txt,
  !    written by the standalone NumPy/SciPy implementation
  !    unit/coulomb_matrices_reference.py), for like-species, electron-ion,
  !    ion-electron and unequal temperature pairs, up to (P,J) = (10,5);
  !  * the conservation laws of the like-species operators (density, momentum and
  !    energy rows vanish), their symmetry (self-adjointness) and the sign of the
  !    diagonal;
  !  * the Lorentz limit of the electron-ion test part: momentum loss rate
  !    8/(3 sqrt(pi)) nu_ei;
  !  * the conservation of particles and energy, and the loss of momentum, of the
  !    pitch-angle operator.
  USE prec_const,       ONLY: xp
  USE coulomb_matrices, ONLY: coulomb_pair_matrices
  USE test_harness
  IMPLICIT NONE
  INTEGER,  PARAMETER :: dp = KIND(1.d0)
  CHARACTER(len=*), PARAMETER :: fixture = __GYACDIR__//'/unit/fixtures/coulomb_matrices_ref.txt'
  REAL(dp), PARAMETER :: PI_ = 3.14159265358979323846264338327950288_dp
  REAL(dp), ALLOCATABLE :: Ct(:,:), Cf(:,:), Rt(:,:), Rf(:,:), C(:,:)
  REAL(dp) :: mu, tau, scal, err
  INTEGER  :: ncase, icase, pmax, jmax, n, i, u
  CHARACTER(len=2)  :: model
  CHARACTER(len=96) :: label
  CHARACTER(len=2), PARAMETER :: like_models(4) = (/'LD','SG','IS','LR'/)

  CALL start_suite('coulomb_matrices')

  !---------------------------------------------------------- against reference
  CALL section('pair matrices against the reference')
  OPEN(newunit=u, file=fixture, status='old', action='read')
  READ(u,*) ncase
  DO icase = 1, ncase
    READ(u,*) model, pmax, jmax, mu, tau
    n = (pmax+1)*(jmax+1)
    ALLOCATE(Ct(n,n), Cf(n,n), Rt(n,n), Rf(n,n))
    DO i = 1, n
      READ(u,*) Rt(i,:)
    ENDDO
    DO i = 1, n
      READ(u,*) Rf(i,:)
    ENDDO
    CALL coulomb_pair_matrices(pmax, jmax, mu, tau, model, Ct, Cf)
    scal = MAXVAL(ABS(Rt))
    err  = MAXVAL(ABS(Ct - Rt))/scal
    WRITE(label,'(a,a,i0,a,i0,a,es9.2,a,es9.2,a)') model,' (',pmax,',',jmax,') mu=',mu,' tau=',tau,' test'
    CALL check_real(TRIM(label), REAL(err,xp), 0._xp, REAL(1.e-10_dp,xp))
    scal = MAX(MAXVAL(ABS(Rf)), 1.e-300_dp)
    err  = MAXVAL(ABS(Cf - Rf))/scal
    WRITE(label,'(a,a,i0,a,i0,a,es9.2,a,es9.2,a)') model,' (',pmax,',',jmax,') mu=',mu,' tau=',tau,' field'
    CALL check_real(TRIM(label), REAL(err,xp), 0._xp, REAL(1.e-10_dp,xp))
    DEALLOCATE(Ct, Cf, Rt, Rf)
  ENDDO
  CLOSE(u)

  !-------------------------------------------------- like-species properties
  pmax = 6; jmax = 3; n = (pmax+1)*(jmax+1)
  ALLOCATE(Ct(n,n), Cf(n,n), C(n,n))
  DO i = 1, SIZE(like_models)
    model = like_models(i)
    CALL section('like-species '//model)
    CALL coulomb_pair_matrices(pmax, jmax, 1._dp, 1._dp, model, Ct, Cf)
    C = Ct + Cf
    scal = MAXVAL(ABS(C))
    CALL check('density row vanishes', MAXVAL(ABS(C(bar(0,0),:))) .LT. 1.e-11_dp*scal)
    ! energy = sqrt(2)/2 N20 + 3/2 N00 - N01
    CALL check('energy row vanishes', &
      MAXVAL(ABS(SQRT(2._dp)/2._dp*C(bar(2,0),:) - C(bar(0,1),:))) .LT. 1.e-11_dp*scal)
    IF (model .EQ. 'LR') THEN
      CALL check('momentum is damped', C(bar(1,0),bar(1,0)) .LT. -1.e-3_dp)
    ELSE
      CALL check('momentum row vanishes', MAXVAL(ABS(C(bar(1,0),:))) .LT. 1.e-11_dp*scal)
    ENDIF
    CALL check('symmetric (self-adjoint)', MAXVAL(ABS(C - TRANSPOSE(C))) .LT. 1.e-11_dp*scal)
    CALL check('diagonal <= 0', MAXVAL((/(C(n-i+1,n-i+1), i=1,n)/)) .LE. 1.e-12_dp*scal)
  ENDDO
  DEALLOCATE(Ct, Cf, C)

  !------------------------------------------------------------- Lorentz limit
  CALL section('Lorentz limit of the electron-ion test part')
  pmax = 4; jmax = 2; n = (pmax+1)*(jmax+1)
  ALLOCATE(Ct(n,n), Cf(n,n))
  CALL coulomb_pair_matrices(pmax, jmax, 1.e-10_dp, 1._dp, 'LD', Ct, Cf)
  CALL check_real('C_10,10 = -8/(3 sqrt(pi))', REAL(Ct(bar(1,0),bar(1,0)),xp), &
                  REAL(-8._dp/(3._dp*SQRT(PI_)),xp), REAL(1.e-4_dp,xp))
  CALL check('field part vanishes', MAXVAL(ABS(Cf)) .LT. 1.e-3_dp)
  DEALLOCATE(Ct, Cf)

  CALL finish_suite

CONTAINS
  INTEGER FUNCTION bar(p, j)
    INTEGER, INTENT(IN) :: p, j
    bar = (jmax+1)*p + j + 1
  END FUNCTION bar
END PROGRAM test_coulomb_matrices
