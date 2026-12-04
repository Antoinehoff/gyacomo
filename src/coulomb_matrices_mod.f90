MODULE coulomb_matrices
!------------------------------------------------------------------------------!
! Drift-kinetic linearized Landau (Coulomb), Sugama, improved Sugama and
! pitch-angle (Lorentz) collision matrices, computed in the code instead of
! being read from COSOlver files.
!
! The Hermite-Laguerre box p <= P, j <= J is mapped exactly onto the
! Legendre-Sonine functions N_lk v^l P_l(xi) L_k^(l+1/2)(v^2) of degree
! l + 2k <= P + 2J, where the linearized operator is block diagonal in l. The
! test part uses the Maxwellian Rosenbluth potentials of species b, the field
! part the multipole Rosenbluth potentials of the perturbation of species b, both
! by Gauss quadrature in v; the Hermite-Laguerre matrix is T B T^T.
!
! Conventions: velocities in v_ta = sqrt(2 T_a/m_a), orthonormal Hermite
! functions H_p/sqrt(2^p p!) and ordinary Laguerre polynomials L_j (the GYACOMO
! moments N^pj), order bar(p,j) = (J+1) p + j + 1, mu = m_a/m_b, tau = T_a/T_b.
! The matrices are per unit nu_ab in the normalization of Frei et al., J. Plasma
! Phys. 87 (2021) (that of COSOlver), so that C_ab = nu_ab (Ctest N_a + Cfield N_b);
! electrons on a fixed ion background then lose momentum at 8/(3 sqrt(pi)) nu_ei.
! The like-species operator is Ctest_aa + Cfield_aa.
!
! Models:  'LD' Landau (exact linearized Coulomb)
!          'SG' Sugama et al. 2009 (test part C^S with the momentum and energy
!               restoring tilt, rank-one field part)
!          'IS' improved Sugama (Sugama et al. 2019): Landau elements in the
!               l = 1, k <= 1 (momentum, heat flux) plane
!          'LR' pitch-angle scattering only (test part, no field part)
!------------------------------------------------------------------------------!
  IMPLICIT NONE
  PRIVATE
  INTEGER,  PARAMETER :: dp = KIND(1.d0)
  REAL(dp), PARAMETER :: PI_ = 3.14159265358979323846264338327950288_dp
  ! The quadrature is per unit GS2 frequency vnewk, nu_D = vnewk [erf - G](x_b)/x_a^3;
  ! the Frei/COSOlver nu_ab is vnewk/2
  REAL(dp), PARAMETER :: NU_NORM = 2._dp

  PUBLIC :: coulomb_pair_matrices, coulomb_transform

CONTAINS

  !----------------------------------------------------------------------------!
  !> Dense (test, field) Hermite-Laguerre matrices of one species pair.
  !! Ctest and Cfield are ((pmax+1)(jmax+1))^2, GYACOMO order and normalization.
  !----------------------------------------------------------------------------!
  SUBROUTINE coulomb_pair_matrices(pmax, jmax, mass_ratio, temperature_ratio, model, Ctest, Cfield)
    INTEGER,          INTENT(IN)  :: pmax, jmax
    REAL(dp),         INTENT(IN)  :: mass_ratio, temperature_ratio
    CHARACTER(len=*), INTENT(IN)  :: model
    REAL(dp),         INTENT(OUT) :: Ctest(:,:), Cfield(:,:)
    REAL(dp), ALLOCATABLE :: T(:,:), Btest(:,:), Bfield(:,:), Ltest(:,:), Lfield(:,:), Lt(:,:)
    INTEGER,  ALLOCATABLE :: labels(:)
    INTEGER :: nhl, nls, first, i, j
    REAL(dp) :: plane_i, plane_j

    IF (mass_ratio .LE. 0._dp .OR. temperature_ratio .LE. 0._dp) &
      ERROR STOP '>> ERROR << coulomb_pair_matrices: mass and temperature ratios must be positive'
    nhl = (pmax+1)*(jmax+1)
    IF (SIZE(Ctest,1) .NE. nhl .OR. SIZE(Ctest,2) .NE. nhl .OR. &
        SIZE(Cfield,1) .NE. nhl .OR. SIZE(Cfield,2) .NE. nhl) &
      ERROR STOP '>> ERROR << coulomb_pair_matrices: wrong matrix shape'
    CALL coulomb_transform(pmax, jmax, T, labels)
    nls = SIZE(labels)

    SELECT CASE (TRIM(model))
    CASE ('LD')
      CALL landau_parts(pmax, jmax, labels, mass_ratio, temperature_ratio, .TRUE., Btest, Bfield)
    CASE ('LR')
      CALL landau_parts(pmax, jmax, labels, mass_ratio, temperature_ratio, .FALSE., Btest, Bfield, &
                        pitch_angle_only=.TRUE.)
      Bfield = 0._dp
    CASE ('SG','IS')
      CALL sugama_parts(pmax, jmax, labels, mass_ratio, temperature_ratio, Btest, Bfield)
      IF (TRIM(model) .EQ. 'IS') THEN
        ! exact Landau elements in the l = 1 (k = 0, 1) momentum / heat flux plane
        CALL landau_parts(pmax, jmax, labels, mass_ratio, temperature_ratio, .TRUE., Ltest, Lfield)
        first = 0
        DO i = 1, nls
          IF (labels(i) .EQ. 1) THEN
            first = i; EXIT
          ENDIF
        ENDDO
        DO j = 1, nls
          plane_j = in_plane(j)
          DO i = 1, nls
            plane_i = in_plane(i)
            Btest(i,j)  = Btest(i,j)  + plane_i*(Ltest(i,j)  - Btest(i,j)) *plane_j
            Bfield(i,j) = Bfield(i,j) + plane_i*(Lfield(i,j) - Bfield(i,j))*plane_j
          ENDDO
        ENDDO
      ENDIF
    CASE DEFAULT
      ERROR STOP '>> ERROR << coulomb_pair_matrices: unknown model (LD, SG, IS, LR)'
    END SELECT

    ALLOCATE(Lt(nhl,nls))
    Lt     = MATMUL(T, Btest)
    Ctest  = NU_NORM*MATMUL(Lt, TRANSPOSE(T))
    Lt     = MATMUL(T, Bfield)
    Cfield = NU_NORM*MATMUL(Lt, TRANSPOSE(T))
  CONTAINS
    REAL(dp) FUNCTION in_plane(i)
      INTEGER, INTENT(IN) :: i
      in_plane = 0._dp
      IF (first .GT. 0) THEN
        IF (i .GE. first .AND. i .LE. first+1 .AND. labels(i) .EQ. 1) in_plane = 1._dp
      ENDIF
    END FUNCTION in_plane
  END SUBROUTINE coulomb_pair_matrices

  !----------------------------------------------------------------------------!
  !> Orthogonal map T(a,b) = <HL_a, LS_b> from the Hermite-Laguerre box to the
  !! Legendre-Sonine functions of total degree <= P + 2J, and the Legendre index
  !! l of each Legendre-Sonine column (l-major, k inside).
  !----------------------------------------------------------------------------!
  SUBROUTINE coulomb_transform(pmax, jmax, T, labels)
    INTEGER,               INTENT(IN)  :: pmax, jmax
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: T(:,:)
    INTEGER,  ALLOCATABLE, INTENT(OUT) :: labels(:)
    INTEGER  :: degree, nq, nls, l, k, count, ib, ip, ij, it, iy, ia, nhl
    REAL(dp), ALLOCATABLE :: tq(:), wt(:), yq(:), wy(:), herm(:), lag(:), lagls(:), solid(:)
    REAL(dp) :: par, perp, r2, weight, norm
    degree = pmax + 2*jmax
    nq  = degree + 2
    nhl = (pmax+1)*(jmax+1)
    nls = 0
    DO l = 0, degree
      nls = nls + (degree-l)/2 + 1
    ENDDO
    ALLOCATE(labels(nls))
    ib = 0
    DO l = 0, degree
      DO k = 0, (degree-l)/2
        ib = ib + 1; labels(ib) = l
      ENDDO
    ENDDO
    ALLOCATE(T(nhl,nls)); T = 0._dp
    ALLOCATE(tq(nq), wt(nq), yq(nq), wy(nq))
    CALL gauss_hermite(nq, tq, wt)
    CALL gauss_laguerre(nq, 0._dp, yq, wy)
    ALLOCATE(herm(0:pmax), lag(0:jmax), solid(0:degree), lagls(0:degree/2))
    DO it = 1, nq
      par = tq(it)
      CALL hermite_values(par, pmax, herm)
      DO iy = 1, nq
        perp = yq(iy)
        weight = wt(it)*wy(iy)/SQRT(PI_)
        CALL laguerre_values(perp, jmax, 0._dp, lag)
        r2 = par**2 + perp
        ! solid harmonics r^l P_l(xi)
        solid(0) = 1._dp
        IF (degree .GE. 1) solid(1) = par
        DO l = 1, degree-1
          solid(l+1) = (REAL(2*l+1,dp)*par*solid(l) - REAL(l,dp)*r2*solid(l-1))/REAL(l+1,dp)
        ENDDO
        ib = 0
        DO l = 0, degree
          count = (degree-l)/2 + 1
          CALL laguerre_values(r2, count-1, REAL(l,dp)+0.5_dp, lagls(0:count-1))
          DO k = 0, count-1
            ib = ib + 1
            norm = sonine_norm(l, k)
            DO ip = 0, pmax
              DO ij = 0, jmax
                ia = (jmax+1)*ip + ij + 1
                T(ia,ib) = T(ia,ib) + weight*herm(ip)*lag(ij)*norm*solid(l)*lagls(k)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDDO
  END SUBROUTINE coulomb_transform

  !----------------------------------------------------------------------------!
  !> Landau pair operator in the Legendre-Sonine blocks.
  !! exact = .false. drops the (1 - T_a/T_b) drift of the test part and skips the
  !! field part: the Sugama test operator C^S.
  !----------------------------------------------------------------------------!
  SUBROUTINE landau_parts(pmax, jmax, labels, mu, tau, exact, Btest, Bfield, pitch_angle_only)
    INTEGER,               INTENT(IN)  :: pmax, jmax, labels(:)
    REAL(dp),              INTENT(IN)  :: mu, tau
    LOGICAL,               INTENT(IN)  :: exact
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: Btest(:,:), Bfield(:,:)
    LOGICAL, OPTIONAL,     INTENT(IN)  :: pitch_angle_only
    INTEGER,  PARAMETER :: NT = 48
    REAL(dp), ALLOCATABLE :: x(:), w(:), v(:), wv(:), dpar(:), dperp(:), drift(:)
    REAL(dp), ALLOCATABLE :: r(:,:), dr(:,:), dpsi(:,:), outer(:), blk(:,:)
    REAL(dp), ALLOCATABLE :: t1(:,:), t2(:,:), t3(:,:), t4(:,:), pert(:,:), src(:,:), pts(:)
    REAL(dp) :: tl(NT), wtl(NT)
    INTEGER,  ALLOCATABLE :: idx(:)
    INTEGER  :: degree, nls, nx, nv, l, count, ix, iv, it, k, q, n
    REAL(dp) :: extent, s, y, chandra, c, span, odd, even, fac, pa_fac
    LOGICAL  :: pa_only

    pa_only = .FALSE.
    IF (PRESENT(pitch_angle_only)) pa_only = pitch_angle_only
    degree = pmax + 2*jmax
    nls    = SIZE(labels)
    extent = SQRT(4._dp*REAL(degree,dp) + 120._dp)
    s      = SQRT(mu/tau)   ! v_tb / v_ta
    CALL composite_gauss(extent, 1._dp, MIN(1._dp, s), x, w)
    nx = SIZE(x)
    ALLOCATE(dpar(nx), dperp(nx), drift(nx), outer(nx))
    DO ix = 1, nx
      y = x(ix)/s
      chandra = chandrasekhar(y)
      dpar(ix)  = 2._dp*chandra/x(ix)
      dperp(ix) = (ERF(y) - chandra)/x(ix)
      drift(ix) = 0._dp
      IF (exact) drift(ix) = 2._dp*chandra*(1._dp - tau)
    ENDDO
    CALL gauss_legendre(NT, tl, wtl)
    tl = 0.5_dp*(tl + 1._dp); wtl = 0.5_dp*wtl
    CALL composite_gauss(s*extent, s, s, v, wv)
    nv = SIZE(v)

    ALLOCATE(Btest(nls,nls), Bfield(nls,nls)); Btest = 0._dp; Bfield = 0._dp
    DO l = 0, degree
      count = (degree-l)/2 + 1
      c = 4._dp*PI_/REAL(2*l+1,dp)
      ALLOCATE(r(count,nx), dr(count,nx), dpsi(count,nx), blk(count,count))
      CALL sonine_radial(x, l, count, 1._dp, r, dr)
      DO ix = 1, nx
        dpsi(:,ix) = dr(:,ix) + x(ix)*r(:,ix)
        outer(ix)  = c*w(ix)*x(ix)**2*PI_**(-1.5_dp)
      ENDDO
      blk = 0._dp
      pa_fac = REAL(l*(l+1),dp)
      DO ix = 1, nx
        DO q = 1, count
          DO k = 1, count
            IF (.NOT. pa_only) THEN
              blk(k,q) = blk(k,q) - outer(ix)*0.5_dp*dpar(ix)*dpsi(k,ix)*dpsi(q,ix) &
                                  + outer(ix)*drift(ix)*dpsi(k,ix)*r(q,ix)
            ENDIF
            blk(k,q) = blk(k,q) - outer(ix)*0.5_dp*dperp(ix)*pa_fac/x(ix)**2*r(k,ix)*r(q,ix)
          ENDDO
        ENDDO
      ENDDO
      ALLOCATE(idx(count))
      n = 0
      DO k = 1, nls
        IF (labels(k) .EQ. l) THEN
          n = n + 1; idx(n) = k
        ENDIF
      ENDDO
      Btest(idx,idx) = blk

      IF (exact) THEN
        ! Rosenbluth multipoles as integrals of bounded kernel ratios
        ALLOCATE(t1(count,nx), t2(count,nx), t3(count,nx), t4(count,nx), src(count,nx))
        ALLOCATE(pts(MAX(NT,nv)), pert(count,MAX(NT,nv)))
        t1 = 0._dp; t2 = 0._dp; t3 = 0._dp; t4 = 0._dp
        DO ix = 1, nx
          span = MIN(x(ix), s*extent)
          pts(1:NT) = span*tl
          CALL perturbed(pts(1:NT), l, count, s, pert(:,1:NT))
          DO it = 1, NT
            fac = (pts(it)/x(ix))**(l+1)*pts(it)*span*wtl(it)
            t1(:,ix) = t1(:,ix) + pert(:,it)*fac
            t2(:,ix) = t2(:,ix) + pert(:,it)*fac*pts(it)**2
          ENDDO
          pts(1:nv) = x(ix) + v
          CALL perturbed(pts(1:nv), l, count, s, pert(:,1:nv))
          DO iv = 1, nv
            fac = (x(ix)/pts(iv))**l*pts(iv)*wv(iv)
            t3(:,ix) = t3(:,ix) + pert(:,iv)*fac
            t4(:,ix) = t4(:,ix) + pert(:,iv)*fac*pts(iv)**2
          ENDDO
        ENDDO
        odd  = 1._dp/REAL(2*l-1,dp)
        even = REAL((l+1)*(l+2),dp)/REAL(2*l+3,dp)
        CALL perturbed(x, l, count, s, src)
        DO ix = 1, nx
          src(:,ix) = 4._dp*PI_*mu*src(:,ix) + c*( &
                -2._dp*(t1(:,ix) + t3(:,ix)) &
                +2._dp*(mu - 1._dp)*(REAL(l,dp)*t3(:,ix) - REAL(l+1,dp)*t1(:,ix)) &
                +2._dp*(even*(t2(:,ix) + x(ix)**2*t3(:,ix)) &
                       - REAL(l*(l-1),dp)*odd*(x(ix)**2*t1(:,ix) + t4(:,ix))))
        ENDDO
        blk = 0._dp
        DO ix = 1, nx
          fac = outer(ix)*EXP(-0.5_dp*x(ix)**2)
          DO q = 1, count
            DO k = 1, count
              blk(k,q) = blk(k,q) + fac*r(k,ix)*src(q,ix)
            ENDDO
          ENDDO
        ENDDO
        Bfield(idx,idx) = blk
        DEALLOCATE(t1, t2, t3, t4, src, pts, pert)
      ENDIF
      DEALLOCATE(r, dr, dpsi, blk, idx)
    ENDDO
  END SUBROUTINE landau_parts

  !----------------------------------------------------------------------------!
  !> Sugama et al. (2009) test and field parts.
  !! C^T = Lambda C^S Lambda with Lambda = 1 + (sqrt(theta_ab) - 1) P on the
  !! momentum (l=1,k=0) and energy (l=0,k=1) functions; the field part is rank one
  !! in each, with weights fixed by exact conservation of the pair sum.
  !----------------------------------------------------------------------------!
  SUBROUTINE sugama_parts(pmax, jmax, labels, mu, tau, Btest, Bfield)
    INTEGER,               INTENT(IN)  :: pmax, jmax, labels(:)
    REAL(dp),              INTENT(IN)  :: mu, tau
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: Btest(:,:), Bfield(:,:)
    REAL(dp), ALLOCATABLE :: back(:,:), dummy(:,:)
    INTEGER  :: modes(2), i, j, m, nls
    REAL(dp) :: weights(2)
    nls = SIZE(labels)
    modes = 0
    DO i = 1, nls
      IF (labels(i) .EQ. 1 .AND. modes(1) .EQ. 0) modes(1) = i
    ENDDO
    IF (COUNT(labels .EQ. 0) .LT. 2 .OR. modes(1) .EQ. 0) &
      ERROR STOP '>> ERROR << Sugama operators need P + 2J >= 2'
    modes(2) = 2  ! (l=0, k=1): labels start with the l = 0 functions
    CALL tilted(mu, tau, Btest)
    CALL tilted(1._dp/mu, 1._dp/tau, back)
    ALLOCATE(Bfield(nls,nls)); Bfield = 0._dp
    weights = (/ tau, SQRT(mu*tau) /)
    DO m = 1, 2
      DO j = 1, nls
        DO i = 1, nls
          Bfield(i,j) = Bfield(i,j) - weights(m)*Btest(i,modes(m))*back(j,modes(m))/Btest(modes(m),modes(m))
        ENDDO
      ENDDO
    ENDDO
  CONTAINS
    SUBROUTINE tilted(mu_, tau_, B)
      REAL(dp), INTENT(IN) :: mu_, tau_
      REAL(dp), ALLOCATABLE, INTENT(OUT) :: B(:,:)
      REAL(dp), ALLOCATABLE :: scale(:)
      REAL(dp) :: chi2
      INTEGER  :: ii, jj
      CALL landau_parts(pmax, jmax, labels, mu_, tau_, .FALSE., B, dummy)
      chi2 = tau_/mu_
      ALLOCATE(scale(nls)); scale = 1._dp
      scale(modes) = SQRT((tau_ + chi2)/(1._dp + chi2))
      DO jj = 1, nls
        DO ii = 1, nls
          B(ii,jj) = scale(ii)*B(ii,jj)*scale(jj)
        ENDDO
      ENDDO
    END SUBROUTINE tilted
  END SUBROUTINE sugama_parts

  !----------------------------------------------------------------------------!
  ! Special functions and quadratures
  !----------------------------------------------------------------------------!
  !> Chandrasekhar function G(y) = (erf y - y erf' y)/(2 y^2), series at small y
  REAL(dp) FUNCTION chandrasekhar(y)
    REAL(dp), INTENT(IN) :: y
    REAL(dp) :: term, y2
    INTEGER  :: n
    IF (y .LT. 0.1_dp) THEN
      ! (2/sqrt(pi)) sum_{n>=1} (-1)^(n+1) n y^(2n-1) / (n! (2n+1))
      y2 = y*y; term = y; chandrasekhar = 0._dp
      DO n = 1, 8
        chandrasekhar = chandrasekhar + term*REAL(n,dp)/REAL(2*n+1,dp)
        term = -term*y2/REAL(n+1,dp)
      ENDDO
      chandrasekhar = 2._dp/SQRT(PI_)*chandrasekhar
    ELSE
      chandrasekhar = (ERF(y) - 2._dp*y*EXP(-y*y)/SQRT(PI_))/(2._dp*y*y)
    ENDIF
  END FUNCTION chandrasekhar

  !> N_lk normalisation of the Legendre-Sonine functions
  REAL(dp) FUNCTION sonine_norm(l, k)
    INTEGER, INTENT(IN) :: l, k
    sonine_norm = EXP(0.5_dp*(0.5_dp*LOG(PI_) + LOG(REAL(2*l+1,dp)) + LOG_GAMMA(REAL(k+1,dp)) &
                              - LOG(2._dp) - LOG_GAMMA(REAL(k+l,dp) + 1.5_dp)))
  END FUNCTION sonine_norm

  !> orthonormal physicists' Hermite functions H_p(x)/sqrt(2^p p!), p = 0..n
  SUBROUTINE hermite_values(x, n, h)
    REAL(dp), INTENT(IN)  :: x
    INTEGER,  INTENT(IN)  :: n
    REAL(dp), INTENT(OUT) :: h(0:n)
    INTEGER :: p
    h(0) = 1._dp
    IF (n .GE. 1) h(1) = SQRT(2._dp)*x
    DO p = 1, n-1
      h(p+1) = SQRT(2._dp/REAL(p+1,dp))*x*h(p) - SQRT(REAL(p,dp)/REAL(p+1,dp))*h(p-1)
    ENDDO
  END SUBROUTINE hermite_values

  !> generalized Laguerre polynomials L_k^(alpha)(y), k = 0..n
  SUBROUTINE laguerre_values(y, n, alpha, lag)
    REAL(dp), INTENT(IN)  :: y, alpha
    INTEGER,  INTENT(IN)  :: n
    REAL(dp), INTENT(OUT) :: lag(0:n)
    INTEGER :: k
    lag(0) = 1._dp
    IF (n .GE. 1) lag(1) = 1._dp + alpha - y
    DO k = 1, n-1
      lag(k+1) = ((REAL(2*k+1,dp) + alpha - y)*lag(k) - (REAL(k,dp) + alpha)*lag(k-1))/REAL(k+1,dp)
    ENDDO
  END SUBROUTINE laguerre_values

  !> N_lk u^l L_k^(l+1/2)(u^2) exp(-u^2/2) and its x derivative, u = x/scale
  SUBROUTINE sonine_radial(x, l, count, scale, val, der)
    REAL(dp), INTENT(IN)  :: x(:), scale
    INTEGER,  INTENT(IN)  :: l, count
    REAL(dp), INTENT(OUT) :: val(:,:), der(:,:)
    REAL(dp) :: lag(0:count), dlag(0:count), u, base, damp, l_over_u, norm(count)
    INTEGER  :: i, k
    DO k = 1, count
      norm(k) = sonine_norm(l, k-1)
    ENDDO
    DO i = 1, SIZE(x)
      u = x(i)/scale
      ! u**l overflows where exp(-u**2/2) has long underflowed: drop u >= 60
      IF (u .GE. 60._dp) THEN
        val(:,i) = 0._dp; der(:,i) = 0._dp; CYCLE
      ENDIF
      base = 1._dp
      IF (l .GT. 0) base = u**l
      damp = EXP(-0.5_dp*u*u)
      CALL laguerre_values(u*u, count, REAL(l,dp)+0.5_dp, lag)
      lag = lag*damp
      dlag(0) = 0._dp
      IF (count .GT. 1) THEN
        CALL laguerre_values(u*u, count-2, REAL(l,dp)+1.5_dp, dlag(1:count-1))
        dlag(1:count-1) = -dlag(1:count-1)*damp
      ENDIF
      l_over_u = 0._dp
      IF (u .GT. 0._dp) l_over_u = REAL(l,dp)/u
      DO k = 1, count
        val(k,i) = norm(k)*base*lag(k-1)
        der(k,i) = norm(k)*base*((l_over_u - u)*lag(k-1) + 2._dp*u*dlag(k-1))/scale
      ENDDO
    ENDDO
  END SUBROUTINE sonine_radial

  !> Maxwellian-weighted Sonine function of species b on a grid in v_ta units
  SUBROUTINE perturbed(pts, l, count, s, out)
    REAL(dp), INTENT(IN)  :: pts(:), s
    INTEGER,  INTENT(IN)  :: l, count
    REAL(dp), INTENT(OUT) :: out(:,:)
    REAL(dp) :: der(count, SIZE(pts))
    INTEGER  :: i
    CALL sonine_radial(pts, l, count, s, out(:,1:SIZE(pts)), der)
    DO i = 1, SIZE(pts)
      out(:,i) = out(:,i)*EXP(-0.5_dp*(pts(i)/s)**2)*PI_**(-1.5_dp)/s**3
    ENDDO
  END SUBROUTINE perturbed

  !> composite 16-point Gauss-Legendre rule on [0, xmax]: geometric panels from
  !! 1e-3 fine up to scale, then panels of width scale
  SUBROUTINE composite_gauss(xmax, scale, fine, x, w)
    REAL(dp), INTENT(IN) :: xmax, scale, fine
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: x(:), w(:)
    INTEGER,  PARAMETER :: NG = 16, NGEO = 20
    REAL(dp) :: nodes(NG), weights(NG), lo, hi
    REAL(dp), ALLOCATABLE :: edges(:)
    INTEGER  :: narange, nedge, i, j, n
    narange = CEILING(xmax/scale - 1.e-12_dp)
    nedge = 1 + (NGEO-1) + narange
    ALLOCATE(edges(nedge))
    edges(1) = 0._dp
    DO i = 0, NGEO-2   ! geomspace(1e-3 fine, scale, 20) without its last point
      edges(2+i) = EXP(LOG(1.e-3_dp*fine) + REAL(i,dp)/REAL(NGEO-1,dp)*(LOG(scale) - LOG(1.e-3_dp*fine)))
    ENDDO
    DO i = 1, narange
      edges(NGEO+i) = scale*REAL(i,dp)
    ENDDO
    CALL gauss_legendre(NG, nodes, weights)
    n = (nedge-1)*NG
    ALLOCATE(x(n), w(n))
    DO i = 1, nedge-1
      lo = edges(i); hi = edges(i+1)
      DO j = 1, NG
        x((i-1)*NG+j) = 0.5_dp*(hi - lo)*nodes(j) + 0.5_dp*(hi + lo)
        w((i-1)*NG+j) = 0.5_dp*(hi - lo)*weights(j)
      ENDDO
    ENDDO
  END SUBROUTINE composite_gauss

  !> Gauss-Legendre nodes and weights on [-1,1] (Newton on the recurrence)
  SUBROUTINE gauss_legendre(n, x, w)
    INTEGER,  INTENT(IN)  :: n
    REAL(dp), INTENT(OUT) :: x(n), w(n)
    INTEGER  :: i, j, it
    REAL(dp) :: z, z1, p1, p2, p3, pp
    DO i = 1, (n+1)/2
      z = COS(PI_*(REAL(i,dp) - 0.25_dp)/(REAL(n,dp) + 0.5_dp))
      DO it = 1, 100
        p1 = 1._dp; p2 = 0._dp
        DO j = 1, n
          p3 = p2; p2 = p1
          p1 = ((2._dp*REAL(j,dp) - 1._dp)*z*p2 - (REAL(j,dp) - 1._dp)*p3)/REAL(j,dp)
        ENDDO
        pp = REAL(n,dp)*(z*p1 - p2)/(z*z - 1._dp)
        z1 = z; z = z1 - p1/pp
        IF (ABS(z - z1) .LT. 1.e-15_dp) EXIT
      ENDDO
      x(i) = -z; x(n+1-i) = z
      w(i) = 2._dp/((1._dp - z*z)*pp*pp); w(n+1-i) = w(i)
    ENDDO
  END SUBROUTINE gauss_legendre

  !> Gauss-Hermite nodes and weights for the weight exp(-x^2) (Newton on the
  !! orthonormal recurrence; Numerical Recipes gauher), ascending
  SUBROUTINE gauss_hermite(n, x, w)
    INTEGER,  INTENT(IN)  :: n
    REAL(dp), INTENT(OUT) :: x(n), w(n)
    REAL(dp), PARAMETER :: PIM4 = 0.7511255444649425_dp ! pi^(-1/4)
    INTEGER  :: i, j, it, m
    REAL(dp) :: z, z1, p1, p2, p3, pp, xs(n), ws(n)
    m = (n+1)/2
    DO i = 1, m
      IF (i .EQ. 1) THEN
        z = SQRT(REAL(2*n+1,dp)) - 1.85575_dp*REAL(2*n+1,dp)**(-0.16667_dp)
      ELSEIF (i .EQ. 2) THEN
        z = z - 1.14_dp*REAL(n,dp)**0.426_dp/z
      ELSEIF (i .EQ. 3) THEN
        z = 1.86_dp*z - 0.86_dp*xs(1)
      ELSEIF (i .EQ. 4) THEN
        z = 1.91_dp*z - 0.91_dp*xs(2)
      ELSE
        z = 2._dp*z - xs(i-2)
      ENDIF
      DO it = 1, 200
        p1 = PIM4; p2 = 0._dp
        DO j = 1, n
          p3 = p2; p2 = p1
          p1 = z*SQRT(2._dp/REAL(j,dp))*p2 - SQRT(REAL(j-1,dp)/REAL(j,dp))*p3
        ENDDO
        pp = SQRT(2._dp*REAL(n,dp))*p2
        z1 = z; z = z1 - p1/pp
        IF (ABS(z - z1) .LT. 1.e-15_dp*MAX(1._dp,ABS(z))) EXIT
      ENDDO
      xs(i) = z; ws(i) = 2._dp/(pp*pp)
    ENDDO
    DO i = 1, m
      x(n+1-i) =  xs(i); w(n+1-i) = ws(i)
      x(i)     = -xs(i); w(i)     = ws(i)
    ENDDO
  END SUBROUTINE gauss_hermite

  !> Gauss-Laguerre nodes and weights for x^alpha exp(-x) (Numerical Recipes
  !! gaulag), ascending
  SUBROUTINE gauss_laguerre(n, alpha, x, w)
    INTEGER,  INTENT(IN)  :: n
    REAL(dp), INTENT(IN)  :: alpha
    REAL(dp), INTENT(OUT) :: x(n), w(n)
    INTEGER  :: i, j, it
    REAL(dp) :: z, z1, p1, p2, p3, pp, ai
    z = 0._dp
    DO i = 1, n
      IF (i .EQ. 1) THEN
        z = (1._dp + alpha)*(3._dp + 0.92_dp*alpha)/(1._dp + 2.4_dp*REAL(n,dp) + 1.8_dp*alpha)
      ELSEIF (i .EQ. 2) THEN
        z = z + (15._dp + 6.25_dp*alpha)/(1._dp + 0.9_dp*alpha + 2.5_dp*REAL(n,dp))
      ELSE
        ai = REAL(i-2,dp)
        z = z + ((1._dp + 2.55_dp*ai)/(1.9_dp*ai) + 1.26_dp*ai*alpha/(1._dp + 3.5_dp*ai)) &
                *(z - x(i-2))/(1._dp + 0.3_dp*alpha)
      ENDIF
      DO it = 1, 200
        p1 = 1._dp; p2 = 0._dp
        DO j = 1, n
          p3 = p2; p2 = p1
          p1 = ((REAL(2*j-1,dp) + alpha - z)*p2 - (REAL(j-1,dp) + alpha)*p3)/REAL(j,dp)
        ENDDO
        pp = (REAL(n,dp)*p1 - (REAL(n,dp) + alpha)*p2)/z
        z1 = z; z = z1 - p1/pp
        IF (ABS(z - z1) .LT. 1.e-15_dp*MAX(1._dp,ABS(z))) EXIT
      ENDDO
      x(i) = z
      w(i) = -EXP(LOG_GAMMA(alpha + REAL(n,dp)) - LOG_GAMMA(REAL(n,dp)))/(pp*REAL(n,dp)*p2)
    ENDDO
  END SUBROUTINE gauss_laguerre

END MODULE coulomb_matrices
