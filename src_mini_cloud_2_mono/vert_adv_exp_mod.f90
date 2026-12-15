module vert_adv_exp_mod
  use, intrinsic :: iso_fortran_env
  implicit none
  integer, parameter :: dp = REAL64

  ! Numerics (match Python-translated version)
  real(dp), parameter :: TINY  = 1.0e-30_dp      ! denom guard
  real(dp), parameter :: TINY_SLOPE = 1.0e-300_dp ! Avoid division by zero
  real(dp), parameter :: QMIN  = 1.0e-99_dp      ! positivity floor
  real(dp), parameter :: CFL   = 0.85_dp         ! SSPRK(3,3)

  private
  public :: vert_adv_exp

contains

  subroutine vert_adv_exp(nlay, nlev, t_end, mu, grav_in, Tl, pl_in, pe_in, vf, nq, q)
    ! Multi-tracer advection with per-tracer velocities vf(nlay,nq).
    ! Downward/positive flow only (A >= 0). Shared dt for all tracers (min over tracers).
    !
    ! Inputs:
    !   nlay, nlev=nlay+1
    !   t_end [s]
    !   mu(nlay) [g/mol], grav_in [m/s^2], Tl(nlay) [K], pl_in(nlay) [Pa], pe_in(nlev) [Pa]
    !   vf(nlay, nq) [cm/s]  -- tracer-specific settling/advection velocity
    !   nq: number of tracers
    ! InOut:
    !   q(nlay,nq): mixing ratios (cell-avg)
    implicit none
    integer, intent(in)            :: nlay, nlev, nq
    real(dp), intent(in)           :: t_end, grav_in
    real(dp), intent(in)           :: Tl(nlay), pl_in(nlay), mu(nlay), pe_in(nlev)
    real(dp), intent(in)           :: vf(nlay, nq)
    real(dp), intent(inout)        :: q(nlay, nq)

    ! geometry/state
    real(dp), allocatable :: alte(:), altm(:), dz(:), dzm(:)
    real(dp), allocatable :: pl(:), pe(:), rho(:), rho_e(:)

    ! per-tracer face velocities/fluxes
    real(dp), allocatable :: v_e(:,:), A(:,:)

    ! time integration buffers
    real(dp), allocatable :: q1(:,:), q2(:,:), rhs(:)
    real(dp), allocatable :: sigma(:), wR_face(:), F(:)

    ! scalars
    integer :: i, k, n
    real(dp) :: R_gas, grav, t, dt, dt_max, remaining, num, den
    real(dp) :: q_top, T_TOL

    q_top = 0.0_dp
    R_gas = 8.31446261815324e7_dp      ! erg/mol/K
    grav  = 100.0_dp * grav_in         ! cm/s^2
    T_TOL = 100.0_dp*epsilon(1.0_dp) * max(1.0_dp, abs(t_end))

    ! ---- allocate ----
    allocate(alte(nlev), altm(nlay), dz(nlay), dzm(nlay-1))
    allocate(pl(nlay), pe(nlev), rho(nlay), rho_e(nlev))
    allocate(v_e(nlev,nq), A(nlev,nq))
    allocate(q1(nlay,nq), q2(nlay,nq), rhs(nlay))
    allocate(sigma(nlay), wR_face(nlay), F(nlev))

    ! ---- hydrostatic altitudes (Pa -> dyn/cm^2) ----
    pl = 10.0_dp * pl_in
    pe = 10.0_dp * pe_in

    alte(nlev) = 0.0_dp
    do k = nlev-1, 1, -1
      alte(k) = alte(k+1) + (R_gas*Tl(k))/(mu(k)*grav) * log(pe(k+1)/pe(k))
    end do

    do i = 1, nlay
      dz(i)   = alte(i) - alte(i+1)
      altm(i) = 0.5_dp*(alte(i) + alte(i+1))
    end do

    do i = 1, nlay-1
      dzm(i) = altm(i) - altm(i+1)
    end do

    ! ---- densities at centres and faces ----
    rho(:) = pl(:) / ((R_gas / mu(:)) * Tl(:))
    rho_e(1) = rho(1)
    do k = 2, nlay
      rho_e(k) = 0.5_dp*(rho(k-1) + rho(k))
    end do
    rho_e(nlev) = rho(nlay)

    ! ---- per-tracer face velocities from vf and face mass fluxes ----
    do n = 1, nq
      v_e(1,n) = vf(1,n)
      do i = 1, nlay-1
        v_e(i+1,n) = 0.5_dp*(vf(i,n) + vf(i+1,n))
      end do
      v_e(nlev,n) = vf(nlay,n)

      do k = 1, nlev
        A(k,n) = rho_e(k) * v_e(k,n)
      end do
    end do

    ! ---- time integration loop (shared dt for all tracers) ----
    t = 0.0_dp
    do while (t < t_end - T_TOL)

      ! CFL restriction: take minimum over all outflow faces and tracers.
      dt_max = t_end - t
      do n = 1, nq
        do k = 2, nlev
          num = rho(k-1) * dz(k-1)
          den = A(k,n) + TINY
          if (den > 0.0_dp) dt_max = min(dt_max, CFL * num / den)
        end do
      end do

      ! Stop if the timestep is zero or NaN
      if (.not. (dt_max > 0.0_dp)) error stop 'vert_adv_exp: non-positive or NaN time step'

      remaining = t_end - t
      dt = min(dt_max, remaining)
      if (dt <= 0.0_dp) exit

      ! ===== Stage 1: q1 = q + dt*L(q) for ALL tracers =====
      do n = 1, nq
        call adv_rhs_muscl_down_nugrid(nlay, nlev, dz, dzm, rho, rho_e, v_e(:,n), q(:,n), q_top, &
                                       sigma, wR_face, F, rhs)
        do i = 1, nlay
          q1(i,n) = q(i,n) + dt*rhs(i)
          if (q1(i,n) < QMIN) q1(i,n) = QMIN
        end do
      end do

      ! ===== Stage 2: q2 = 3/4 q + 1/4 (q1 + dt*L(q1)) =====
      do n = 1, nq
        call adv_rhs_muscl_down_nugrid(nlay, nlev, dz, dzm, rho, rho_e, v_e(:,n), q1(:,n), q_top, &
                                       sigma, wR_face, F, rhs)
        do i = 1, nlay
          q2(i,n) = 0.75_dp*q(i,n) + 0.25_dp*( q1(i,n) + dt*rhs(i) )
          if (q2(i,n) < QMIN) q2(i,n) = QMIN
        end do
      end do

      ! ===== Stage 3: q = 1/3 q + 2/3 (q2 + dt*L(q2)) =====
      do n = 1, nq
        call adv_rhs_muscl_down_nugrid(nlay, nlev, dz, dzm, rho, rho_e, v_e(:,n), q2(:,n), q_top, &
                                       sigma, wR_face, F, rhs)
        do i = 1, nlay
          q(i,n) = (1.0_dp/3.0_dp)*q(i,n) + (2.0_dp/3.0_dp)*( q2(i,n) + dt*rhs(i) )
          if (q(i,n) < QMIN) q(i,n) = QMIN
        end do
      end do

      t = t + dt
    end do

    ! ---- cleanup ----
    deallocate(alte, altm, dz, dzm, pl, pe, rho, rho_e, v_e, A)
    deallocate(q1, q2, rhs, sigma, wR_face, F)
  end subroutine vert_adv_exp


  ! ----- RHS: non-uniform MUSCL (downward flow, v_e >= 0) -----
  ! Reconstruct the column density rho*q
  subroutine adv_rhs_muscl_down_nugrid(nlay, nlev, dz, dzm, rho, rho_e, v_e, q, q_top, &
                                       sigma, wR_face, F, rhs)
    implicit none
    integer, intent(in) :: nlay, nlev
    real(dp), intent(in) :: dz(nlay), dzm(nlay-1), rho(nlay), rho_e(nlev), v_e(nlev)
    real(dp), intent(in) :: q(nlay), q_top
    real(dp), intent(inout) :: sigma(nlay), wR_face(nlay), F(nlev)
    real(dp), intent(out) :: rhs(nlay)

    integer :: i, k
    real(dp) :: gL, gR, r, gL_top, r1
    real(dp) :: mmax, mmin, w_top
    real(dp) :: w(nlay)

    sigma(:)   = 0.0_dp
    wR_face(:) = 0.0_dp
    F(:)       = 0.0_dp

    ! column density at cell centres and at the top boundary
    w(:)  = rho(:)*q(:)
    w_top = rho_e(1)*q_top

    ! interior slopes
    do i = 2, nlay-1
      gL = (w(i)   - w(i-1)) / (dzm(i-1) + TINY)
      gR = (w(i+1) - w(i)  ) / (dzm(i)   + TINY)
      r  = gL / sign(max(abs(gR), TINY_SLOPE), gR)
      sigma(i) = koren_phi(r) * gR
    end do

    ! top boundary-aware slope
    gL_top = (w(1) - w_top) / (0.5_dp*dz(1) + TINY)
    if (nlay > 1) then
      gR  = (w(2) - w(1)) / (dzm(1) + TINY)
      r1  = gL_top / sign(max(abs(gR), TINY_SLOPE), gR)
      sigma(1) = koren_phi(r1) * gR
    else
      sigma(1) = gL_top
    end if

    ! lower-face reconstructions
    do i = 1, nlay-1
      wR_face(i) = w(i) + 0.5_dp*dz(i)*sigma(i)
    end do
    wR_face(nlay) = w(nlay)

    ! Clamp reconstructed interior face states between adjacent cell extrema.
    do i = 1, nlay-1
      mmax = max(w(i), w(i+1))
      mmin = min(w(i), w(i+1))
      if (wR_face(i) > mmax) wR_face(i) = mmax
      if (wR_face(i) < mmin) wR_face(i) = mmin
    end do

    ! upwind fluxes for v_e >= 0
    F(1) = v_e(1) * w_top
    do k = 2, nlev
      F(k) = v_e(k) * wR_face(k-1)
    end do

    ! conservative RHS for q (cell mass rho*dz)
    do i = 1, nlay
      rhs(i) = - (F(i+1) - F(i)) / (rho(i)*dz(i) + TINY)
    end do
  end subroutine adv_rhs_muscl_down_nugrid

  pure real(dp) function koren_phi(r) result(phi)
    implicit none
    real(dp), intent(in) :: r
    phi = max( 0.0_dp, min( min( 2.0_dp*r, (1.0_dp + 2.0_dp*r)/3.0_dp ), 2.0_dp ) )
  end function koren_phi

end module vert_adv_exp_mod
