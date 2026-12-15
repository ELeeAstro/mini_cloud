module vert_adv_csl_mass_mod
  use, intrinsic :: iso_fortran_env, only : real64
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  implicit none

  integer, parameter :: dp = real64
  real(dp), parameter :: R_GAS = 8.31446261815324e7_dp
  real(dp), parameter :: TINY_W = tiny(1.0_dp)
  ! Floor for the face mass flux [g cm-2 s-1]
  real(dp), parameter :: W_FLOOR = 1.0e-200_dp
  ! Maximum face flux ratio for the linear reconstruction
  real(dp), parameter :: W_RATIO_MAX = 10.0_dp

  integer, parameter, public :: CSLM_OK = 0
  integer, parameter, public :: CSLM_WARN_Q_CLIPPED = 1
  integer, parameter, public :: CSLM_WARN_V_CLIPPED = 2
  integer, parameter, public :: CSLM_ERR_DIMENSIONS = -1
  integer, parameter, public :: CSLM_ERR_TIMESTEP = -2
  integer, parameter, public :: CSLM_ERR_GRID = -3
  integer, parameter, public :: CSLM_ERR_TRAJECTORY = -4
  integer, parameter, public :: CSLM_ERR_REMAP = -5
  integer, parameter, public :: CSLM_ERR_CONSERVATION = -6
  integer, parameter, public :: CSLM_ERR_NONFINITE = -7

  private
  public :: vert_adv_csl_mass

contains

  subroutine vert_adv_csl_mass(nlay, nlev, t_end, mu, grav_in, Tl, pl_in, pe_in, vf, nq, q, &
                          mass_out, mass_clipped, courant_max, ierr)
    !! Conservative semi-Lagrangian transport for downward settling in the
    !! hydrostatic column-mass coordinate m=(p-p_top)/g.
    !!
    !! The cell-integrated conserved quantity is dm*q, where hydrostatic layer
    !! mass dm=(p_bottom-p_top)/g is calculated directly from pressure edges.
    !! Arrival-cell faces are traced backwards through a frozen,
    !! piecewise-linear mass-flux field W=rho*v.  The old tracer mass between
    !! adjacent departure faces is remapped using a monotonically limited
    !! linear reconstruction.
    !!
    !! The remap uses the travel-time coordinate dtau = dm/W, with the limiter
    !! acting on the flux W*q.
    !!
    !! The top boundary has zero tracer inflow.  Tracer crossing the bottom
    !! boundary is removed and, when requested, returned in mass_out.
    !! mass_out and mass_clipped have column-mass units (dm*q).  vf is in
    !! cm s-1 and positive velocity points downward.  ierr is zero on success,
    !! a bit mask of CSLM_WARN_* values for recoverable clipping, or a negative
    !! CSLM_ERR_* value for a fatal input/remapping error.
    implicit none

    integer, intent(in) :: nlay, nlev, nq
    real(dp), intent(in) :: t_end, grav_in
    real(dp), intent(in) :: mu(nlay), Tl(nlay), pl_in(nlay), pe_in(nlev)
    real(dp), intent(in) :: vf(nlay, nq)
    real(dp), intent(inout) :: q(nlay, nq)
    real(dp), intent(out), optional :: mass_out(nq)
    real(dp), intent(out), optional :: mass_clipped(nq)
    real(dp), intent(out), optional :: courant_max
    integer, intent(out), optional :: ierr

    real(dp) :: pe(nlev), pl(nlay), rho(nlay), dm(nlay)
    real(dp) :: wcell(nlay), wface(nlev)
    real(dp) :: slope(nlay), prefix(nlev), q_new(nlay)
    real(dp) :: cell_mass, old_mass, new_mass, grav, mass_tol
    real(dp) :: clipped_mass, tracer_courant
    real(dp) :: dtau(nlay), fbar(nlay), cum_dep(nlev), w_top(nlay), w_bot(nlay)
    integer :: status
    integer :: i, k, n

    status = CSLM_OK
    if (present(mass_out)) mass_out = 0.0_dp
    if (present(mass_clipped)) mass_clipped = 0.0_dp
    if (present(courant_max)) courant_max = 0.0_dp
    if (present(ierr)) ierr = CSLM_OK

    if (nlev /= nlay + 1 .or. nlay < 1 .or. nq < 1) then
      if (present(ierr)) then
        ierr = CSLM_ERR_DIMENSIONS
        return
      end if
      error stop 'vert_adv_csl_mass: invalid dimensions'
    end if
    if (.not. ieee_is_finite(t_end) .or. t_end < 0.0_dp) then
      if (present(ierr)) then
        ierr = CSLM_ERR_TIMESTEP
        return
      end if
      error stop 'vert_adv_csl_mass: t_end must be non-negative'
    end if
    if (any(.not. ieee_is_finite(mu)) .or. any(.not. ieee_is_finite(Tl)) .or. &
        any(.not. ieee_is_finite(pl_in)) .or. any(.not. ieee_is_finite(pe_in)) .or. &
        .not. ieee_is_finite(grav_in) .or. &
        any(mu <= 0.0_dp) .or. any(Tl <= 0.0_dp) .or. any(pl_in <= 0.0_dp) .or. &
        any(pe_in <= 0.0_dp) .or. grav_in <= 0.0_dp .or. &
        any(pe_in(2:nlev) <= pe_in(1:nlay))) then
      if (present(ierr)) then
        ierr = CSLM_ERR_GRID
        return
      end if
      error stop 'vert_adv_csl_mass: invalid thermodynamic state or pressure grid'
    end if
    if (t_end <= 0.0_dp) return

    grav = 100.0_dp * grav_in       ! m s-2 -> cm s-2
    pe = 10.0_dp * pe_in            ! Pa -> dyn cm-2
    pl = 10.0_dp * pl_in            ! Pa -> dyn cm-2

    ! Downward hydrostatic column-mass coordinate.  dm has units g cm-2.
    do i = 1, nlay
      dm(i) = (pe(i+1) - pe(i))/grav
      rho(i) = pl(i)/((R_GAS/mu(i))*Tl(i))
      if (.not. ieee_is_finite(dm(i)) .or. dm(i) <= 0.0_dp .or. &
          .not. ieee_is_finite(rho(i)) .or. rho(i) <= 0.0_dp) then
        if (present(ierr)) then
          ierr = CSLM_ERR_GRID
          return
        end if
        error stop 'vert_adv_csl_mass: invalid layer mass or density'
      end if
    end do

    do n = 1, nq
      if (any(.not. ieee_is_finite(q(:,n))) .or. &
          any(.not. ieee_is_finite(vf(:,n)))) then
        if (present(ierr)) then
          ierr = CSLM_ERR_NONFINITE
          return
        end if
        error stop 'vert_adv_csl_mass: non-finite tracer or velocity'
      end if

      clipped_mass = sum(max(-q(:,n), 0.0_dp)*dm)
      if (clipped_mass > 0.0_dp) then
        q(:,n) = max(q(:,n), 0.0_dp)
        status = ior(status, CSLM_WARN_Q_CLIPPED)
      end if
      if (present(mass_clipped)) mass_clipped(n) = clipped_mass

      if (any(vf(:,n) < 0.0_dp)) status = ior(status, CSLM_WARN_V_CLIPPED)

      ! Interpolate W=rho*v itself.  This is important for Epstein settling:
      ! when v is proportional to 1/rho, a constant W remains exactly
      ! constant at every face.
      wcell = rho*max(0.0_dp, vf(:,n))
      wface(1) = wcell(1)
      do k = 2, nlay
        wface(k) = 0.5_dp*(wcell(k-1) + wcell(k))
      end do
      wface(nlev) = wcell(nlay)

      tracer_courant = 0.0_dp
      do i = 1, nlay
        tracer_courant = max(tracer_courant, &
                             max(wface(i), wface(i+1))*t_end/dm(i))
      end do
      if (present(courant_max)) courant_max = max(courant_max, tracer_courant)

      prefix(1) = 0.0_dp
      do i = 1, nlay
        prefix(i+1) = prefix(i) + dm(i)*q(i,n)
      end do
      old_mass = prefix(nlev)
      mass_tol = 100.0_dp*epsilon(1.0_dp)*max(old_mass, tiny(1.0_dp))

      ! Travel time across each cell
      do i = 1, nlay
        w_top(i) = max(wface(i), W_FLOOR)
        w_bot(i) = max(wface(i+1), W_FLOOR)
        dtau(i) = cell_travel_time(dm(i), w_top(i), w_bot(i))
        fbar(i) = q(i,n)*dm(i)/dtau(i)
      end do
      call limited_slopes_local(nlay, dtau, fbar, slope)
      do k = 1, nlev
        cum_dep(k) = mass_above_departure(k, t_end, nlay, dm, w_top, w_bot, q(:,n), &
                                          dtau, fbar, slope, prefix)
      end do

      new_mass = 0.0_dp
      do i = 1, nlay
        cell_mass = cum_dep(i+1) - cum_dep(i)

        if (cell_mass < -mass_tol) then
          if (present(ierr)) then
            ierr = CSLM_ERR_REMAP
            return
          end if
          error stop 'vert_adv_csl_mass: negative remapped cell mass'
        end if
        ! The reconstruction and ordered departure points are positive by
        ! construction.  max only removes round-off-sized negative values.
        cell_mass = max(0.0_dp, cell_mass)
        q_new(i) = cell_mass/dm(i)
        new_mass = new_mass + cell_mass
      end do

      if (new_mass > old_mass + mass_tol) then
        if (present(ierr)) then
          ierr = CSLM_ERR_CONSERVATION
          return
        end if
        error stop 'vert_adv_csl_mass: total tracer mass increased'
      end if
      q(:,n) = q_new
      if (present(mass_out)) mass_out(n) = max(0.0_dp, old_mass - new_mass)
    end do

    if (present(ierr)) ierr = status

  end subroutine vert_adv_csl_mass


  pure function cell_travel_time(dm, w1, w2) result(dtau)
    !! Travel time across a cell with linear W
    implicit none
    real(dp), intent(in) :: dm, w1, w2
    real(dp) :: dtau, r

    r = (w2 - w1)/w1
    if (abs(r) < 1.0e-4_dp) then
      ! Series expansion for small r
      dtau = dm/w1*(1.0_dp - r/2.0_dp + r**2/3.0_dp - r**3/4.0_dp)
    else
      dtau = dm*log(w2/w1)/(w2 - w1)
    end if
  end function cell_travel_time


  pure subroutine limited_slopes_local(nlay, dtau, fbar, slope)
    !! MC limited slopes of the cell-mean flux
    implicit none
    integer, intent(in) :: nlay
    real(dp), intent(in) :: dtau(nlay), fbar(nlay)
    real(dp), intent(out) :: slope(nlay)

    real(dp) :: dl, dc, dr, mc_slope, fmin, fmax, slope_bound
    integer :: i

    slope = 0.0_dp
    do i = 2, nlay-1
      dl = (fbar(i) - fbar(i-1))/(0.5_dp*(dtau(i-1) + dtau(i)))
      dc = (fbar(i+1) - fbar(i-1))/(0.5_dp*dtau(i-1) + dtau(i) + 0.5_dp*dtau(i+1))
      dr = (fbar(i+1) - fbar(i))/(0.5_dp*(dtau(i) + dtau(i+1)))
      mc_slope = minmod3(2.0_dp*dl, dc, 2.0_dp*dr)
      fmin = min(fbar(i-1), fbar(i), fbar(i+1))
      fmax = max(fbar(i-1), fbar(i), fbar(i+1))
      slope_bound = min(fmax - fbar(i), fbar(i) - fmin)/(0.5_dp*dtau(i))
      slope(i) = sign(min(abs(mc_slope), max(0.0_dp, slope_bound)), mc_slope)
    end do
  end subroutine limited_slopes_local


  pure function mass_above_departure(iface, dt, nlay, dm, w_top, w_bot, q, &
                                     dtau, fbar, slope, prefix) result(mass)
    !! Tracer mass crossing face iface in time dt
    implicit none
    integer, intent(in) :: iface, nlay
    real(dp), intent(in) :: dt, dm(nlay), w_top(nlay), w_bot(nlay), q(nlay)
    real(dp), intent(in) :: dtau(nlay), fbar(nlay), slope(nlay), prefix(nlay+1)
    real(dp) :: mass

    real(dp) :: s, off, h, g, w_dep, m_off
    integer :: j

    s = dt
    j = iface - 1
    do while (j >= 1)
      if (s <= dtau(j)) exit
      s = s - dtau(j)
      j = j - 1
    end do
    if (j < 1) then
      mass = 0.0_dp          ! departure point above the model top: no inflow
      return
    end if
    if (s <= 0.0_dp) then
      mass = prefix(j+1)
      return
    end if

    ! Departure point is in cell j
    if (max(w_top(j), w_bot(j)) > W_RATIO_MAX*min(w_top(j), w_bot(j))) then
      ! Strongly varying W, use uniform q
      g = (w_bot(j) - w_top(j))/dm(j)
      w_dep = w_bot(j)*exp(-g*s)
      m_off = min(dm(j), max(0.0_dp, (w_dep - w_top(j))/g))   ! distance from the top edge
      mass = prefix(j) + q(j)*m_off
      mass = min(prefix(j+1), max(prefix(j), mass))
      return
    end if
    h = dtau(j)
    off = h - s                                   ! distance from the top edge of cell j
    ! Integrate the linear reconstruction
    mass = prefix(j) + off*(fbar(j) - 0.5_dp*slope(j)*s)
    mass = min(prefix(j+1), max(prefix(j), mass))
  end function mass_above_departure


  pure function minmod3(a, b, c) result(mm)
    implicit none

    real(dp), intent(in) :: a, b, c
    real(dp) :: mm

    if (a > 0.0_dp .and. b > 0.0_dp .and. c > 0.0_dp) then
      mm = min(a, b, c)
    else if (a < 0.0_dp .and. b < 0.0_dp .and. c < 0.0_dp) then
      mm = max(a, b, c)
    else
      mm = 0.0_dp
    end if
  end function minmod3


end module vert_adv_csl_mass_mod
