module mini_cloud_vf_num_mod
  use, intrinsic :: iso_fortran_env
  implicit none

  integer, parameter :: dp = REAL64

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: R_gas = 8.31446261815324e7_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp
  real(dp), parameter :: third = 1.0_dp/3.0_dp

  real(dp), parameter :: r_seed = 1.0e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3
  real(dp), parameter :: r_num_min = 1.0e-30_dp
  real(dp), parameter :: v_floor = 1.0e-30_dp
  real(dp), parameter :: tiny_pos = 1.0e-300_dp
  real(dp), parameter :: N_c_min = 1.0e-20_dp
  real(dp), parameter :: rho_c_min = 1.0e-40_dp
  real(dp), parameter :: q_active = 2.0e-30_dp   ! condensed-mass (q_1) activity threshold, 2x the 1e-30 tracer floor. q_0 is not tested: mass with q_0 at the floor must still settle

  integer, parameter :: nq_gl = 32

  real(dp), parameter :: d_OH = 3.06e-8_dp, LJ_OH = 100.0_dp * kb, molg_OH = 17.00734_dp
  real(dp), parameter :: d_H2 = 2.827e-8_dp, LJ_H2 = 59.7_dp * kb, molg_H2 = 2.01588_dp
  real(dp), parameter :: d_H2O = 2.641e-8_dp, LJ_H2O = 809.1_dp * kb, molg_H2O = 18.01528_dp
  real(dp), parameter :: d_H = 2.5e-8_dp, LJ_H = 30.0_dp * kb, molg_H = 1.00794_dp
  real(dp), parameter :: d_CO = 3.690e-8_dp, LJ_CO = 91.7_dp * kb, molg_CO = 28.0101_dp
  real(dp), parameter :: d_CO2 = 3.941e-8_dp, LJ_CO2 = 195.2_dp * kb, molg_CO2 = 44.0095_dp
  real(dp), parameter :: d_O = 2.66e-8_dp, LJ_O = 70.0_dp * kb, molg_O = 15.99940_dp
  real(dp), parameter :: d_CH4 = 3.758e-8_dp, LJ_CH4 = 148.6_dp * kb, molg_CH4 = 16.0425_dp
  real(dp), parameter :: d_C2H2 = 4.033e-8_dp, LJ_C2H2 = 231.8_dp * kb, molg_C2H2 = 26.0373_dp
  real(dp), parameter :: d_NH3 = 2.900e-8_dp, LJ_NH3 = 558.3_dp * kb, molg_NH3 = 17.03052_dp
  real(dp), parameter :: d_N2 = 3.798e-8_dp, LJ_N2 = 71.4_dp * kb, molg_N2 = 28.0134_dp
  real(dp), parameter :: d_HCN = 3.630e-8_dp, LJ_HCN = 569.1_dp * kb, molg_HCN = 27.0253_dp
  real(dp), parameter :: d_He = 2.511e-8_dp, LJ_He = 10.22_dp * kb, molg_He = 4.002602_dp

  real(dp), allocatable, dimension(:) :: d_g, LJ_g, molg_g, eta_g

  !$omp threadprivate(d_g, LJ_g, molg_g, eta_g)

  public :: mini_cloud_vf
  private :: eta_construct, gamma_moment_velocities, terminal_velocity_particle
  private :: generalized_laguerre_rule, implicit_ql

contains

  subroutine mini_cloud_vf(T_in, P_in, grav_in, mu_in, bg_VMR_in, rho_d, sp_bg, &
    & ndust, q_0, q_1, q_2, v_f)
    implicit none

    integer, intent(in) :: ndust
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, q_0, q_2
    real(dp), dimension(:), intent(in) :: bg_VMR_in
    real(dp), dimension(ndust), intent(in) :: rho_d, q_1
    real(dp), dimension(:), intent(out) :: v_f

    integer :: n_bg
    real(dp) :: T, mu, nd_atm, rho, p, grav, mfp, eta
    real(dp), allocatable, dimension(:) :: VMR_bg
    real(dp) :: N_c, sig2, nu, lam, Z_c_t
    real(dp) :: m_c, m_seed, rho_c_t, rho_d_m, V_tot
    real(dp), dimension(ndust) :: rho_c

    v_f(:) = v_floor

    T = T_in
    p = P_in * 10.0_dp
    mu = mu_in
    grav = grav_in * 100.0_dp
    if (T <= 0.0_dp .or. p <= 0.0_dp .or. mu <= 0.0_dp .or. grav <= 0.0_dp) return

    nd_atm = p/(kb*T)
    rho = (p*mu*amu)/(kb*T)

    n_bg = size(bg_VMR_in)
    allocate(VMR_bg(n_bg))
    VMR_bg(:) = bg_VMR_in(:)

    call eta_construct(n_bg, sp_bg, VMR_bg, T, eta)
    if (eta <= 0.0_dp .or. rho <= 0.0_dp) then
      call cleanup_local(VMR_bg)
      return
    end if

    mfp = (2.0_dp*eta/rho) * sqrt((pi*mu)/(8.0_dp*R_gas*T))

    m_seed = V_seed * rho_d(1)
    N_c = q_0*nd_atm
    rho_c(:) = q_1(:)*rho
    rho_c_t = sum(rho_c(:))

    if (sum(q_1(:)) <= q_active .or. &
        N_c <= N_c_min .or. rho_c_t <= rho_c_min) then
      v_f(:) = 0.0_dp
      call cleanup_local(VMR_bg)
      return
    end if

    rho_c_t = max(rho_c_t, N_c*m_seed)
    Z_c_t = max(q_2*rho**2, rho_c_t**2/N_c)

    m_c = max(rho_c_t/N_c, m_seed)

    V_tot = sum(rho_c(:)/rho_d(:))
    if (V_tot > 0.0_dp) then
      rho_d_m = rho_c_t/V_tot
    else
      rho_d_m = rho_d(1)
    end if
    rho_d_m = max(rho_d_m, tiny_pos)

    sig2 = max(Z_c_t/N_c - (rho_c_t/N_c)**2, m_seed**2)
    nu = max(m_c**2/sig2, 0.01_dp)
    nu = min(nu, 100.0_dp)
    lam = m_c/nu

    call gamma_moment_velocities(nu, lam, rho_d_m, rho, eta, mfp, grav, v_f)

    call cleanup_local(VMR_bg)

  contains

    subroutine cleanup_local(VMR_bg_local)
      real(dp), allocatable, dimension(:), intent(inout) :: VMR_bg_local

      if (allocated(d_g)) deallocate(d_g)
      if (allocated(LJ_g)) deallocate(LJ_g)
      if (allocated(molg_g)) deallocate(molg_g)
      if (allocated(eta_g)) deallocate(eta_g)
      if (allocated(VMR_bg_local)) deallocate(VMR_bg_local)
    end subroutine cleanup_local

  end subroutine mini_cloud_vf

  subroutine gamma_moment_velocities(nu, lam, rho_d_m, rho, eta, mfp, grav, v_f)
    implicit none

    real(dp), intent(in) :: nu, lam, rho_d_m, rho, eta, mfp, grav
    real(dp), dimension(:), intent(out) :: v_f

    integer :: iq, k
    real(dp) :: x, m, r, v
    real(dp) :: velocity_sum
    real(dp), dimension(nq_gl) :: nodes, weights

    v_f(:) = v_floor

    ! Multiplication of a Gamma(nu,lambda) number distribution by m**k,
    ! followed by normalization, gives Gamma(nu+k,lambda).  Generate a
    ! generalized Gauss-Laguerre rule for each shifted shape so its nodes
    ! follow the part of the distribution relevant to that moment.
    do k = 0, min(2, size(v_f)-1)
      call generalized_laguerre_rule(nq_gl, nu + real(k,dp) - 1.0_dp, nodes, weights)
      velocity_sum = 0.0_dp

      do iq = 1, nq_gl
        x = nodes(iq)
        m = max(lam*x, tiny_pos)
        r = max(((3.0_dp*m)/(4.0_dp*pi*rho_d_m))**third, r_num_min)
        v = terminal_velocity_particle(r, rho_d_m, rho, eta, mfp, grav)
        velocity_sum = velocity_sum + weights(iq)*v
      end do

      v_f(k+1) = max(velocity_sum, v_floor)
    end do

  end subroutine gamma_moment_velocities

  subroutine generalized_laguerre_rule(n, alpha, nodes, weights)
    ! Golub-Welsch construction for the normalized weight
    ! x**alpha exp(-x)/Gamma(alpha+1), alpha > -1.
    implicit none
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha
    real(dp), dimension(n), intent(out) :: nodes, weights
    real(dp), dimension(n) :: offdiag, first_row
    integer :: i

    do i = 1, n
      nodes(i) = 2.0_dp*real(i,dp) - 1.0_dp + alpha
    end do
    do i = 1, n-1
      offdiag(i) = sqrt(real(i,dp)*(real(i,dp) + alpha))
    end do
    offdiag(n) = 0.0_dp

    first_row(:) = 0.0_dp
    first_row(1) = 1.0_dp
    call implicit_ql(n, nodes, offdiag, first_row)
    weights(:) = first_row(:)**2
    weights(:) = weights(:)/sum(weights(:))
  end subroutine generalized_laguerre_rule

  subroutine implicit_ql(n, diagonal, offdiag, transform)
    ! Implicit QL eigensolver for a real symmetric tridiagonal matrix.
    ! transform is premultiplied by the accumulated eigenvectors.
    implicit none
    integer, intent(in) :: n
    real(dp), dimension(n), intent(inout) :: diagonal, offdiag, transform
    integer :: i, iteration, k, l, m
    real(dp) :: b, c, f, g, p, r, s, tmp

    do l = 1, n
      iteration = 0
      do
        do m = l, n
          if (m == n) exit
          if (abs(offdiag(m)) <= epsilon(1.0_dp) * &
              (abs(diagonal(m)) + abs(diagonal(m+1)))) exit
        end do
        if (m == l) exit
        iteration = iteration + 1
        if (iteration > 60) error stop 'generalized Laguerre eigensolver did not converge'

        g = (diagonal(l+1) - diagonal(l))/(2.0_dp*offdiag(l))
        r = sqrt(g*g + 1.0_dp)
        g = diagonal(m) - diagonal(l) + offdiag(l)/(g + sign(r,g))
        s = 1.0_dp
        c = 1.0_dp
        p = 0.0_dp

        do i = m-1, l, -1
          f = s*offdiag(i)
          b = c*offdiag(i)
          if (abs(g) <= abs(f)) then
            c = g/f
            r = sqrt(c*c + 1.0_dp)
            offdiag(i+1) = f*r
            s = 1.0_dp/r
            c = c*s
          else
            s = f/g
            r = sqrt(s*s + 1.0_dp)
            offdiag(i+1) = g*r
            c = 1.0_dp/r
            s = s*c
          end if
          g = diagonal(i+1) - p
          r = (diagonal(i) - g)*s + 2.0_dp*c*b
          p = s*r
          diagonal(i+1) = g + p
          g = c*r - b
          f = transform(i+1)
          transform(i+1) = s*transform(i) + c*f
          transform(i) = c*transform(i) - s*f
        end do
        diagonal(l) = diagonal(l) - p
        offdiag(l) = g
        offdiag(m) = 0.0_dp
      end do
    end do

    do i = 1, n-1
      k = i
      p = diagonal(i)
      do l = i+1, n
        if (diagonal(l) < p) then
          k = l
          p = diagonal(l)
        end if
      end do
      if (k /= i) then
        diagonal(k) = diagonal(i)
        diagonal(i) = p
        tmp = transform(i)
        transform(i) = transform(k)
        transform(k) = tmp
      end if
    end do
  end subroutine implicit_ql

  function terminal_velocity_particle(r, rho_d_m, rho, eta, mfp, grav) result(v)
    implicit none

    real(dp), intent(in) :: r, rho_d_m, rho, eta, mfp, grav
    real(dp) :: v
    real(dp) :: Kn, beta, reynolds_fac, delta_rho

    Kn = mfp/max(r, r_num_min)
    delta_rho = max(rho_d_m - rho, 0.0_dp)

    ! Cunningham slip factor, Jung et al. 2012
    beta = 1.0_dp + Kn*(1.165_dp + 0.480_dp*exp(-1.001_dp/max(Kn, tiny_pos)))
    reynolds_fac = (1.0_dp + &
      ((0.45_dp*grav*r**3*rho*delta_rho)/max(54.0_dp*eta**2, tiny_pos))**0.4_dp)**(-1.25_dp)

    v = (2.0_dp*beta*grav*r**2*delta_rho)/max(9.0_dp*eta, tiny_pos) * reynolds_fac
    v = max(v, v_floor)

  end function terminal_velocity_particle

  subroutine eta_construct(n_bg, sp_bg, VMR_bg, T, eta_out)
    implicit none

    integer, intent(in) :: n_bg
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), dimension(n_bg), intent(in) :: VMR_bg
    real(dp), intent(in) :: T
    real(dp), intent(out) :: eta_out

    integer :: i, j
    real(dp) :: bot, Eij, part
    real(dp), dimension(n_bg) :: y
    character(len=20) :: sp

    allocate(d_g(n_bg), LJ_g(n_bg), molg_g(n_bg), eta_g(n_bg))

    do i = 1, n_bg
      sp = trim(adjustl(sp_bg(i)))
      select case(sp)
      case('OH')
        d_g(i) = d_OH; LJ_g(i) = LJ_OH; molg_g(i) = molg_OH
      case('H2')
        d_g(i) = d_H2; LJ_g(i) = LJ_H2; molg_g(i) = molg_H2
      case('H2O')
        d_g(i) = d_H2O; LJ_g(i) = LJ_H2O; molg_g(i) = molg_H2O
      case('H')
        d_g(i) = d_H; LJ_g(i) = LJ_H; molg_g(i) = molg_H
      case('CO')
        d_g(i) = d_CO; LJ_g(i) = LJ_CO; molg_g(i) = molg_CO
      case('CO2')
        d_g(i) = d_CO2; LJ_g(i) = LJ_CO2; molg_g(i) = molg_CO2
      case('O')
        d_g(i) = d_O; LJ_g(i) = LJ_O; molg_g(i) = molg_O
      case('CH4')
        d_g(i) = d_CH4; LJ_g(i) = LJ_CH4; molg_g(i) = molg_CH4
      case('C2H2')
        d_g(i) = d_C2H2; LJ_g(i) = LJ_C2H2; molg_g(i) = molg_C2H2
      case('NH3')
        d_g(i) = d_NH3; LJ_g(i) = LJ_NH3; molg_g(i) = molg_NH3
      case('N2')
        d_g(i) = d_N2; LJ_g(i) = LJ_N2; molg_g(i) = molg_N2
      case('HCN')
        d_g(i) = d_HCN; LJ_g(i) = LJ_HCN; molg_g(i) = molg_HCN
      case('He')
        d_g(i) = d_He; LJ_g(i) = LJ_He; molg_g(i) = molg_He
      case default
        print*, 'Background gas species data not found: ', trim(sp_bg(i)), 'STOP'
        stop
      end select
    end do

    do i = 1, n_bg
      eta_g(i) = (5.0_dp/16.0_dp) * (sqrt(pi*(molg_g(i)*amu)*kb*T)/(pi*d_g(i)**2)) &
        & * ((((kb*T)/LJ_g(i))**0.16_dp)/1.22_dp)
    end do

    bot = 0.0_dp
    do i = 1, n_bg
      bot = bot + VMR_bg(i)*sqrt(molg_g(i))
    end do
    if (bot <= 0.0_dp) then
      eta_out = 0.0_dp
      return
    end if

    y(:) = (VMR_bg(:)*sqrt(molg_g(:)))/bot

    eta_out = 0.0_dp
    do i = 1, n_bg
      do j = 1, n_bg
        Eij = ((2.0_dp*sqrt(molg_g(i)*molg_g(j)))/(molg_g(i) + molg_g(j)))**0.375_dp
        part = (y(i)*y(j))/(sqrt(eta_g(i)*eta_g(j))) * Eij
        eta_out = eta_out + part
      end do
    end do

    eta_out = 1.0_dp/eta_out

  end subroutine eta_construct

end module mini_cloud_vf_num_mod
