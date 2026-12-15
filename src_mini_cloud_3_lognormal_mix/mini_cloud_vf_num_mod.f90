module mini_cloud_vf_num_mod
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none

  integer, parameter :: dp = real64

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: R_gas = 8.31446261815324e7_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp


  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp / 3.0_dp * pi * r_seed**3
  real(dp), parameter :: r_num_min = 1.0e-30_dp

  real(dp), parameter :: v_floor = 1.0e-30_dp
  real(dp), parameter :: tiny_pos = 1.0e-300_dp

  !! Gauss-Hermite quadrature order
  integer, parameter :: nq_gh = 12

  !! Gauss-Hermite nodes and weights
  real(dp), parameter :: gh_x(nq_gh) = [ &
    -3.88972489786978182e+00_dp, &
    -3.02063702512088961e+00_dp, &
    -2.27950708050105977e+00_dp, &
    -1.59768263515260478e+00_dp, &
    -9.47788391240163675e-01_dp, &
    -3.14240376254359133e-01_dp, &
     3.14240376254359133e-01_dp, &
     9.47788391240163675e-01_dp, &
     1.59768263515260478e+00_dp, &
     2.27950708050105977e+00_dp, &
     3.02063702512088961e+00_dp, &
     3.88972489786978182e+00_dp ]

  real(dp), parameter :: gh_w(nq_gh) = [ &
     2.65855168435630389e-07_dp, &
     8.57368704358786691e-05_dp, &
     3.90539058462905904e-03_dp, &
     5.16079856158839709e-02_dp, &
     2.60492310264161198e-01_dp, &
     5.70135236262479417e-01_dp, &
     5.70135236262479417e-01_dp, &
     2.60492310264161198e-01_dp, &
     5.16079856158839709e-02_dp, &
     3.90539058462905904e-03_dp, &
     8.57368704358786691e-05_dp, &
     2.65855168435630389e-07_dp ]

  real(dp), parameter :: N_c_min = 1.0e-20_dp      ! cm^-3
  real(dp), parameter :: rho_c_min = 1.0e-40_dp    ! g cm^-3
  real(dp), parameter :: q_active = 2.0e-30_dp   ! Minimum q_1 for clouds

  !! Diameter, LJ potential and molecular weight for background gases
  real(dp), parameter :: d_OH = 3.06e-8_dp,   LJ_OH = 100.0_dp * kb,   molg_OH = 17.00734_dp
  real(dp), parameter :: d_H2 = 2.827e-8_dp,  LJ_H2 = 59.7_dp * kb,    molg_H2 = 2.01588_dp
  real(dp), parameter :: d_H2O = 2.641e-8_dp, LJ_H2O = 809.1_dp * kb,  molg_H2O = 18.01528_dp
  real(dp), parameter :: d_H = 2.5e-8_dp,     LJ_H = 30.0_dp * kb,     molg_H = 1.00794_dp
  real(dp), parameter :: d_CO = 3.690e-8_dp,  LJ_CO = 91.7_dp * kb,    molg_CO = 28.0101_dp
  real(dp), parameter :: d_CO2 = 3.941e-8_dp, LJ_CO2 = 195.2_dp * kb,  molg_CO2 = 44.0095_dp
  real(dp), parameter :: d_O = 2.66e-8_dp,    LJ_O = 70.0_dp * kb,     molg_O = 15.99940_dp
  real(dp), parameter :: d_CH4 = 3.758e-8_dp, LJ_CH4 = 148.6_dp * kb,  molg_CH4 = 16.0425_dp
  real(dp), parameter :: d_C2H2 = 4.033e-8_dp,LJ_C2H2 = 231.8_dp * kb, molg_C2H2 = 26.0373_dp
  real(dp), parameter :: d_NH3 = 2.900e-8_dp, LJ_NH3 = 558.3_dp * kb,  molg_NH3 = 17.03052_dp
  real(dp), parameter :: d_N2 = 3.798e-8_dp,  LJ_N2 = 71.4_dp * kb,    molg_N2 = 28.0134_dp
  real(dp), parameter :: d_HCN = 3.630e-8_dp, LJ_HCN = 569.1_dp * kb,  molg_HCN = 27.0253_dp
  real(dp), parameter :: d_He = 2.511e-8_dp,  LJ_He = 10.22_dp * kb,   molg_He = 4.002602_dp

  real(dp), allocatable, dimension(:) :: d_g, LJ_g, molg_g, eta_g
  !$omp threadprivate(d_g, LJ_g, molg_g, eta_g)

  public :: mini_cloud_vf
  private :: eta_construct
  private :: terminal_velocity_particle
  private :: lognormal_moment_velocities

contains

  subroutine mini_cloud_vf(T_in, P_in, grav_in, mu_in, bg_VMR_in, rho_d, sp_bg, &
    & ndust, q_0, q_1, q_2, v_f)

    implicit none

    integer, intent(in) :: ndust
    character(len=20), dimension(:), intent(in) :: sp_bg

    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, q_0
    real(dp), dimension(:), intent(in) :: bg_VMR_in
    real(dp), dimension(ndust), intent(in) :: rho_d, q_1
    real(dp), intent(in) :: q_2

    real(dp), dimension(:), intent(out) :: v_f

    integer :: n_bg
    real(dp) :: T, mu, nd_atm, rho, p, grav, mfp, eta
    real(dp), allocatable, dimension(:) :: VMR_bg

    real(dp) :: N_c, lnsig, lnsig2, sig_g
    real(dp) :: m_seed, m_c, m_med
    real(dp) :: rho_c_t, Z_c_t, rho_d_m
    real(dp), dimension(ndust) :: rho_c

    v_f(:) = v_floor

    T = T_in
    p = P_in * 10.0_dp       ! Pa -> dyne cm^-2
    mu = mu_in               ! mean molecular weight in amu
    grav = grav_in * 100.0_dp ! m s^-2 -> cm s^-2

    if (T <= 0.0_dp .or. p <= 0.0_dp .or. mu <= 0.0_dp .or. grav <= 0.0_dp) then
      return
    end if

    nd_atm = p / (kb * T)
    rho = (p * mu * amu) / (kb * T)
    n_bg = size(bg_VMR_in)
    allocate(VMR_bg(n_bg))
    VMR_bg(:) = bg_VMR_in(:)

    !! Zero velocity if little amount of clouds
    if ((sum(q_1(:)) <= q_active) .or. (q_0*nd_atm <= N_c_min) .or. (sum(q_1(:)*rho) <= rho_c_min)) then
      v_f(:) = 0.0_dp
      return
    end if

    call eta_construct(n_bg, sp_bg, VMR_bg, T, eta)

    if (eta <= 0.0_dp .or. rho <= 0.0_dp) then
      call cleanup_local(VMR_bg)
      return
    end if

    mfp = (2.0_dp * eta / rho) * sqrt((pi * mu) / (8.0_dp * R_gas * T))

    m_seed = V_seed * rho_d(1)

    N_c = q_0 * nd_atm
    rho_c(:) = q_1(:) * rho
    rho_c_t = sum(rho_c(:))
    Z_c_t = q_2 * rho

    if (sum(q_1(:)) <= q_active .or. &
        N_c <= N_c_min .or. rho_c_t <= rho_c_min) then
      v_f(:) = 0.0_dp
      call cleanup_local(VMR_bg)
      return
    end if

    !! Volume-fraction weighted bulk density
    if (rho_c_t > 0.0_dp .and. all(rho_d(:) > 0.0_dp)) then
      rho_d_m = rho_c_t / sum(rho_c(:) / rho_d(:))
    else
      rho_d_m = rho_d(1)
    end if

    rho_d_m = max(rho_d_m, tiny_pos)

    !! Mean cloud-particle mass
    m_c = max(rho_c_t / N_c, m_seed)

    !! Reconstruct lognormal width from N, rho_c, Z_c.
    !! If q_2 is invalid or too small, fall back to monodisperse width.
    if (Z_c_t > tiny_pos) then
      Z_c_t = max(Z_c_t, rho_c_t**2 / max(N_c, N_c_min))
      lnsig2 = max(log(max((N_c * Z_c_t) / max(rho_c_t**2, tiny_pos), 1.0_dp)), 0.0_dp)
    else
      lnsig2 = 0.0_dp
    end if

    lnsig = sqrt(lnsig2)

    !! Match the microphysics limiter: 1.01 <= sigma_g <= 27 (sigma_r = sigma_g^(1/3) <= 3).
    sig_g = max(exp(lnsig), 1.01_dp)
    sig_g = min(sig_g, 27.0_dp)
    lnsig = log(sig_g)
    lnsig2 = lnsig**2

    !! Median mass of the lognormal mass distribution
    m_med = max(m_c * exp(-0.5_dp * lnsig2), tiny_pos)

    call lognormal_moment_velocities( &
      m_med=m_med, &
      lnsig=lnsig, &
      rho_d_m=rho_d_m, &
      rho=rho, &
      eta=eta, &
      mfp=mfp, &
      grav=grav, &
      v_f=v_f )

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


  subroutine lognormal_moment_velocities(m_med, lnsig, rho_d_m, rho, eta, mfp, grav, v_f)
    implicit none

    real(dp), intent(in) :: m_med
    real(dp), intent(in) :: lnsig
    real(dp), intent(in) :: rho_d_m
    real(dp), intent(in) :: rho
    real(dp), intent(in) :: eta
    real(dp), intent(in) :: mfp
    real(dp), intent(in) :: grav
    real(dp), dimension(:), intent(out) :: v_f

    integer :: iq
    real(dp) :: x, w
    real(dp) :: logm, v
    real(dp) :: num0, num1, num2
    real(dp) :: den0, den1, den2
    real(dp) :: delta_rho, v_st, c_R, lg5_min, lr3

    !! Constants for the settling velocity
    delta_rho = max(rho_d_m - rho, 0.0_dp)
    v_st = (2.0_dp*grav*delta_rho)/max(9.0_dp*eta, tiny_pos)
    c_R = ((0.45_dp*grav*rho*delta_rho)/max(54.0_dp*eta**2, tiny_pos))**0.4_dp
    lg5_min = log(r_num_min)/5.0_dp
    lr3 = log(3.0_dp/(4.0_dp*pi*rho_d_m))

    num0 = 0.0_dp
    num1 = 0.0_dp
    num2 = 0.0_dp

    den0 = 0.0_dp
    den1 = 0.0_dp
    den2 = 0.0_dp

    !! Median mass is shifted by k*lnsig^2 for moment k
    do iq = 1, nq_gh

      x = gh_x(iq)
      w = gh_w(iq)

      logm = log(max(m_med, tiny_pos)) + sqrt(2.0_dp) * lnsig * x

      !! k = 0 : number-weighted
      v = velocity_at_logm(logm)
      num0 = num0 + w * v
      den0 = den0 + w

      !! k = 1 : mass-weighted
      v = velocity_at_logm(logm + lnsig**2)
      num1 = num1 + w * v
      den1 = den1 + w

      !! k = 2 : second-mass-moment-weighted
      v = velocity_at_logm(logm + 2.0_dp * lnsig**2)
      num2 = num2 + w * v
      den2 = den2 + w

    end do

    if (size(v_f) >= 1) v_f(1) = max(num0 / max(den0, tiny_pos), v_floor)
    if (size(v_f) >= 2) v_f(2) = max(num1 / max(den1, tiny_pos), v_floor)
    if (size(v_f) >= 3) v_f(3) = max(num2 / max(den2, tiny_pos), v_floor)

  contains

    real(dp) function velocity_at_logm(lm) result(vel)
      real(dp), intent(in) :: lm
      real(dp) :: g5
      g5 = exp(max((lr3 + min(lm, 700.0_dp))/15.0_dp, lg5_min))
      vel = terminal_velocity_particle(g5, v_st, c_R, mfp)
    end function velocity_at_logm

  end subroutine lognormal_moment_velocities


  !! Settling velocity of a single particle
  !! g5 = r^(1/5), v_st = Stokes factor, c_R = Reynolds number factor
  pure real(dp) function terminal_velocity_particle(g5, v_st, c_R, mfp) result(v)
    implicit none

    real(dp), intent(in) :: g5, v_st, c_R, mfp
    real(dp) :: r, Kn, beta, Rey

    r = g5**5
    Kn = mfp/r
    beta = 1.0_dp + Kn*(1.165_dp + 0.480_dp*exp(-1.001_dp/max(Kn, tiny_pos)))
    Rey = 1.0_dp + c_R*g5**6
    v = max(v_st*r**2*beta/(Rey*sqrt(sqrt(Rey))), v_floor)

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
        d_g(i) = d_OH
        LJ_g(i) = LJ_OH
        molg_g(i) = molg_OH

      case('H2')
        d_g(i) = d_H2
        LJ_g(i) = LJ_H2
        molg_g(i) = molg_H2

      case('H2O')
        d_g(i) = d_H2O
        LJ_g(i) = LJ_H2O
        molg_g(i) = molg_H2O

      case('H')
        d_g(i) = d_H
        LJ_g(i) = LJ_H
        molg_g(i) = molg_H

      case('CO')
        d_g(i) = d_CO
        LJ_g(i) = LJ_CO
        molg_g(i) = molg_CO

      case('CO2')
        d_g(i) = d_CO2
        LJ_g(i) = LJ_CO2
        molg_g(i) = molg_CO2

      case('O')
        d_g(i) = d_O
        LJ_g(i) = LJ_O
        molg_g(i) = molg_O

      case('CH4')
        d_g(i) = d_CH4
        LJ_g(i) = LJ_CH4
        molg_g(i) = molg_CH4

      case('C2H2')
        d_g(i) = d_C2H2
        LJ_g(i) = LJ_C2H2
        molg_g(i) = molg_C2H2

      case('NH3')
        d_g(i) = d_NH3
        LJ_g(i) = LJ_NH3
        molg_g(i) = molg_NH3

      case('N2')
        d_g(i) = d_N2
        LJ_g(i) = LJ_N2
        molg_g(i) = molg_N2

      case('HCN')
        d_g(i) = d_HCN
        LJ_g(i) = LJ_HCN
        molg_g(i) = molg_HCN

      case('He')
        d_g(i) = d_He
        LJ_g(i) = LJ_He
        molg_g(i) = molg_He

      case default
        print*, 'Background gas species data not found: ', trim(sp_bg(i)), 'STOP'
        stop

      end select

    end do

    !! Individual gas viscosities
    do i = 1, n_bg
      eta_g(i) = (5.0_dp / 16.0_dp) * &
        (sqrt(pi * (molg_g(i) * amu) * kb * T) / (pi * d_g(i)**2)) * &
        ((((kb * T) / LJ_g(i))**0.16_dp) / 1.22_dp)
    end do

    !! Davidson mixing rule
    bot = 0.0_dp
    do i = 1, n_bg
      bot = bot + VMR_bg(i) * sqrt(molg_g(i))
    end do

    if (bot <= 0.0_dp) then
      eta_out = 0.0_dp
      return
    end if

    y(:) = (VMR_bg(:) * sqrt(molg_g(:))) / bot

    eta_out = 0.0_dp

    do i = 1, n_bg
      do j = 1, n_bg
        Eij = ((2.0_dp * sqrt(molg_g(i) * molg_g(j))) / &
          (molg_g(i) + molg_g(j)))**0.375_dp

        part = (y(i) * y(j)) / sqrt(eta_g(i) * eta_g(j)) * Eij
        eta_out = eta_out + part
      end do
    end do

    eta_out = 1.0_dp / eta_out

  end subroutine eta_construct

end module mini_cloud_vf_num_mod
