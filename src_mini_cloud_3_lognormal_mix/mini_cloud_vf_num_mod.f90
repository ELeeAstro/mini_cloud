module mini_cloud_vf_num_mod
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none

  integer, parameter :: dp = real64

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: R_gas = 8.31446261815324e7_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp

  real(dp), parameter :: third = 1.0_dp / 3.0_dp

  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp / 3.0_dp * pi * r_seed**3
  real(dp), parameter :: r_num_min = 1.0e-30_dp

  real(dp), parameter :: v_floor = 1.0e-30_dp
  real(dp), parameter :: tiny_pos = 1.0e-300_dp

  !! Gauss-Hermite quadrature order.
  !! Each moment-weighted velocity <m^k v>/<m^k> is evaluated as a plain average of v over the
  !! m^k-shifted lognormal (median ln m_med + k ln^2 sigma_m, same width), which places the nodes
  !! where the weight is.  The 48-node rule resolves the broadest allowed distribution much more
  !! accurately than the old unshifted 16-node sum.
  integer, parameter :: nq_gh = 48


  !! Physicists' Gauss-Hermite nodes and weights (numpy.polynomial.hermite.hermgauss(48)):
  !! integral exp(-x^2) f(x) dx ~= sum_i w_i f(x_i)
  real(dp), parameter :: gh_x(nq_gh) = [ &
    -8.97531508193168648e+00_dp, &
    -8.31075219070478433e+00_dp, &
    -7.75929551976577514e+00_dp, &
    -7.26604655416435108e+00_dp, &
    -6.81006457807414112e+00_dp, &
    -6.38056409618641052e+00_dp, &
    -5.97107222501354507e+00_dp, &
    -5.57731698122372865e+00_dp, &
    -5.19628771879236417e+00_dp, &
    -4.82575722813320951e+00_dp, &
    -4.46401454693445920e+00_dp, &
    -4.10970460356058975e+00_dp, &
    -3.76172649022835781e+00_dp, &
    -3.41916596936388473e+00_dp, &
    -3.08124898864510577e+00_dp, &
    -2.74730862482238347e+00_dp, &
    -2.41676090487321638e+00_dp, &
    -2.08908666094427620e+00_dp, &
    -1.76381757989529997e+00_dp, &
    -1.44052522013756512e+00_dp, &
    -1.11881215240215659e+00_dp, &
    -7.98304627778562148e-01_dp, &
    -4.78646337594496096e-01_dp, &
    -1.59492935848862455e-01_dp, &
     1.59492935848862455e-01_dp, &
     4.78646337594496096e-01_dp, &
     7.98304627778562148e-01_dp, &
     1.11881215240215659e+00_dp, &
     1.44052522013756512e+00_dp, &
     1.76381757989529997e+00_dp, &
     2.08908666094427620e+00_dp, &
     2.41676090487321638e+00_dp, &
     2.74730862482238347e+00_dp, &
     3.08124898864510577e+00_dp, &
     3.41916596936388473e+00_dp, &
     3.76172649022835781e+00_dp, &
     4.10970460356058975e+00_dp, &
     4.46401454693445920e+00_dp, &
     4.82575722813320951e+00_dp, &
     5.19628771879236417e+00_dp, &
     5.57731698122372865e+00_dp, &
     5.97107222501354507e+00_dp, &
     6.38056409618641052e+00_dp, &
     6.81006457807414112e+00_dp, &
     7.26604655416435108e+00_dp, &
     7.75929551976577514e+00_dp, &
     8.31075219070478433e+00_dp, &
     8.97531508193168648e+00_dp ]

  real(dp), parameter :: gh_w(nq_gh) = [ &
    7.93555146077419005e-36_dp, &
    5.98461269331382533e-31_dp, &
    3.68503608015066558e-27_dp, &
    5.56457746890216999e-24_dp, &
    3.18838732350515096e-21_dp, &
    8.73015960118667187e-19_dp, &
    1.31515962265841237e-16_dp, &
    1.19758986547918108e-14_dp, &
    7.04693258154594933e-13_dp, &
    2.81529653783816253e-11_dp, &
    7.93046749516534712e-10_dp, &
    1.62251413589578227e-08_dp, &
    2.46865899366974258e-07_dp, &
    2.84725869173483497e-06_dp, &
    2.52859902774848908e-05_dp, &
    1.75150431801172402e-04_dp, &
    9.56392319819415987e-04_dp, &
    4.15300491197755257e-03_dp, &
    1.44449615749810915e-02_dp, &
    4.04796769846038421e-02_dp, &
    9.18222970792852283e-02_dp, &
    1.69204471945641199e-01_dp, &
    2.53961542664759066e-01_dp, &
    3.11001030377962895e-01_dp, &
    3.11001030377962895e-01_dp, &
    2.53961542664759066e-01_dp, &
    1.69204471945641199e-01_dp, &
    9.18222970792852283e-02_dp, &
    4.04796769846038421e-02_dp, &
    1.44449615749810915e-02_dp, &
    4.15300491197755257e-03_dp, &
    9.56392319819415987e-04_dp, &
    1.75150431801172402e-04_dp, &
    2.52859902774848908e-05_dp, &
    2.84725869173483497e-06_dp, &
    2.46865899366974258e-07_dp, &
    1.62251413589578227e-08_dp, &
    7.93046749516534712e-10_dp, &
    2.81529653783816253e-11_dp, &
    7.04693258154594933e-13_dp, &
    1.19758986547918108e-14_dp, &
    1.31515962265841237e-16_dp, &
    8.73015960118667187e-19_dp, &
    3.18838732350515096e-21_dp, &
    5.56457746890216999e-24_dp, &
    3.68503608015066558e-27_dp, &
    5.98461269331382533e-31_dp, &
    7.93555146077419005e-36_dp ]

  real(dp), parameter :: N_c_min = 1.0e-20_dp      ! cm^-3   (only guards division by ~0; tracer floor gives N_c >~ 1e-15)
  real(dp), parameter :: rho_c_min = 1.0e-40_dp    ! g cm^-3 (only guards division by ~0; tracer floor gives rho_c >~ 1e-39)
  real(dp), parameter :: q_active = 2.0e-30_dp   ! condensed-mass (q_1) activity threshold, 2x the 1e-30 tracer floor. q_0 is not tested: mass with q_0 at the floor must still settle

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
    Z_c_t = q_2 * rho**2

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

    num0 = 0.0_dp
    num1 = 0.0_dp
    num2 = 0.0_dp

    den0 = 0.0_dp
    den1 = 0.0_dp
    den2 = 0.0_dp

    !! For a lognormal number distribution in particle mass, n(m) m^k is again lognormal with the
    !! same width and median ln m_med + k ln^2 sigma_m. So <m^k v>/<m^k> is the plain Gauss-Hermite
    !! average of v over that shifted lognormal: ln m = ln m_med + k lnsig^2 + sqrt(2) lnsig x.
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
      real(dp) :: mm, rr
      mm = exp(min(lm, 700.0_dp))
      rr = max(((3.0_dp * mm) / (4.0_dp * pi * rho_d_m))**third, r_num_min)
      vel = terminal_velocity_particle(r=rr, rho_d_m=rho_d_m, rho=rho, eta=eta, mfp=mfp, grav=grav)
    end function velocity_at_logm

  end subroutine lognormal_moment_velocities


  function terminal_velocity_particle(r, rho_d_m, rho, eta, mfp, grav) result(v)
    implicit none

    real(dp), intent(in) :: r
    real(dp), intent(in) :: rho_d_m
    real(dp), intent(in) :: rho
    real(dp), intent(in) :: eta
    real(dp), intent(in) :: mfp
    real(dp), intent(in) :: grav
    real(dp) :: v
    real(dp) :: Kn
    real(dp) :: beta
    real(dp) :: reynolds_fac
    real(dp) :: delta_rho

    Kn = mfp / max(r, r_num_min)

    delta_rho = max(rho_d_m - rho, 0.0_dp)

    !! Cunningham slip factor, Jung et al. 2012
    beta = 1.0_dp + Kn * (1.165_dp + 0.480_dp * exp(-1.001_dp / max(Kn, tiny_pos)))

    !! Optional Reynolds correction.
    !! For first tests, I would set this to 1.0_dp and only re-enable it later.
    reynolds_fac = (1.0_dp + &
      ((0.45_dp * grav * r**3 * rho * delta_rho) / max(54.0_dp * eta**2, tiny_pos))**0.4_dp &
      )**(-1.25_dp)

    v = (2.0_dp * grav * r**2 * delta_rho) / max(9.0_dp * eta, tiny_pos)
    v = v * beta * reynolds_fac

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
