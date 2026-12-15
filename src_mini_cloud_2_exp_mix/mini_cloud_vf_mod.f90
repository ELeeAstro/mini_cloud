module mini_cloud_vf_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  implicit none

  integer, parameter :: dp = REAL64

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: R_gas = 8.31446261815324e7_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp
  
  real(dp), parameter :: third = 1.0_dp/3.0_dp
  real(dp), parameter :: twothird = 2.0_dp/3.0_dp

  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3

  !! Diameter, LJ potential and molecular weight for background gases
  real(dp), parameter :: d_OH = 3.06e-8_dp, LJ_OH = 100.0_dp * kb, molg_OH = 17.00734_dp  ! estimate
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

  !! Gamma constants for exponential distribution

  !! Gauss-Legendre nodes and weights
  integer, parameter :: nq = 20
  real(dp), parameter :: gl_x(nq) = [ &
    & -9.93128599185094885e-01_dp, -9.63971927277913809e-01_dp, &
    & -9.12234428251325946e-01_dp, -8.39116971822218782e-01_dp, &
    & -7.46331906460150796e-01_dp, -6.36053680726515025e-01_dp, &
    & -5.10867001950827126e-01_dp, -3.73706088715419549e-01_dp, &
    & -2.27785851141645068e-01_dp, -7.65265211334973383e-02_dp, &
    &  7.65265211334973383e-02_dp,  2.27785851141645068e-01_dp, &
    &  3.73706088715419549e-01_dp,  5.10867001950827126e-01_dp, &
    &  6.36053680726515025e-01_dp,  7.46331906460150796e-01_dp, &
    &  8.39116971822218782e-01_dp,  9.12234428251325946e-01_dp, &
    &  9.63971927277913809e-01_dp,  9.93128599185094885e-01_dp ]
  real(dp), parameter :: gl_w(nq) = [ &
    &  1.76140071391527528e-02_dp,  4.06014298003861199e-02_dp, &
    &  6.26720483341090540e-02_dp,  8.32767415767047409e-02_dp, &
    &  1.01930119817240497e-01_dp,  1.18194531961518329e-01_dp, &
    &  1.31688638449176554e-01_dp,  1.42096109318382041e-01_dp, &
    &  1.49172986472603825e-01_dp,  1.52753387130725893e-01_dp, &
    &  1.52753387130725893e-01_dp,  1.49172986472603825e-01_dp, &
    &  1.42096109318382041e-01_dp,  1.31688638449176554e-01_dp, &
    &  1.18194531961518329e-01_dp,  1.01930119817240497e-01_dp, &
    &  8.32767415767047409e-02_dp,  6.26720483341090540e-02_dp, &
    &  4.06014298003861199e-02_dp,  1.76140071391527528e-02_dp ]

  !! Construct required arrays for calculating gas mixtures
  real(dp), allocatable, dimension(:) :: d_g, LJ_g, molg_g, eta_g

  !$omp threadprivate(d_g, LJ_g, molg_g, eta_g)

  public :: mini_cloud_vf
  private :: eta_construct, exp_moment_vf, v_particle, digamma, trigamma, slip_A

  contains

  subroutine mini_cloud_vf(T_in, P_in, grav_in, mu_in, bg_VMR_in, rho_d, sp_bg, & 
    & ndust, q_0, q_1, v_f)
    implicit none

    ! Input variables
    integer, intent(in) :: ndust
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, q_0
    real(dp), dimension(:), intent(in) :: bg_VMR_in
    real(dp), dimension(ndust), intent(in) :: rho_d, q_1

    real(dp), dimension(2), intent(out) :: v_f

    integer :: n_bg
    integer :: k
    real(dp) :: T, mu, nd_atm, rho, p, grav, mfp, eta
    real(dp), allocatable, dimension(:) :: VMR_bg
    real(dp) :: m_c, N_c, rho_c_t, rho_d_m, m_seed, V_tot
    real(dp), dimension(ndust) :: rho_c

    real(dp), parameter :: N_c_min = 1.0e-20_dp, rho_c_min = 1.0e-40_dp
    real(dp), parameter :: q_active = 2.0e-30_dp   ! Minimum q_1 for clouds

    !! Find the number density of the atmosphere
    T = T_in             ! Convert temperature to K
    p = P_in * 10.0_dp   ! Convert pascal to dyne cm-2

    !! Number density [cm-3] of layer
    nd_atm = p/(kb*T)  

    n_bg = size(bg_VMR_in)
    allocate(VMR_bg(n_bg))
    VMR_bg(:) = bg_VMR_in(:)

    !! Change mu_in to mu
    mu = mu_in ! Convert mean molecular weight to mu [g mol-1]

    !! Change gravity to cgs [cm s-2]
    grav = grav_in * 100.0_dp

    !! Mass density of layer
    rho = (p*mu*amu)/(kb * T) ! Mass density [g cm-3]

    !! Zero velocity if little amount of clouds
    if ((sum(q_1(:)) <= q_active) .or. (q_0*nd_atm <= N_c_min) .or. (sum(q_1(:)*rho) <= rho_c_min)) then
      v_f(:) = 0.0_dp
      return
    end if

    !! Calculate dynamical viscosity for this layer - do square root mixing law from Rosner 2012
    call eta_construct(n_bg, sp_bg, VMR_bg, T, eta)

    !! Calculate mean free path for this layer
    mfp = (2.0_dp*eta/rho) * sqrt((pi * mu)/(8.0_dp*R_gas*T))

    !! Seed particle mass - assumed first index of rho_d
    m_seed = V_seed * rho_d(1)

    N_c = q_0*nd_atm
    rho_c(:) = q_1(:)*rho
    rho_c_t = sum(rho_c(:))

    if ((sum(q_1(:)) <= q_active) .or. &
        (N_c <= N_c_min) .or. (rho_c_t <= rho_c_min)) then
      v_f(:) = 0.0_dp
      deallocate(d_g, LJ_g, molg_g, eta_g)
      return
    end if

    !! Mean mass of particle
    m_c = max(rho_c_t/N_c,m_seed)

    !! Bulk density of compact internally mixed particles from additive material volumes
    V_tot = sum(rho_c(:)/rho_d(:))
    if (V_tot > 0.0_dp) then
      rho_d_m = rho_c_t/V_tot
    else
      rho_d_m = rho_d(1)
    end if

    !! Moment weighted settling velocities
    do k = 0, 1
      v_f(k+1) = exp_moment_vf(k, m_c, rho_d_m, rho, eta, mfp, grav)
    end do

    deallocate(d_g, LJ_g, molg_g, eta_g)

  end subroutine mini_cloud_vf

    !! eta for background gas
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

    allocate(d_g(n_bg), LJ_g(n_bg), molg_g(n_bg), eta_g(n_bg))

    do i = 1, n_bg
      select case(sp_bg(i))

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
    
    !! Davidson (1993) mixing rule
    
    !! First calculate each species eta
    do i = 1, n_bg
      eta_g(i) = (5.0_dp/16.0_dp) * (sqrt(pi*(molg_g(i)*amu)*kb*T)/(pi*d_g(i)**2)) &
        & * ((((kb*T)/LJ_g(i))**(0.16_dp))/1.22_dp)
    end do

    !! Calculate y values
    bot = 0.0_dp
    do i = 1, n_bg
      bot = bot + VMR_bg(i) * sqrt(molg_g(i))
    end do
    y(:) = (VMR_bg(:) * sqrt(molg_g(:)))/bot

    !! Calculate fluidity following Davidson equation
    eta_out = 0.0_dp
    do i = 1, n_bg
      do j = 1, n_bg
        Eij = ((2.0_dp*sqrt(molg_g(i)*molg_g(j)))/(molg_g(i) + molg_g(j)))**0.375_dp
        part = (y(i)*y(j))/(sqrt(eta_g(i)*eta_g(j))) * Eij
        eta_out = eta_out + part
      end do
    end do

    !! Viscosity is inverse fluidity
    eta_out = 1.0_dp/eta_out

  end subroutine eta_construct

  !! Moment weighted settling velocity for the exponential distribution
  real(dp) function exp_moment_vf(k, m_c, rho_d, rho, eta, mfp, grav) result(v_k)
    implicit none

    integer, intent(in) :: k
    real(dp), intent(in) :: m_c, rho_d, rho, eta, mfp, grav

    integer :: i
    real(dp) :: a, u_lo, u_hi, hw, mid, r, wt, wsum, vsum, lw_max
    real(dp), dimension(nq) :: uq, lw

    a = 1.0_dp + real(k,dp)
    u_lo = digamma(a) - 6.0_dp*sqrt(trigamma(a))
    u_hi = log(a + 7.0_dp*sqrt(a) + 15.0_dp)
    hw = 0.5_dp*(u_hi - u_lo)
    mid = 0.5_dp*(u_hi + u_lo)

    !! Log weights, normalised to avoid overflow
    uq(:) = hw*gl_x(:) + mid
    lw(:) = a*uq(:) - exp(uq(:))
    lw_max = maxval(lw)

    wsum = 0.0_dp
    vsum = 0.0_dp
    do i = 1, nq
      r = ((3.0_dp*m_c*exp(uq(i)))/(4.0_dp*pi*rho_d))**third
      wt = gl_w(i)*exp(lw(i) - lw_max)
      wsum = wsum + wt
      vsum = vsum + wt*v_particle(r, rho_d, rho, eta, mfp, grav)
    end do

    v_k = max(vsum/wsum, 1.0e-30_dp)

  end function exp_moment_vf

  !! Settling velocity of a single particle
  pure real(dp) function v_particle(r, rho_d, rho, eta, mfp, grav) result(v)
    implicit none

    real(dp), intent(in) :: r, rho_d, rho, eta, mfp, grav
    real(dp) :: Kn, beta, Rey, delta_rho

    Kn = mfp/r
    delta_rho = max(rho_d - rho, 0.0_dp)
    beta = 1.0_dp + Kn*slip_A(Kn)
    Rey = (1.0_dp + ((0.45_dp*grav*r**3*rho*delta_rho)/(54.0_dp*eta**2))**(0.4_dp))**(-1.25_dp)
    v = (2.0_dp*beta*grav*r**2*delta_rho)/(9.0_dp*eta) * Rey

  end function v_particle

  !! Digamma function
  pure real(dp) function digamma(a_in) result(psi)
    implicit none
    real(dp), intent(in) :: a_in
    real(dp) :: a, f
    a = a_in
    psi = 0.0_dp
    do while (a < 6.0_dp)
      psi = psi - 1.0_dp/a
      a = a + 1.0_dp
    end do
    f = 1.0_dp/(a*a)
    psi = psi + log(a) - 0.5_dp/a - f*(1.0_dp/12.0_dp - f*(1.0_dp/120.0_dp - f*(1.0_dp/252.0_dp)))
  end function digamma

  !! Trigamma function
  pure real(dp) function trigamma(a_in) result(psi1)
    implicit none
    real(dp), intent(in) :: a_in
    real(dp) :: a, f
    a = a_in
    psi1 = 0.0_dp
    do while (a < 6.0_dp)
      psi1 = psi1 + 1.0_dp/(a*a)
      a = a + 1.0_dp
    end do
    f = 1.0_dp/(a*a)
    psi1 = psi1 + 1.0_dp/a + 0.5_dp*f + f/a*(1.0_dp/6.0_dp - f*(1.0_dp/30.0_dp - f*(1.0_dp/42.0_dp)))
  end function trigamma

  !! Cunningham slip coefficient (Jung et al. 2012), beta = 1 + A*Kn
  elemental real(dp) function slip_A(Kn)
    implicit none
    real(dp), intent(in) :: Kn
    slip_A = 1.165_dp + 0.480_dp*exp(-1.001_dp/max(Kn, 1.0e-30_dp))
  end function slip_A

end module mini_cloud_vf_mod
