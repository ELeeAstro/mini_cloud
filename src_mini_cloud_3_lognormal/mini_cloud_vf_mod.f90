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

  !! Construct required arrays for calculating gas mixtures
  real(dp), allocatable, dimension(:) :: d_g, LJ_g, molg_g, eta_g

  !$omp threadprivate(d_g, LJ_g, molg_g, eta_g)

  public :: mini_cloud_vf
  private :: eta_construct

  contains

  subroutine mini_cloud_vf(T_in, P_in, grav_in, mu_in, bg_VMR_in, rho_d, sp_bg, q_0, q_1, q_2, v_f)
    implicit none

    ! Input variables
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, rho_d, q_0, q_1, q_2
    real(dp), dimension(:), intent(in) :: bg_VMR_in

    real(dp), dimension(3), intent(out) :: v_f

    integer :: n_bg
    real(dp) :: T, mu, nd_atm, rho, p, grav, mfp, eta, cT
    real(dp), allocatable, dimension(:) :: VMR_bg
    real(dp) :: N_c, rho_c, Z_c, lnsig2, lnsig, sig
    real(dp) :: m_med, m_c, r_med, r_c, m_c2, r_c2, r_n, m_seed
    real(dp) :: vf_s, vf_e, fx, Rey, St, Ep, exp_fac, delta_rho

    real(dp) :: Kn, Kn_m, Kn_m2, Kn_b, Kn_n

    real(dp), parameter :: A = 1.639_dp
    real(dp), parameter :: N_c_min = 1.0e-20_dp      ! cm^-3   (only guards division by ~0; tracer floor gives N_c >~ 1e-15)
    real(dp), parameter :: rho_c_min = 1.0e-40_dp    ! g cm^-3 (only guards division by ~0; tracer floor gives rho_c >~ 1e-39)
    real(dp), parameter :: m_num_min = 1.0e-300_dp, r_num_min = 1.0e-30_dp
    real(dp), parameter :: q_active = 2.0e-30_dp   ! condensed-mass (q_1) activity threshold, 2x the 1e-30 tracer floor. q_0 is not tested: mass with q_0 at the floor must still settle

    !! Find the number density of the atmosphere
    T = T_in             ! Convert temperature to K
    p = P_in * 10.0_dp   ! Convert pascal to dyne cm-2

    !! Number density [cm-3] of layer
    nd_atm = p/(kb*T)  

    !! Zero velocity if little amount of clouds
    ! if (q_0*nd_atm < 1e-10_dp) then
    !   v_f = 0.0_dp
    !   return
    ! end if

    n_bg = size(bg_VMR_in)
    allocate(VMR_bg(n_bg))
    VMR_bg(:) = bg_VMR_in(:)

    !! Change mu_in to mu
    mu = mu_in ! Convert mean molecular weight to mu [g mol-1]

    !! Change gravity to cgs [cm s-2]
    grav = grav_in * 100.0_dp

    !! Mass density of layer
    rho = (p*mu*amu)/(kb * T) ! Mass density [g cm-3]

    !! Thermal velocity
    cT = sqrt((2.0_dp * kb * T) / (mu * amu))

    !! Calculate dynamical viscosity for this layer - do square root mixing law from Rosner 2012
    call eta_construct(n_bg, sp_bg, VMR_bg, T, eta)

    !! Calculate mean free path for this layer
    mfp = (2.0_dp*eta/rho) * sqrt((pi * mu)/(8.0_dp*R_gas*T))

    m_seed = V_seed * rho_d

    N_c = q_0 * nd_atm
    rho_c = q_1 * rho
    Z_c = q_2 * rho**2

    !! Cloud-free or inconsistent moments: no settling (same thresholds as mini_cloud_vf_num_mod)
    if ((q_1 <= q_active) .or. &
        (N_c <= N_c_min) .or. (rho_c <= rho_c_min)) then
      v_f(:) = 0.0_dp
      deallocate(d_g, LJ_g, molg_g, eta_g)
      return
    end if

    !! N Z / M^2 >= 1 for any real distribution; floor Z so the width diagnostic stays defined
    Z_c = max(Z_c, rho_c**2 / N_c)

    !! Calculate log(sigma_g)**2
    lnsig = sqrt(max(log((N_c*Z_c)/(rho_c**2)),0.0_dp))
    sig = max(exp(lnsig),1.01_dp)
    sig = min(sig,27.0_dp)

    lnsig2 = log(sig)**2

    !! Mean mass of particle
    m_c = max(rho_c/N_c, m_seed)
    m_med = max(m_c * exp(-0.5_dp * lnsig2), m_num_min)
    m_c2 = max(Z_c/rho_c, m_seed)

    !! Mass weighted mean radii of particle
    r_med = max(((3.0_dp*m_med)/(4.0_dp*pi*rho_d))**(third), r_num_min)
    r_n = max(r_med * exp(1.0_dp/18.0_dp * lnsig2), r_num_min)
    r_c = max(((3.0_dp*m_c)/(4.0_dp*pi*rho_d))**(third), r_seed)
    r_c2 = max(((3.0_dp*m_c2)/(4.0_dp*pi*rho_d))**(third), r_seed)


    !! Monodisperse Knudsen number
    Kn = mfp/r_med
    Kn_b = min(Kn, 100.0_dp)

    !! Population averaged Knudsen number for n, m and m^2
    Kn_n = Kn * exp(1.0_dp/18.0_dp * lnsig2)
    Kn_m = Kn * exp(-5.0_dp/18.0_dp * lnsig2)
    Kn_m2 = Kn * exp(-11.0_dp/18.0_dp * lnsig2)

    !! Now find moment dependent settling velocities
    delta_rho = max(rho_d - rho, 0.0_dp)
    St = (2.0_dp * grav * r_med**2 * delta_rho)/(9.0_dp * eta)
    Ep = (sqrt(pi)*grav*delta_rho*r_med)/(2.0_dp*cT*rho)

    !! Zeroth moment
    !! Settling velocity (Stokes regime)
    Rey = (1.0_dp + ((0.45_dp*grav*r_n**3*rho*delta_rho)/(54.0_dp*eta**2))**(0.4_dp))**(-1.25_dp)
    exp_fac = exp(2.0_dp/9.0_dp * lnsig2) + A*Kn_b*exp(1.0_dp/18.0_dp * lnsig2)
    vf_s = St * exp_fac * Rey

    !! Settling velocity (Epstein regime)
    exp_fac = exp(1.0_dp/18.0_dp * lnsig2)
    vf_e = Ep * exp_fac

    !! tanh interpolation function
    fx = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Kn_n)))

    !! Interpolation for settling velocity
    v_f(1) = fx*vf_s + (1.0_dp - fx)*vf_e

    !! First moment
    !! Settling velocity (Stokes regime)
    Rey = (1.0_dp + ((0.45_dp*grav*r_c**3*rho*delta_rho)/(54.0_dp*eta**2))**(0.4_dp))**(-1.25_dp)
    exp_fac = exp(8.0_dp/9.0_dp * lnsig2) + A*Kn_b*exp(7.0_dp/18.0_dp * lnsig2)
    vf_s = St * exp_fac * Rey

    !! Settling velocity (Epstein regime)
    exp_fac = exp(7.0_dp/18.0_dp * lnsig2)
    vf_e = Ep * exp_fac

    !! tanh interpolation function
    fx = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Kn_m)))

    !! Interpolation for settling velocity
    v_f(2) = fx*vf_s + (1.0_dp - fx)*vf_e

    !! Second moment
    !! Settling velocity (Stokes regime)
    Rey = (1.0_dp + ((0.45_dp*grav*r_c2**3*rho*delta_rho)/(54.0_dp*eta**2))**(0.4_dp))**(-1.25_dp)
    exp_fac = exp(14.0_dp/9.0_dp * lnsig2) + A*Kn_b*exp(13.0_dp/18.0_dp * lnsig2)
    vf_s = St * exp_fac * Rey

    !! Settling velocity (Epstein regime)
    exp_fac = exp(13.0_dp/18.0_dp * lnsig2)
    vf_e = Ep * exp_fac

    !! tanh interpolation function
    fx = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Kn_m2)))

    !! Interpolation for settling velocity
    v_f(3) = fx*vf_s + (1.0_dp - fx)*vf_e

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
        Eij = ((2.0_dp*sqrt(molg_g(i)*molg_g(j)))/(molg_g(i) + molg_g(j)))**0.375
        part = (y(i)*y(j))/(sqrt(eta_g(i)*eta_g(j))) * Eij
        eta_out = eta_out + part
      end do
    end do

    !! Viscosity is inverse fluidity
    eta_out = 1.0_dp/eta_out

  end subroutine eta_construct

end module mini_cloud_vf_mod
