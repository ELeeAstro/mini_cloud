module mini_cloud_3_gamma_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  use gamma_func_mod, only : up_inc_gam
  implicit none

  ! Fortran 2008 intrinsic precisions - recommended if possible
  !integer, parameter :: sp = REAL32
  integer, parameter :: dp = REAL64
  !integer, parameter :: qp = REAL128

  !! Constants
  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: R_gas = 8.31446261815324e7_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp
  real(dp), parameter :: Avo = 6.02214076e23_dp
  real(dp), parameter :: eV = 1.60217663e-12_dp
  real(dp), parameter :: third = 1.0_dp/3.0_dp
  real(dp), parameter :: twothird = 2.0_dp/3.0_dp

  !! Conversions to dyne
  real(dp), parameter :: bar = 1.0e6_dp ! bar to dyne
  real(dp), parameter :: atm = 1.01325e6_dp ! atm to dyne
  real(dp), parameter :: pa = 10.0_dp ! pa to dyne
  real(dp), parameter :: mmHg = 1333.22387415_dp  ! mmHg to dyne

  !! Global variables
  real(dp) :: T, mu, nd_atm, rho, p, grav, Rd, Rd_v
  real(dp) :: p_vap, vth, sig, D

  !! Cloud global constants - some passed into from main
  real(dp) :: rho_d, mol_w_sp
  real(dp) :: r0, V0, m0, d0 ! Unit mass and volume
  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3
  real(dp) :: m_seed
  real(dp) :: alp = 1.0_dp

  real(dp) :: mfp, eta, nu_kin, cT

  !$omp threadprivate(T, mu, nd_atm, rho, p, grav, Rd, Rd_v)
  !$omp threadprivate(p_vap, vth, sig, D)
  !$omp threadprivate(r0, V0, m0, d0, m_seed)
  !$omp threadprivate(mfp, eta, nu_kin, cT)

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

  public :: mini_cloud_3_gamma, RHS_mom, jac_dum
  private :: calc_coal, calc_coag, calc_cond, calc_hom_nuc, calc_seed_evap, &
    & p_vap_sp, surface_tension, eta_construct

  contains

  subroutine mini_cloud_3_gamma(ilay, T_in, P_in, grav_in, mu_in, bg_VMR_in, t_end, sp, sp_bg, q_v, q_0, q_1, q_2)
    implicit none

    ! Input variables
    integer, intent(in) :: ilay
    character(len=20), intent(in) :: sp
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, t_end
    real(dp), dimension(:), intent(in) :: bg_VMR_in

    ! Input/Output tracer values
    real(dp), intent(inout) :: q_v, q_0, q_1, q_2

    integer :: ncall

    ! Time controls
    real(dp) :: t_now

    ! DLSODE variables
    integer :: n_eq
    real(dp), allocatable, dimension(:) :: y
    real(dp), allocatable, dimension(:) :: rwork
    integer, allocatable, dimension(:) :: iwork
    integer :: itol, itask, istate, iopt, mf
    integer :: rworkdim, iworkdim
    real(dp) :: rtol, atol

    !! Work variables
    integer :: n_bg
    real(dp), allocatable, dimension(:) :: VMR_bg

    !! Alter input values to mini-cloud units
    !! (note, some are obvious not not changed in case specific models need different conversion factors)
    n_eq = 4

    !! Find the number density of the atmosphere
    T = T_in             ! Convert temperature to K
    p = P_in * 10.0_dp   ! Convert pascal to dyne cm-2

    !! Allocate bg gas VMR
    n_bg = size(bg_VMR_in)
    allocate(VMR_bg(n_bg))
    VMR_bg(:) = bg_VMR_in(:)

    !! Change mu_in to mu
    mu = mu_in ! Convert mean molecular weight to mu [g mol-1]

    !! Change gravity to cgs [cm s-2]
    grav = grav_in * 100.0_dp

    !! Number density [cm-3] of layer
    nd_atm = p/(kb*T)  

    !! Mass density of layer
    rho = (p*mu*amu)/(kb * T) ! Mass density [g cm-3]

    !! Thermal velocity
    cT = sqrt((2.0_dp * kb * T) / (mu * amu))

    !! Specific gas constant of layer [erg g-1 K-1]
    Rd = R_gas/mu

    !! Specific gas constant of vapour [erg g-1 K-1]
    Rd_v = R_gas/mol_w_sp

    !! Calculate dynamical viscosity for this layer
    call eta_construct(n_bg, sp_bg, VMR_bg, T, eta)

    !! Mixture kinematic viscosity
    nu_kin= eta/rho

    !! Calculate mean free path for this layer
    mfp = (2.0_dp*eta/rho) * sqrt((pi * mu)/(8.0_dp*R_gas*T))

    !! Basic cloud properties
    m0 = mol_w_sp * amu
    V0 = m0 / rho_d
    r0 = ((3.0_dp*V0)/(4.0_dp*pi))**(third)
    m_seed = V_seed * rho_d
    d0 = 2.0_dp * r0

    !! Saturation vapour pressure
    p_vap = p_vap_sp(sp, T)

    !! Thermal velocity
    vth = sqrt((kb*T)/(2.0_dp*pi*m0))

    !! Gaseous diffusion constant
    D = 5.0_dp/(16.0_dp*Avo*d0**2*rho) * sqrt((R_gas*T*mu)/(2.0_dp*pi) * (mol_w_sp + mu)/mol_w_sp)

    !! Surface tension of material
    sig = surface_tension(sp, T)

    ! -----------------------------------------
    ! ***  parameters for the DLSODE solver  ***
    ! -----------------------------------------

    itask = 1
    istate = 1
    iopt = 1

    ! Problem is stiff (usual)
    ! mf = 21 - full jacobian matrix with jacobian save
    ! mf = 22 - internal calculated jacobian
    mf = 22
    rworkdim = 22 + 9*n_eq + n_eq**2
    iworkdim = 20 + n_eq
    allocate(rwork(rworkdim), iwork(iworkdim))

    itol = 1
    rtol = 1.0e-3_dp           ! Relative tolerances for each scalar
    atol = 1.0e-30_dp               ! Absolute tolerance for each scalar (floor value)

    rwork(:) = 0.0_dp
    iwork(:) = 0

    rwork(1) = 0.0_dp               ! Critical T value (don't integrate past time here)
    rwork(5) = 0.0_dp              ! Initial starting timestep (start low, will adapt in DLSODE)
    rwork(6) = 0.0_dp       ! Maximum timestep

    iwork(5) = 0               ! Max order required
    iwork(6) = 1000000               ! Max number of internal steps
    iwork(7) = 1                ! Number of error messages


    allocate(y(n_eq))

    !! Give tracer values to y
    y(1) = q_0
    y(2) = q_1
    y(3) = q_2
    y(4) = q_v 

    !! Limit y values
    y(:) = max(y(:),1e-30_dp)

    t_now = 0.0_dp

    ! Set the printing flag
    ! 0 = no printing, 1 = printing
    call xsetf(0)

    ncall = 0

    do while ((t_now < t_end) .and. (ncall < 100))

      call DLSODE (RHS_mom, n_eq, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_dum, mf)

      ncall = ncall + 1

      if (istate < 0) then
        print*, 'dlsode: ', istate, ilay, t_now
        exit
      end if

    end do

    !! Limit y values
    y(:) = max(y(:),1e-30_dp)

    !! Give y values to tracers
    q_0 = y(1)
    q_1 = y(2)
    q_2 = y(3)
    q_v = y(4)

    deallocate(y, rwork, iwork, d_g, LJ_g, molg_g, eta_g, VMR_bg)

  end subroutine mini_cloud_3_gamma

  subroutine RHS_mom(n_eq, time, y, f)
    implicit none

    integer, intent(in) :: n_eq
    real(dp), intent(inout) :: time
    real(dp), dimension(n_eq), intent(in) :: y
    real(dp), dimension(n_eq), intent(out) :: f

    real(dp) :: f_cond1, f_cond2
    real(dp) :: f_nuc_hom, f_seed_evap
    real(dp) :: f_coal0, f_coag0, f_coal2, f_coag2
    real(dp) :: m_c, r_c, r_n, sat, vf_s, vf_e
    real(dp), dimension(2) :: vf
    real(dp) :: p_v, n_v, fx, N_c, rho_c, Z_c, rho_v

    real(dp) :: Rey, Ep, St, gam_fac, lgnu, lgnu1, lgnu2
    real(dp) :: sig2, lam, nu, Kn, Kn_m, Kn_m2, Kn_b, Kn_n

    real(dp) :: gi_m1_3, x_seed
    real(dp), dimension(n_eq) :: y_eval

    real(dp), parameter :: A = 1.639_dp

    !! In this routine, you calculate the instantaneous new fluxes (f) for each moment
    !! The current values of each moment (y) are typically kept constant
    !! Basically, you solve for the RHS of the ODE for each moment

    !! Limit y values
    y_eval(:) = max(y(:),1e-30_dp)

    !! Convert y to real physical numbers to calculate f
    N_c = y_eval(1)*nd_atm ! Convert to real number density
    rho_c = y_eval(2)*rho   ! Convert to real mass density
    Z_c = y_eval(3)*rho**2   ! Convert to real mass density
    rho_v = y_eval(4)*rho   ! Convert to real mass density

    !! Find the true vapour VMR
    p_v = rho_v * Rd_v * T     !! Pressure of vapour
    n_v = p_v/(kb*T)        !! Number density of vapour

    !! Mean mass of particle
    m_c = max(rho_c/N_c, m_seed)

    !! Calculate lambda and nu gamma distribution parameters
    sig2 = max(Z_c/N_c - (rho_c/N_c)**2,m_seed**2)
    nu = max(m_c**2/sig2,0.01_dp)
    nu = min(nu,100.0_dp)
    lam = max(m_seed,m_c/nu)

    x_seed = m_seed

    lgnu  = log_gamma(nu)
    lgnu1 = log_gamma(nu + 1.0_dp)
    lgnu2 = log_gamma(nu + 2.0_dp)

    !! Mass and number weighted mean radius of particle
    r_c = max(((3.0_dp*m_c)/(4.0_dp*pi*rho_d))**(third), r_seed)
    r_n = max(r_c * nu**(-1.0_dp/3.0_dp) * exp(log_gamma(nu + 1.0_dp/3.0_dp) - lgnu), r_seed)


    !! Knudsen number
    Kn = mfp/r_c
    Kn_b = min(Kn, 100.0_dp)

    !! Population averaged Knudsen number for n, m and m^2
    if (nu > 1.0_dp/3.0_dp) then
      ! Ok to use gamma function
      Kn_n = Kn * nu**(1.0_dp/3.0_dp) * &
        & exp(log_gamma(nu - 1.0_dp/3.0_dp) - lgnu)
    else
      ! Use incomplete gamma function recurrence relation to avoid negative arguments
      gi_m1_3 = (up_inc_gam(nu-1.0/3.0_dp+1.0_dp,x_seed) - x_seed**(nu-1.0_dp/3.0_dp)*exp(-x_seed))/(nu - 1.0_dp/3.0_dp)
      Kn_n = Kn * nu**(1.0_dp/3.0_dp) * &
      & exp(log(gi_m1_3) - lgnu)
    end if
    Kn_m = Kn * nu**(1.0_dp/3.0_dp) * &
      & exp(log_gamma(nu + 2.0_dp/3.0_dp) - lgnu1)
    Kn_m2 = Kn * nu**(1.0_dp/3.0_dp) * & 
      & exp(log_gamma(nu + 5.0_dp/3.0_dp) - lgnu2)


    !! Now find moment dependent settling velocities
    St = (2.0_dp * grav * r_c**2 * (rho_d - rho))/(9.0_dp * eta) 
    Ep = (sqrt(pi)*grav*rho_d*r_c)/(2.0_dp*cT*rho)

    !! Zeroth moment
    !! Settling velocity (Stokes regime)
    Rey = (1.0_dp + ((0.45_dp*grav*r_n**3*rho*rho_d)/(54.0_dp*eta**2))**(0.4_dp))**(-1.25_dp)
    gam_fac = (nu**(-2.0/3.0) * exp(log_gamma(nu + 2.0_dp/3.0_dp) - lgnu) & 
      & + A*Kn_b*nu**(-1.0/3.0) * exp(log_gamma(nu + 1.0_dp/3.0_dp) - lgnu))
    vf_s = St * gam_fac * Rey

    !! Settling velocity (Epstein regime)
    gam_fac =  (nu**(-1.0/3.0) * exp(log_gamma(nu + 1.0_dp/3.0_dp) - lgnu))
    vf_e = Ep * gam_fac

    !! tanh interpolation function
    fx = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Kn_n)))

    !! Interpolation for settling velocity
    vf(1) = fx*vf_s + (1.0_dp - fx)*vf_e
    vf(1) = max(vf(1),1e-30_dp)

    !! First moment
    !! Settling velocity (Stokes regime)
    Rey = (1.0_dp + ((0.45_dp*grav*r_c**3*rho*rho_d)/(54.0_dp*eta**2))**(0.4_dp))**(-1.25_dp)
    gam_fac = (nu**(-2.0/3.0) * exp(log_gamma(nu + 5.0_dp/3.0_dp) - lgnu1) & 
      & + A*Kn_b*nu**(-1.0/3.0) * exp(log_gamma(nu + 4.0_dp/3.0_dp) - lgnu1))
    vf_s = St * gam_fac * Rey

    !! Settling velocity (Epstein regime)
    gam_fac =  (nu**(-1.0/3.0) * exp(log_gamma(nu + 4.0_dp/3.0_dp) - lgnu1))
    vf_e = Ep * gam_fac

    !! tanh interpolation function
    fx = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Kn_m)))

    !! Interpolation for settling velocity
    vf(2) = fx*vf_s + (1.0_dp - fx)*vf_e
    vf(2) = max(vf(2),1e-30_dp)

    !! Find supersaturation ratio
    sat = p_v/p_vap

    !! Calculate condensation rate
    call calc_cond(r_c, Kn, Kn_m, Kn_m2, n_v, sat, nu, f_cond1, f_cond2)

    !! Calculate homogenous nucleation rate
    call calc_hom_nuc(sat, n_v, f_nuc_hom)

    !! Calculate seed particle evaporation rate
    call calc_seed_evap(N_c, m_c, f_cond1, f_seed_evap)

    !! Calculate the coagulation rate
    call calc_coag(m_c, r_c, nu, Kn, x_seed, f_coag0, f_coag2)

    !! Calculate the coalescence rate
    call calc_coal(r_c, r_n, vf, nu, Kn_n, Kn_m, f_coal0, f_coal2)

    !! Calculate final net flux rate for each moment and vapour
    f(1) = (f_nuc_hom + f_seed_evap) + (f_coag0 + f_coal0)*N_c**2
    f(2) = m_seed*(f_nuc_hom  + f_seed_evap) + f_cond1*N_c
    f(3) = m_seed**2*(f_nuc_hom  + f_seed_evap) + 2.0_dp*f_cond2*rho_c + (f_coag2 + f_coal2)*rho_c**2
    f(4) = -f(2)

    !! Convert f to ratios
    f(1) = f(1)/nd_atm
    f(2) = f(2)/rho
    f(3) = f(3)/rho**2
    f(4) = f(4)/rho
      
  end subroutine RHS_mom

  !! Condensation and evaporation
  subroutine calc_cond(r_c, Kn, Kn_m, Kn_m2, n_v, sat, nu_in, dmdt1, dmdt2)
    implicit none

    real(dp), intent(in) :: r_c, Kn, Kn_m, Kn_m2, n_v, sat, nu_in

    real(dp), intent(out) :: dmdt1, dmdt2

    real(dp) :: dmdt_low1, dmdt_high1, dmdt_low2, dmdt_high2
    real(dp) :: c_facl1, c_facg1, lgnu, lgnu1, nuth, nu2th
    real(dp) :: nu, Knd_m, Knd_m2, fx_m, fx_m2, Kn_crit_m, Kn_crit_m2

    !gnu = gamma(nu)
    !gnu1 = gamma(nu+1.0_dp)

    nu = nu_in

    lgnu  = log_gamma(nu)
    lgnu1 = log_gamma(nu + 1.0_dp)

    nuth = nu**(-1.0_dp/3.0_dp)
    nu2th = nu**(-2.0_dp/3.0_dp)

    !! Diffusive limited regime (Kn << 1) [g s-1]
    c_facl1 = 4.0_dp * pi * r_c * D * m0 * n_v * (1.0_dp - 1.0_dp/sat)
    dmdt_low1 = c_facl1 * nuth * exp(log_gamma(nu + 1.0_dp/3.0_dp) - lgnu)
    dmdt_low2 = c_facl1 * nuth * exp(log_gamma(nu + 4.0_dp/3.0_dp) - lgnu1)

    !! Free molecular flow regime (Kn >> 1) [g s-1]
    c_facg1 = 4.0_dp * pi * r_c**2 * vth * m0 * n_v * alp * (1.0_dp - 1.0_dp/sat)
    dmdt_high1 = c_facg1 * nu2th * exp(log_gamma(nu + 2.0_dp/3.0_dp) - lgnu)
    dmdt_high2 = c_facg1 * nu2th * exp(log_gamma(nu + 5.0_dp/3.0_dp) - lgnu1)

    !! Critical Knudsen number
    Kn_crit_m = Kn*(dmdt_high1/dmdt_low1)
    Kn_crit_m2 = Kn*(dmdt_high2/dmdt_low2)

    !! Kn' (Woitke & Helling 2003)
    Knd_m = Kn_m/Kn_crit_m
    Knd_m2 = Kn_m2/Kn_crit_m2

    !! tanh interpolation function
    fx_m = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Knd_m)))
    fx_m2 = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Knd_m2)))

    !! Mass change rate
    dmdt1 = dmdt_low1 * fx_m + dmdt_high1 * (1.0_dp - fx_m)
    dmdt2 = dmdt_low2 * fx_m2 + dmdt_high2 * (1.0_dp - fx_m2)

  end subroutine calc_cond

  !! Classical nucleation theory (CNT)
  subroutine calc_hom_nuc(sat, n_v, J_hom)
    implicit none

    real(dp), intent(in) :: sat, n_v

    real(dp), intent(out) :: J_hom

    real(dp) :: ln_ss, theta_inf, N_inf, N_star, N_star_1, dg_rt, Zel, tau_gr
    real(dp) :: f0, kbT

    real(dp), parameter :: alpha = 1.0_dp
    real(dp), parameter :: Nf = 5.0_dp

    if (sat > 1.0_dp) then

      ! Efficency Variables
      ln_ss = log(sat) ! Natural log of saturation ratio
      f0 = 4.0_dp * pi * r0**2 ! Monomer Area
      kbT = kb * T         ! kb * T

      !! Find Nstar, theta_inf -> Dg/RT (Eq. 11 Lee et al. (2015a))
      theta_inf = (f0 * sig)/(kbT)  !Theta_infty eq.8 (Lee et al. (2015a)
      N_inf = (((twothird) * theta_inf) / ln_ss)**3

      !! Gail et al. (2014) ! note, typo in Lee et al. (2015a)
      N_star = 1.0_dp + (N_inf / 8.0_dp) &
        & * (1.0_dp + sqrt(1.0_dp + 2.0_dp*(Nf/N_inf)**third) &
        & - 2.0_dp*(Nf/N_inf)**third)**3
      N_star = max(1.00001_dp, N_star) ! Ensure no div 0
      N_star_1 = N_star - 1.0_dp

      !! delta G (N_star) / RT (Eq. 11 Lee et al. (2015a))
      dg_rt = theta_inf * (N_star_1 / (N_star_1**third + Nf**third))

      !! Calculate Zeldovich factor at N_star (Eq. 9 Lee et al. (2015a))
      Zel = sqrt((theta_inf / (9.0_dp * pi * (N_star_1)**(4.0_dp/3.0_dp))) &
        & * ((1.0_dp + 2.0_dp*(Nf/N_star_1)**third)/(1.0_dp + (Nf/N_star_1)**third)**3))

      !! Calculate !!inverse!! of tau_gr
      tau_gr = (f0 * N_star**(twothird)) * alpha * sqrt(kbT &
        & / (2.0_dp * pi * mol_w_sp * amu)) * n_v

      !! Finally calculate J_star [cm-3 s-1] ! Note underfloat limiter here
      J_hom = n_v * tau_gr * Zel * exp(max(-300.0_dp, N_star_1*ln_ss - dg_rt))

      if (J_hom < 1e-10_dp) then
        J_hom = 0.0_dp
      end if
      
    else 
      !! Unsaturated, zero nucleation
      J_hom = 0.0_dp
    end if
    
  end subroutine calc_hom_nuc

  !! Seed particle evaporation
  subroutine calc_seed_evap(N_c, m_c, f_cond, J_evap)
    implicit none

    real(dp), intent(in) :: N_c
    real(dp), intent(in) :: m_c, f_cond

    real(dp), intent(out) :: J_evap

    real(dp) :: tau_evap

    if ((f_cond >= 0.0_dp)) then

      !! If growing or too little number density then evaporation can't take place
      J_evap = 0.0_dp

    else 

      !! Check if average mass is around 0.1% the seed particle mass
      !! This means the core is (probably) exposed to the air and can evaporate freely
      if (m_c <= (1.001_dp * m_seed)) then
        tau_evap = 0.1_dp !m_c/abs(f_cond)
        !! Seed particle evaporation rate [cm-3 s-1]
        J_evap = -N_c/tau_evap
      else
        !! There is still some mantle to evaporate from
        J_evap = 0.0_dp
      end if

    end if

  end subroutine calc_seed_evap

  !! Particle-particle Brownian coagulation
  subroutine calc_coag(m_c, r_c, nu_in, Kn_in, x_seed, f_coag0, f_coag2)
    implicit none

    real(dp), intent(in) :: m_c, r_c, nu_in, Kn_in, x_seed

    real(dp), intent(out) :: f_coag0, f_coag2

    real(dp) :: nu, lgnu, lgnu1

    real(dp) :: Knd0, phi0, Kl0, Kh0, nu_fac_l_0, nu_fac_h_0
    real(dp) :: Knd2, phi2, Kl2, Kh2, nu_fac_l_2, nu_fac_h_2

    real(dp) :: Kn
    real(dp), parameter :: A = 1.639_dp, H = 1.0_dp/sqrt(2.0_dp)

    !! Efficency variables
    real(dp) :: gi_m1_3, gi_m2_3, gi_m1_2, gi_m1_6

    !! Limit Kn to avoid large overshoot of Kn << 1 regime.
    Kn = min(Kn_in,100.0_dp)

    ! !! Particle diffusion rate
    !D_r = (kb*T*beta)/(6.0_dp*pi*eta*r_c)

    !! Thermal velocity limit rate
    !V_r = sqrt((8.0_dp*kb*T)/(pi*m_c))

    nu = nu_in

    lgnu  = log_gamma(nu)
    lgnu1 = log_gamma(nu + 1.0_dp)

    !! Kn << 1 regime
    if (nu > 1.0_dp/3.0_dp) then
      !! Use gamma function
      gi_m1_3 = gamma(nu - 1.0_dp/3.0_dp)
    else
      !! Use incomplete gamma function
      gi_m1_3 = (up_inc_gam(nu-1.0/3.0_dp+1.0_dp,x_seed) - x_seed**(nu-1.0_dp/3.0_dp)*exp(-x_seed))/(nu - 1.0_dp/3.0_dp)
    end if
    if (nu > 2.0_dp/3.0_dp) then
      !! Use gamma function
      gi_m2_3 = gamma(nu - 2.0_dp/3.0_dp)
    else
      !! Use incomplete gamma function
      gi_m2_3 = (up_inc_gam(nu-2.0/3.0_dp+1.0_dp,x_seed) - x_seed**(nu-2.0_dp/3.0_dp)*exp(-x_seed))/(nu - 2.0_dp/3.0_dp)
    end if

    nu_fac_l_0 = 1.0_dp + exp(log_gamma(nu + 1.0_dp/3.0_dp) + log(gi_m1_3) - 2.0_dp * lgnu) & 
      & + A*Kn*nu**(1.0_dp/3.0_dp) &
      & * (exp(log(gi_m1_3) - lgnu) &
      & + exp(log_gamma(nu + 1.0_dp/3.0_dp) + log(gi_m2_3) - 2.0_dp*lgnu))

    nu_fac_l_2 = 1.0_dp + exp(log_gamma(nu + 4.0_dp/3.0_dp) + log_gamma(nu + 2.0_dp/3.0_dp) - 2.0_dp * lgnu1) &
      & + A*Kn*nu**(1.0_dp/3.0_dp) &
      & * (exp(log_gamma(nu + 2.0_dp/3.0_dp) - lgnu1) &
      & + exp(log_gamma(nu + 4.0_dp/3.0_dp) + log_gamma(nu + 1.0_dp/3.0_dp) - 2.0_dp*lgnu1))


    !! Kn >> 1 regime
    if (nu > 1.0_dp/2.0_dp) then
      !! Use gamma function
      gi_m1_2 = gamma(nu - 1.0_dp/2.0_dp)
    else
      !! Use incomplete gamma function
      gi_m1_2 = (up_inc_gam(nu-1.0/2.0_dp+1.0_dp,x_seed) - x_seed**(nu-1.0_dp/2.0_dp)*exp(-x_seed))/(nu - 1.0_dp/2.0_dp)
    end if
    if (nu > 1.0_dp/6.0_dp) then
      !! Use gamma function
      gi_m1_6 = gamma(nu - 1.0_dp/6.0_dp)
    else
      !! Use incomplete gamma function
      gi_m1_6 = (up_inc_gam(nu-1.0/6.0_dp+1.0_dp,x_seed) - x_seed**(nu-1.0_dp/6.0_dp)*exp(-x_seed))/(nu - 1.0_dp/6.0_dp)
    end if

    nu_fac_h_0 = H * nu**(-1.0_dp/6.0_dp)  &
      & * (exp(log_gamma(nu + 2.0_dp/3.0_dp) + log(gi_m1_2) - 2.0_dp * lgnu)  &
      & + 2.0*exp(log_gamma(nu + 1.0_dp/3.0_dp) + log(gi_m1_6) - 2.0_dp * lgnu) & 
      & +  exp(log_gamma(nu + 1.0_dp/6.0_dp) - lgnu))

    nu_fac_h_2 = H * nu**(-1.0_dp/6.0_dp)  &
      & * (exp(log_gamma(nu + 5.0_dp/3.0_dp) + log_gamma(nu + 1.0_dp/2.0_dp) - 2.0_dp * lgnu1)  &
      & + 2.0*exp(log_gamma(nu + 4.0_dp/3.0_dp) + log_gamma(nu + 5.0_dp/6.0_dp) - 2.0_dp * lgnu1) & 
      & +  exp(log_gamma(nu + 7.0_dp/6.0_dp) - lgnu1))

    Kl0 = (4.0_dp*kb*T)/(3.0_dp*eta) * nu_fac_l_0
    Kl2 = (4.0_dp*kb*T)/(3.0_dp*eta) * nu_fac_l_2

    Kh0 = 2.0_dp * sqrt((8.0_dp*pi*kb*T)/m_c) * r_c**2 * nu_fac_h_0
    Kh2 = 2.0_dp * sqrt((8.0_dp*pi*kb*T)/m_c) * r_c**2 * nu_fac_h_2


    !! Moran (2022) method using diffusive Knudsen number
    Knd0 = (2.0_dp*sqrt(2.0_dp)/pi) * Kl0/Kh0
    phi0 = 1.0_dp/sqrt(1.0_dp + pi**2/8.0_dp * Knd0**2)

    Knd2 = (2.0_dp*sqrt(2.0_dp)/pi) * Kl2/Kh2
    phi2 = 1.0_dp/sqrt(1.0_dp + pi**2/8.0_dp * Knd2**2)

    f_coag0 = -0.5_dp * Kl0  * phi0
    f_coag2 = Kl2 * phi2

  end subroutine calc_coag

  !! Particle-particle gravitational coalesence
  subroutine calc_coal(r_c, r_n, vf, nu_in, Kn_n, Kn_m, f_coal0, f_coal2)
    implicit none

    real(dp), intent(in) :: r_c, r_n, nu_in, Kn_n, Kn_m
    real(dp), dimension(2), intent(in) :: vf

    real(dp), intent(out) :: f_coal0, f_coal2

    real(dp) :: nu, d_vf, Stk, E, nu_fac_0, nu_fac_2, lgnu, lgnu1, K0
    real(dp), parameter :: eps = 0.5_dp

    !! Estimate differential velocity
    d_vf = eps * vf(1)

    nu = nu_in

    lgnu  = log_gamma(nu)

    !! Calculate E for number density change
    if (Kn_n >= 1.0_dp) then
      !! E = 1 when Kn > 1
      E = 1.0_dp
    else
      !! Calculate Stokes number
      Stk = (vf(1) * d_vf)/(grav * r_n)
      E = max(0.0_dp,1.0_dp - 0.42_dp*Stk**(-0.75_dp))
    end if

    nu_fac_0 = nu**(-2.0_dp/3.0_dp) * (exp(log_gamma(nu + 2.0_dp/3.0_dp) - lgnu) &
      & + exp(2.0_dp * log_gamma(nu + 1.0_dp/3.0_dp) - 2.0_dp * lgnu))

    K0 = 2.0_dp * pi * r_c**2 * d_vf

    !! Coalesence flux (Zeroth moment) [cm3 s-1]
    f_coal0 = -0.5_dp * K0 * E * nu_fac_0

    !! Estimate differential velocity
    d_vf = eps * vf(2)

    lgnu1 = log_gamma(nu + 1.0_dp)

   !! Calculate E for mass change
    if (Kn_m >= 1.0_dp) then
      !! E = 1 when Kn > 1
      E = 1.0_dp
    else
      !! Calculate Stokes number
      Stk = (vf(2) * d_vf)/(grav * r_c)
      E = max(0.0_dp,1.0_dp - 0.42_dp*Stk**(-0.75_dp))
    end if

    nu_fac_2 = nu**(-2.0_dp/3.0_dp) * (exp(log_gamma(nu + 5.0_dp/3.0_dp) - lgnu1) &
      & + exp(2.0_dp * log_gamma(nu + 4.0_dp/3.0_dp) - 2.0_dp * lgnu1))

    K0 = 2.0_dp * pi * r_c**2 * d_vf

    !! Coalesence flux (Second moment) [cm3 s-1]
    f_coal2 = K0 * E * nu_fac_2

  end subroutine calc_coal

  !! Vapour pressure for each species
  real(dp) function p_vap_sp(sp, T)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T

    real(dp) :: TC, f
    !real(dp) :: A, B, C
    real(dp), parameter :: met = 0.0_dp

    ! Return vapour pressure in dyne
    select case(trim(sp))
    case('C')
      ! Gail & Sedlmayr (2013) - I think...
      p_vap_sp = exp(3.27860e1_dp - 8.65139e4_dp/(T + 4.80395e-1_dp))
    case('TiC')
      ! Kimura et al. (2023)
      p_vap_sp = 10.0_dp**(-33600.0_dp/T + 7.652_dp) * atm
    case('SiC')
      ! Elspeth 5 polynomial JANAF-NIST fit
      p_vap_sp =  exp(-9.51431385e4_dp/T + 3.72019157e1_dp + 1.09809718e-3_dp*T &
        & -5.63629542e-7_dp*T**2 + 6.97886017e-11_dp*T**3)
    case('CaTiO3')
      ! Wakeford et al. (2017) -  taken from VIRGA
      p_vap_sp = 10.0_dp**(-72160.0_dp/T + 30.24_dp - log10(p/1e6_dp) - 2.0_dp*met) * bar
      ! Kozasa et al. (1987)
      !p_vap = exp(-79568.2_dp/T + 42.0204_dp) * atm
    case('TiO2')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-7.70443e4_dp/T +  4.03144e1_dp - 2.59140e-3_dp*T &
        &  + 6.02422e-7_dp*T**2 - 6.86899e-11_dp*T**3)
    case('VO')
      ! NIST 5 param fit
      p_vap_sp = exp(-6.74603e4_dp/T + 3.82717e1_dp - 2.78551e-3_dp*T &
        & + 5.72078e-7_dp*T**2 - 7.41840e-11_dp*T**3)
    case('Al2O3')
      ! Wakeford et al. (2017) - taken from CARMA
      p_vap_sp = 10.0_dp**(17.7_dp - 45892.6_dp/T - 1.66_dp*met) * bar
      ! Kozasa et al. (1987)
      !p_vap = exp(-73503.0_dp/T + 22.005_dp) * atm
    case('Fe')
      ! Visscher et al. (2010) - taken from CARMA
      p_vap_sp = 10.0_dp**(7.23_dp - 20995.0_dp/T) * bar
      ! Elspeth note: Changed to Ackerman & Marley et al. (2001) expression
      ! if (T > 1800.0_dp) then
      !   p_vap = exp(9.86_dp - 37120.0_dp/T) * bar
      ! else
      !   p_vap = exp(15.71_dp - 47664.0_dp/T) * bar
      ! end if
    case('FeS')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-5.69922e4_dp/T + 3.86753e1_dp - 4.68301e-3_dp*T &
        & + 1.03559e-6_dp*T**2 - 8.42872e-11_dp*T**3)
    case('FeO')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-6.30018e4_dp/T + 3.66364e1_dp - 2.42990e-3_dp*T &
        & + 3.18636e-7_dp*T**2)
    case('Mg2SiO4')
      ! Visscher et al. (2010)/Visscher notes - taken from CARMA
      p_vap_sp = 10.0_dp**(14.88_dp - 32488.0_dp/T - 1.4_dp*met - 0.2_dp*log10(p/1e6_dp)) * bar
      ! Kozasa et al. (1989) - Seems to be too high
      !p_vap = p*10.0**(8.25_dp -  27250.0_dp/T - log10(p/1e6_dp) + 3.58_dp)
    case('MgSiO3','MgSiO3_amorph')
      ! Visscher - taken from VIRGA
      p_vap_sp = 10.0_dp**(13.43_dp - 28665.0_dp/T - met) * bar
      ! Ackerman & Marley (2001)
      !p_vap = exp(-58663.0_dp/T + 25.37_dp) * bar
    case('MgO')
      ! GGChem 5 polynomial NIST fit
      !p_vap = exp(-7.91838e4_dp/T + 3.57312e1_dp + 1.45021e-4_dp*T &
      !  &  - 8.47194e-8*T**2 + 4.49221e-12_dp*T**3)
      ! Corrected expression using NASA9 coefficents
      p_vap_sp = exp(-8.44591675e4_dp/T + 4.58952742e1_dp + 4.38797163e-3_dp*T - 9.84437451e-8_dp*T**2 - 7.30855823e-11_dp*T**3)
    case('SiO2','SiO2_amorph')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-7.28086e4_dp/T + 3.65312e1_dp - 2.56109e-4_dp*T &
        & - 5.24980e-7_dp*T**2 + 1.53343E-10_dp*T**3) 
    case('SiO')
      ! Gail et al. (2013)
      p_vap_sp = exp(-49520.0_dp/T + 32.52_dp)
    case('Cr')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-4.78455e+4_dp/T + 3.22423e1_dp - 5.28710e-4_dp*T & 
        &  - 6.17347e-8_dp*T**2 + 2.88469e-12_dp*T**3)
     case('MnS')
      ! Morley et al. (2012)
      p_vap_sp = 10.0_dp**(11.532_dp - 23810.0_dp/T - met) * bar
    case('Na2S')
      ! Morley et al. (2012)
      p_vap_sp =  10.0_dp**(8.550_dp - 13889.0_dp/T - 0.5_dp*met) * bar
    case('ZnS')
      ! Elspeth 5 polynomial Barin data fit
      p_vap_sp = exp(-4.75507888e4_dp/T + 3.66993865e1_dp - 2.49490016e-3_dp*T &
        &  + 7.29116854e-7_dp*T**2 - 1.12734453e-10_dp*T**3)
      ! Morley et al. (2012)
      !p_vap = 10.0_dp**(12.812_dp - 15873.0_dp/T - met) * bar        
    case('KCl')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-2.69250e4_dp/T + 3.39574e+1_dp - 2.04903e-3_dp*T &
        & -2.83957e-7_dp*T**2 + 1.82974e-10_dp*T**3)
      ! Morley et al. (2012)
      !p_vap =  10.0_dp**(7.611_dp - 11382.0_dp/T) * bar
    case('NaCl')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-2.79146e4_dp/T + 3.46023e1_dp - 3.11287e3_dp*T & 
        & + 5.30965e-7_dp*T**2 -2.59584e-12_dp*T**3)
    case('S2')
      !--- Zahnle et al. (2016) ---
      if (T < 413.0_dp) then
        p_vap_sp = exp(27.0_dp - 18500.0_dp/T) * bar
      else
        p_vap_sp = exp(16.1_dp - 14000.0_dp/T) * bar
      end if
    case('S8')
      !--- Zahnle et al. (2016) ---
      if (T < 413.0_dp) then
        p_vap_sp = exp(20.0_dp - 11800.0_dp/T) * bar
      else
        p_vap_sp = exp(9.6_dp - 7510.0_dp/T) * bar
      end if        
    case('NH4Cl')
      ! Unknown - I think I fit this?
      p_vap_sp = 10.0_dp**(7.0220_dp - 4302.0_dp/T) * bar
    case('H2O')
      TC = T - 273.15_dp
      ! Huang (2018) - A Simple Accurate Formula for Calculating Saturation Vapor Pressure of Water and Ice
      ! if (TC < 0.0_dp) then
      !   !f = 0.99882_dp * exp(0.00000008_dp * p/pa)
      !   p_vap = exp(43.494_dp - (6545.8_dp/(TC + 278.0_dp)))/(TC + 868.0_dp)**2.0_dp * pa * f
      ! else
      !   !f = 1.00071_dp * exp(0.000000045_dp * p/pa)
      !   p_vap = exp(34.494_dp - (4924.99_dp/(TC + 237.1_dp)))/(TC + 105.0_dp)**1.57_dp * pa * f
      ! end if
      ! Ackerman & Marley (2001) H2O liquid & ice vapour pressure expressions
      !if (T > 1048.0_dp) then
      !  p_vap = 6.0e8_dp
      !else if (T < 273.16_dp) then
      !  p_vap = 6111.5_dp * exp((23.036_dp * TC - TC**2/333.7_dp)/(TC + 279.82_dp))
      !else
      !  p_vap = 6112.1_dp * exp((18.729_dp * TC - TC**2/227.3_dp)/(TC + 257.87_dp)) 
      !end if
      ! Murphy & Koop (2005) saturation vapour pressure over ice/liquid.
      ! Expressions return Pa; convert to dyne cm-2 with pa.
      if (T <= 273.16_dp) then
        p_vap_sp = exp(9.550426_dp - 5723.265_dp/T + 3.53068_dp*log(T) - 0.00728332_dp*T) * pa
      else if (T < 1048.0_dp) then
        p_vap_sp = exp(54.842763_dp - 6763.22_dp/T - 4.210_dp*log(T) + 0.000367_dp*T &
          & + tanh(0.0415_dp*(T - 218.8_dp)) &
          & * (53.878_dp - 1331.22_dp/T - 9.44523_dp*log(T) + 0.014025_dp*T)) * pa
      else
        p_vap_sp = exp(54.842763_dp - 6763.22_dp/1048.0_dp - 4.210_dp*log(1048.0_dp) + 0.000367_dp*1048.0_dp &
          & + tanh(0.0415_dp*(1048.0_dp - 218.8_dp)) &
          & * (53.878_dp - 1331.22_dp/1048.0_dp - 9.44523_dp*log(1048.0_dp) + 0.014025_dp*1048.0_dp)) * pa
      end if
    case('NH3')
      ! Blakley et al. (2024) - experimental to low T and pressure
      ! p_vap = exp(-5.55_dp - 3605.0_dp/T + 4.82792_dp*log(T) - 0.024895_dp*T + 2.1669e-5_dp*T**2 - 2.3575e-8_dp *T**3) * bar
      ! Ackerman & Marley (2001) NH3 ice vapour pressure expression fit from Weast (1971) data
      !p_vap = exp(10.53_dp - 2161.0_dp/T - 86596.0_dp/T**2)  * bar
      ! Fray & Schmitt (2009)
      p_vap_sp = exp(15.96_dp - 3537.0_dp/T - 3.310e4_dp/T**2 + 1.742e6_dp/T**3 - 2.995e7_dp/T**4) * bar
    case('CH4')
      ! Frey & Schmitt (2009)
      p_vap_sp = exp(1.051e1_dp - 1.110e3_dp/T - 4.341e3_dp/T**2 + 1.035e5_dp/T**3 - 7.910e5_dp/T**4) * bar
      ! Lodders & Fegley (1998) - directly taken from VIRGA
      ! if (T < 90.68_dp) then
      !   C = -16.043_dp/8.3143_dp * (2.213_dp - 2.650_dp)
      !   B = -16.043_dp/8.3143_dp * (611.10_dp + (2.213_dp - 2.650_dp) * 90.68_dp)
      !   A = 0.11719_dp * 90.68_dp**(-C) * exp(-B/90.68_dp)
      ! else
      !   C = -16.043_dp/8.3143_dp * (2.213_dp - 3.370_dp)
      !   B = -16.043_dp/8.3143_dp * (552.36_dp + (2.213_dp - 3.370_dp) * 90.68_dp)
      !   A = 0.11719_dp * 90.68_dp**(-C) * exp(-B/90.68_dp)
      ! end if
      ! p_vap = A * T**C * exp(B/T) * bar

    case('NH4SH')
      !--- E.Lee's fit to Walker & Lumsden (1897) ---
      p_vap_sp = 10.0_dp**(7.8974_dp - 2409.4_dp/T) * bar
    case('H2S')
      ! Frey & Schmitt (2009)
      p_vap_sp = exp(12.98_dp - 2.707e3_dp/T) * bar
    case('H2SO4')
      ! GGChem 5 polynomial NIST fit
      p_vap_sp = exp(-1.01294e4_dp/T + 3.55465e1_dp - 8.34848e-3_dp*T)      
    case('CO')
      ! Frey & Schmitt (2009)
      if (T < 61.55_dp) then
        p_vap_sp = exp(1.043e1_dp - 7.213e2_dp/T - 1.074e4_dp/T**2 + 2.341e5_dp/T**3 - 2.392e6_dp/T**4 + 9.478e6_dp/T**5) * bar
      else
        p_vap_sp = exp(1.025e1_dp - 7.482e2_dp/T - 5.843e3_dp/T**2 + 3.939e4_dp/T**3) * bar
      end if
      ! Yaws
      !p_vap = 10.0_dp**(51.8145e0_dp - 7.8824e2_dp/T - 2.2734e1_dp*log10(T) &
      !  & + 5.1225e-2_dp*T + 4.6603e-11_dp*T**2) * mmHg
    case('CO2')
      ! Frey & Schmitt (2009)
      if (T < 194.7_dp) then
        p_vap_sp = exp(1.476e1_dp - 2.571e3_dp/T - 7.781e4_dp/T**2 + 4.325e6_dp/T**3 - 1.207e8_dp/T**4 + 1.350e9_dp/T**5) * bar
      else
        p_vap_sp = exp(1.861e1_dp - 4.154e3_dp/T + 1.041e5_dp/T**2) * bar
      end if      
      ! Yaws
      !p_vap = 10.0_dp**(35.0187e0_dp - 1.5119e3_dp/T - 1.1335e1_dp*log10(T) &
      !  & + 9.3383e-3_dp*T + 7.7626e-10_dp*T**2) * mmHg
    case('O2')
      ! Blakley et al. (2024) - experimental to low T and pressure (beta O2)
      p_vap_sp = exp(15.29_dp - 1166.2_dp/T - 0.75587_dp*log(T) + 0.14188_dp*T - 1.8665e-3_dp*T**2 + 7.582e-6_dp *T**3) * bar
    case default
      print*, 'Vapour pressure species not found: ', trim(sp)
      print*, 'STOP'
      stop
    end select

  end function p_vap_sp

  !! Surface tension for each species
  real(dp) function surface_tension(sp, T)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T

    real(dp) :: TC

    TC = T - 273.15_dp

    ! Return surface tension in erg cm-2
    select case (sp)
    case('C')
      ! Tabak et al. (1995)
      sig = 1400.0_dp
    case('TiC')
      ! Chigai et al. (1999)
      sig = 1242.0_dp
    case ('SiC')
      ! Nozawa et al. (2003)
      sig = 1800.0_dp
    case('CaTiO3')
      ! Kozasa et al. (1987)
      sig = 494.0_dp      
    case('TiO2')
      ! Sindel et al. (2022)
      sig = 589.79_dp - 0.0708_dp * T
    case('Fe')
      ! http://www.kayelaby.npl.co.uk/general_physics/2_2/2_2_5.html
      sig = 1862.0_dp - 0.39_dp * (TC - 1530.0_dp)
      ! Pradhan et al. (2009)
      !sig = 2858.0_dp - 0.51_dp * T
    case('Fe2O3')
      sig = 410.0_dp
    case('FeO')
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 585.0_dp
    case('Al2O3')
      ! Pradhan et al. (2009)
      sig = 1024.0_dp - 0.177_dp * T
      ! Kozasa et al. (1989)
      !sig = 690.0_dp
    case('MgSiO3')
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 197.3_dp + 0.098_dp * T
    case('Mg2SiO4')
      ! Kozasa et al. (1989)
      sig = 436.0_dp
    case('SiO')
      ! Gail and Sedlmayr (1986)
      sig = 500.0_dp
    case('SiO2')
      ! Pradhan et al. (2009)
      !sig = 243.2_dp - 0.013_dp * T
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 243.2_dp + 0.031_dp * T
    case('MgO')
      ! Pradhan et al. (2009)
      sig = 1170_dp - 0.636_dp*T
    case('Cr')
      ! http://www.kayelaby.npl.co.uk/general_physics/2_2/2_2_5.html
      sig = 1642.0_dp - 0.20_dp * (TC - 1860.0_dp)      
    case('MnS')
      sig = 2326.0_dp
    case('Na2S')
      sig = 1033.0_dp
    case('KCl')
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 175.57_dp - 0.07321_dp * T
    case('NaCl')
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 191.16_dp - 0.07188_dp * T
    case('ZnS')
      sig = 860.0_dp
    case('H2O')
      ! Hale and Plummer (1974)
      sig = 141.0_dp - 0.15_dp*TC
    case('NH3')
      ! Weast et al. (1988)
      sig = 23.4_dp
    case('NH4Cl')
      sig = 56.0_dp
    case('NH4SH')
      sig = 50.0_dp
    case('CH4')
      ! USCG (1984)
      sig = 14.0_dp
    case('H2S')
      ! Nehb and Vydra (2006)
      sig = 58.1_dp
    case('S2','S8')
      ! Fanelli 1950
      sig = 60.8_dp
    case default
      print*, 'Species surface tension not found: ', trim(sp), 'STOP'
      stop
    end select

    surface_tension = max(10.0_dp, sig)

    ! Pradhan et al. (2009):
    ! Si : 732 - 0.086*(T - 1685.0)
    ! CaO : 791 - 0.0935*T

  end function surface_tension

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

    !! Construct the background gas arrays for eta (dynamical viscosity) calculation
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

  !! Dummy jacobian subroutine required for dlsode
  subroutine jac_dum (NEQ, X, Y, ML, MU, PD, NROWPD)
    integer, intent(in) :: NEQ, ML, MU, NROWPD
    real(dp), intent(in) :: X
    real(dp), dimension(NEQ), intent(in) :: Y
    real(dp), dimension(NROWPD, NEQ), intent(inout) :: PD
  end subroutine jac_dum

end module mini_cloud_3_gamma_mod
