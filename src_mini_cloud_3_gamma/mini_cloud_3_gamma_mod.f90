module mini_cloud_3_gamma_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  use gamma_func_mod, only : up_inc_gam_xa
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

  !! Seed evaporation limits - mantle mass [m_seed] and undersaturation (1 - S)
  real(dp), parameter :: seed_mantle_eps = 1.0e-3_dp
  real(dp), parameter :: seed_sat_ramp = 0.01_dp
  !! Evaporation limit - remaining mantle mass [m_seed]
  real(dp), parameter :: evap_taper_eps = 1.0e-3_dp
  !! Kn limits for the collision efficiency interpolation
  real(dp), parameter :: coal_Kn_lo = 0.5_dp, coal_Kn_hi = 2.0_dp
  !! Absolute tolerance of q_1 relative to q_1 + q_v
  real(dp), parameter :: atol_q1_rel = 1.0e-12_dp
  !! Floor for tracers
  real(dp), parameter :: tracer_floor = 1.0e-37_dp
  !! Floor for q_2
  real(dp), parameter, public :: q2_floor = 1.0e-37_dp

  !! Limits of the gamma shape parameter nu
  real(dp), parameter, public :: nu_min = 0.01_dp
  real(dp), parameter, public :: nu_max = 100.0_dp

  !! Conversions to dyne
  real(dp), parameter :: bar = 1.0e6_dp ! bar to dyne
  real(dp), parameter :: atm = 1.01325e6_dp ! atm to dyne
  real(dp), parameter :: pa = 10.0_dp ! pa to dyne
  real(dp), parameter :: mmHg = 1333.22387415_dp  ! mmHg to dyne

  !! Global variables
  real(dp) :: T, mu, nd_atm, rho, p, grav, Rd, Rd_v
  real(dp) :: p_vap, vth, sig, D
  real(dp) :: Nf
  logical :: SiO_nuc

  !! Cloud global constants - some passed into from main
  real(dp) :: rho_d, mol_w_sp
  real(dp) :: r0, V0, m0, d0 ! Unit mass and volume
  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3
  real(dp) :: m_seed
  real(dp) :: alp = 1.0_dp

  real(dp) :: mfp, eta, nu_kin

  !$omp threadprivate(T, mu, nd_atm, rho, p, grav, Rd, Rd_v)
  !$omp threadprivate(p_vap, vth, sig, D)
  !$omp threadprivate(Nf, SiO_nuc)
  !$omp threadprivate(r0, V0, m0, d0, m_seed)
  !$omp threadprivate(mfp, eta, nu_kin)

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

  public :: mini_cloud_3_gamma, RHS_mom, jac_dum, reproject_q2
  private :: calc_coal, calc_coag, calc_cond, calc_hom_nuc, calc_seed_evap, &
    & p_vap_sp, surface_tension, eta_construct, trunc_gam_moms

  !! DLSODE message flag, shared between threads
  logical :: dlsode_msg_set = .False.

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

    integer :: ncall, nfail
    integer, parameter :: max_restart = 3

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
    real(dp), allocatable, dimension(:) :: atol_v
    integer :: jj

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

    !! Nucleation parameters
    select case(trim(sp))
    case('TiO2','SiO')
      Nf = 0.0_dp
    case default
      Nf = 5.0_dp
    end select
    SiO_nuc = (trim(sp) == 'SiO')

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

    itol = 2
    rtol = 1.0e-3_dp           ! Relative tolerances for each scalar
    atol = 1.0e-30_dp               ! Absolute tolerance for each scalar

    rwork(:) = 0.0_dp
    iwork(:) = 0

    rwork(1) = 0.0_dp               ! Critical T value (don't integrate past time here)
    rwork(5) = 0.0_dp              ! Initial starting timestep (start low, will adapt in DLSODE)
    rwork(6) = 0.0_dp       ! Maximum timestep

    iwork(5) = 0               ! Max order required
    iwork(6) = 1000000               ! Max number of internal steps
    iwork(7) = 1                ! Number of error messages

    allocate(y(n_eq))

    !! Keep q_2 within the distribution limits
    call reproject_q2(q_0, q_1, q_2, nd_atm, rho)

    !! Give tracer values to y
    y(1) = q_0
    y(2) = q_1
    y(3) = q_2
    y(4) = q_v

    !! Limit y values
    y(:) = max(y(:),tracer_floor)
    y(3) = max(q_2, q2_floor)

    !! Absolute tolerance for each tracer
    allocate(atol_v(n_eq))
    atol_v(:) = atol
    do jj = 1, 1
      atol_v(1+jj) = max(atol, atol_q1_rel*(y(1+jj) + y(3+jj)))
    end do

    t_now = 0.0_dp

    ! Set the printing flag
    ! 0 = no printing, 1 = printing
    !$omp critical (mini_cloud_xsetf)
    if (.not. dlsode_msg_set) then
      call xsetf(0)
      dlsode_msg_set = .True.
    end if
    !$omp end critical (mini_cloud_xsetf)

    ncall = 0
    nfail = 0

    !! Integrate to t_end, restart if DLSODE fails
    do while ((t_now < t_end) .and. (ncall < 100))

      call DLSODE (RHS_mom, n_eq, y, t_now, t_end, itol, rtol, atol_v, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_dum, mf)

      ncall = ncall + 1

      if (istate == -1) then
        istate = 2
      else if (istate < 0) then
        nfail = nfail + 1
        if ((istate == -3) .or. (nfail > max_restart)) exit
        istate = 1
      end if

    end do

    if (t_now < t_end) then
      print*, 'dlsode: incomplete integration (istate, layer, t, t_end): ', istate, ilay, t_now, t_end
    end if

    !! Return over-evaporated condensate to the vapour
    y(4) = y(4) + min(y(2), 0.0_dp)

    !! Limit y values
    q_2 = max(y(3), q2_floor)
    y(:) = max(y(:),tracer_floor)

    !! Give y values to tracers
    q_0 = y(1)
    q_1 = y(2)
    q_v = y(4)

    !! Keep q_2 within the distribution limits
    call reproject_q2(q_0, q_1, q_2, nd_atm, rho)

    deallocate(y, rwork, iwork, d_g, LJ_g, molg_g, eta_g, VMR_bg)

  end subroutine mini_cloud_3_gamma

  subroutine reproject_q2(q_0, q_1, q_2, nd_atm_in, rho_in)
    !! Reset q_2 if nu is outside the limits, N*Z/M^2 = 1 + 1/nu
    !! q_0 and q_1 are not changed
    implicit none
    real(dp), intent(in) :: q_0, nd_atm_in, rho_in   ! air number density [cm-3] and mass density [g cm-3]
    real(dp), intent(in) :: q_1
    real(dp), intent(inout) :: q_2
    real(dp), parameter :: q_active = 2.0e-37_dp   ! Minimum q_1 for clouds
    real(dp), parameter :: x_lo = 1.0_dp + 1.0_dp/nu_max, x_hi = 1.0_dp + 1.0_dp/nu_min
    real(dp) :: q1t, x, c

    q1t = q_1
    c = nd_atm_in/rho_in
    if ((q_0 <= 0.0_dp) .or. (q1t <= q_active)) return

    x = q_0 * q_2 * c / q1t**2
    if (x > x_hi) then
      q_2 = q1t**2 * x_hi / (q_0 * c)
    else if (x < x_lo) then
      q_2 = q1t**2 * x_lo / (q_0 * c)
    end if
    q_2 = max(q_2, q2_floor)

  end subroutine reproject_q2

  subroutine RHS_mom(n_eq, time, y, f)
    implicit none

    integer, intent(in) :: n_eq
    real(dp) :: mantle, phi_evap
    real(dp), intent(inout) :: time
    real(dp), dimension(n_eq), intent(in) :: y
    real(dp), dimension(n_eq), intent(out) :: f

    real(dp) :: f_cond1, f_cond2
    real(dp) :: f_nuc_hom, f_seed_evap
    real(dp) :: f_coal0, f_coag0, f_coal2, f_coag2
    real(dp) :: m_c, r_c, sat
    real(dp), dimension(2) :: vf
    real(dp) :: p_v, n_v, N_c, rho_c, Z_c, rho_v

    real(dp) :: Rey, St, gam_fac, r_rey
    real(dp) :: sig2, lam, nu, Kn

    real(dp) :: x_seed
    real(dp), dimension(-4:18) :: mom
    real(dp), dimension(6) :: mom_h
    real(dp), dimension(n_eq) :: y_eval

    !! In this routine, you calculate the instantaneous new fluxes (f) for each moment
    !! The current values of each moment (y) are typically kept constant
    !! Basically, you solve for the RHS of the ODE for each moment

    !! Limit y values
    y_eval(:) = max(y(:),tracer_floor)
    y_eval(3) = max(y(3), q2_floor)

    !! Convert y to real physical numbers to calculate f
    N_c = y_eval(1)*nd_atm ! Convert to real number density
    rho_c = y_eval(2)*rho   ! Convert to real mass density
    Z_c = y_eval(3)*rho      ! Convert to real second mass moment density
    rho_v = y_eval(4)*rho   ! Convert to real mass density

    !! Find the true vapour VMR
    p_v = rho_v * Rd_v * T     !! Pressure of vapour
    n_v = p_v/(kb*T)        !! Number density of vapour

    !! Mean mass of particle
    m_c = max(rho_c/N_c, m_seed)

    !! Calculate lambda and nu gamma distribution parameters
    sig2 = max(Z_c/N_c - (rho_c/N_c)**2,m_seed**2)
    nu = max(m_c**2/sig2,nu_min)
    nu = min(nu,nu_max)
    lam = m_c/nu

    !! Dimensionless seed mass (lower limit of the distribution)
    x_seed = m_seed/lam

    !! Find the truncated gamma distribution moments
    call trunc_gam_moms(nu, x_seed, mom, mom_h)

    !! Mass weighted mean radius of particle
    r_c = max(((3.0_dp*m_c)/(4.0_dp*pi*rho_d))**(third), r_seed)

    !! Knudsen number
    Kn = mfp/r_c

    !! Now find moment dependent settling velocities (Jung et al. 2012 slip factor)
    St = (2.0_dp * grav * r_c**2 * (rho_d - rho))/(9.0_dp * eta)

    !! Zeroth moment
    r_rey = r_c*sqrt(mom(4))
    Rey = pow_m54(1.0_dp + ((0.45_dp*grav*r_rey**3*rho*max(rho_d - rho, 0.0_dp))/(54.0_dp*eta**2))**(0.4_dp))
    gam_fac = mom(4) + slip_A(Kn*mom(2)/mom(4))*Kn*mom(2)
    vf(1) = max(St * gam_fac * Rey, 1e-30_dp)

    !! First moment
    r_rey = r_c*sqrt(mom(10)/mom(6))
    Rey = pow_m54(1.0_dp + ((0.45_dp*grav*r_rey**3*rho*max(rho_d - rho, 0.0_dp))/(54.0_dp*eta**2))**(0.4_dp))
    gam_fac = (mom(10) + slip_A(Kn*mom(8)/mom(10))*Kn*mom(8))/mom(6)
    vf(2) = max(St * gam_fac * Rey, 1e-30_dp)

    !! Find supersaturation ratio
    sat = p_v/p_vap

    !! Calculate condensation rate
    call calc_cond(r_c, Kn, n_v, sat, mom, f_cond1, f_cond2)

    !! Limit evaporation to the mantle mass
    if (f_cond1 < 0.0_dp) then
      mantle = max(rho_c - N_c*m_seed, 0.0_dp)
      phi_evap = mantle/(mantle + evap_taper_eps*N_c*m_seed)
      f_cond1 = f_cond1 * phi_evap
      f_cond2 = f_cond2 * phi_evap
    end if

    !! Calculate homogenous nucleation rate
    call calc_hom_nuc(sat, n_v, f_nuc_hom)

    !! Calculate seed particle evaporation rate
    call calc_seed_evap(N_c, m_c, sat, f_seed_evap)

    !! Calculate the coagulation rate
    call calc_coag(m_c, r_c, Kn, mom, mom_h, f_coag0, f_coag2)

    !! Calculate the coalescence rate
    call calc_coal(r_c, Kn, mom, vf, f_coal0, f_coal2)

    !! Calculate final net flux rate for each moment and vapour
    !! Seed evaporation removes particles of mean mass
    f(1) = (f_nuc_hom + f_seed_evap) + (f_coag0 + f_coal0)*N_c**2
    f(2) = m_seed*f_nuc_hom + (rho_c/N_c)*f_seed_evap + f_cond1*N_c
    f(3) = m_seed**2*f_nuc_hom + (Z_c/N_c)*f_seed_evap + 2.0_dp*f_cond2*rho_c + (f_coag2 + f_coal2)*rho_c**2
    f(4) = -f(2)

    !! Convert f to ratios
    f(1) = f(1)/nd_atm
    f(2) = f(2)/rho
    f(3) = f(3)/rho
    f(4) = f(4)/rho

  end subroutine RHS_mom

  pure elemental real(dp) function pow_m54(x) result(y)
    !! x^(-5/4)
    implicit none
    real(dp), intent(in) :: x
    y = 1.0_dp/(x*sqrt(sqrt(x)))
  end function pow_m54

  !! Condensation and evaporation
  subroutine calc_cond(r_c, Kn, n_v, sat, mom, dmdt1, dmdt2)
    implicit none

    real(dp), intent(in) :: r_c, Kn, n_v, sat
    real(dp), dimension(-4:18), intent(in) :: mom

    real(dp), intent(out) :: dmdt1, dmdt2

    real(dp) :: dmdt_low1, dmdt_low2
    real(dp) :: low_coeff, high_coeff, driving
    real(dp) :: Knd_m, Knd_m2, Kn_crit_m, Kn_crit_m2

    !! Rate coefficients without the supersaturation factor
    low_coeff = 4.0_dp * pi * r_c * D * m0
    high_coeff = 4.0_dp * pi * r_c**2 * vth * m0 * alp
    driving = n_v * (1.0_dp - 1.0_dp/sat)

    !! Diffusive limited regime (Kn << 1) [g s-1]
    dmdt_low1 = low_coeff * driving * mom(2)
    dmdt_low2 = low_coeff * driving * mom(8)/mom(6)

    !! Critical Knudsen number
    Kn_crit_m = Kn * (high_coeff*mom(4))/(low_coeff*mom(2))
    Kn_crit_m2 = Kn * (high_coeff*mom(10))/(low_coeff*mom(8))

    !! Kn' (Woitke & Helling 2003)
    Knd_m  = Kn/Kn_crit_m
    Knd_m2 = Kn/Kn_crit_m2

    !! Transition regime interpolation (Fuchs & Sutugin 1971)
    !! Mass change rate
    dmdt1 = dmdt_low1 * fuchs_sutugin(Knd_m, alp)
    dmdt2 = dmdt_low2 * fuchs_sutugin(Knd_m2, alp)

  end subroutine calc_cond

  !! Classical nucleation theory (CNT)
  subroutine calc_hom_nuc(sat, n_v, J_hom)
    implicit none

    real(dp), intent(in) :: sat, n_v

    real(dp), intent(out) :: J_hom

    real(dp) :: ln_ss, theta_inf, N_inf, N_star, N_star_1, dg_rt, Zel, tau_gr
    real(dp) :: f0, kbT

    real(dp), parameter :: alpha = 1.0_dp

    if (sat > 1.0_dp .and. SiO_nuc) then

      !! Special nucleation rate for SiO (Gail et al. 2013)
      J_hom = n_v**2 * exp(1.33_dp - 4.40e12_dp / (T**3 * log(sat)**2))

    else if (sat > 1.0_dp) then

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

    else
      !! Unsaturated, zero nucleation
      J_hom = 0.0_dp
    end if

  end subroutine calc_hom_nuc

  !! Gravitational collision efficiency (Vallee et al. 2018)
  pure elemental real(dp) function coal_eff(Kn, Stk, Re) result(E)
    !! Re = Reynolds number of the collector (diameter)
    implicit none
    real(dp), intent(in) :: Kn, Stk, Re
    real(dp) :: w, lRe, Stk_c

    !! Critical Stokes number (Slinn 1983)
    lRe = log(1.0_dp + 0.5_dp*Re)
    Stk_c = (1.2_dp + lRe/12.0_dp)/(1.0_dp + lRe)

    w = smootherstep(log(Kn/coal_Kn_lo)/log(coal_Kn_hi/coal_Kn_lo))
    E = w + (1.0_dp - w)*max(0.0_dp, (Stk - Stk_c)/(Stk + 2.0_dp*Stk_c))

  end function coal_eff

  pure elemental real(dp) function fuchs_sutugin(x, alpha) result(beta)
    !! Fuchs & Sutugin (1971) transition regime factor
    !! x = diffusive/free molecular rate, alpha = sticking coefficient
    implicit none
    real(dp), intent(in) :: x, alpha
    real(dp) :: Kn_v
    Kn_v = 0.75_dp * alpha * x
    beta = (1.0_dp + Kn_v)/(1.0_dp + x + 0.377_dp*Kn_v + x*Kn_v)
  end function fuchs_sutugin

  pure elemental real(dp) function smootherstep(x) result(w)
    !! Smooth step from 0 to 1
    implicit none
    real(dp), intent(in) :: x
    real(dp) :: t
    t = min(1.0_dp, max(0.0_dp, x))
    w = t**3 * (10.0_dp - 15.0_dp*t + 6.0_dp*t**2)
  end function smootherstep

  pure elemental real(dp) function seed_mantle_weight(m_c, m_seed) result(w)
    !! 1 when the mantle has evaporated, 0 when it is present
    implicit none
    real(dp), intent(in) :: m_c, m_seed
    w = 1.0_dp - smootherstep((m_c/m_seed - 1.0_dp)/seed_mantle_eps - 1.0_dp)
  end function seed_mantle_weight

  !! Seed particle evaporation
  subroutine calc_seed_evap(N_c, m_c, sat, J_evap)
    implicit none

    real(dp), intent(in) :: N_c
    real(dp), intent(in) :: m_c, sat

    real(dp), intent(out) :: J_evap

    real(dp) :: tau_evap

    if (sat >= 1.0_dp) then

      !! Saturated, seeds cannot evaporate
      J_evap = 0.0_dp

    else

      !! Check if average mass is around 0.1% the seed particle mass
      !! This means the core is (probably) exposed to the air and can evaporate freely
      tau_evap = 0.1_dp
      J_evap = -N_c/tau_evap * seed_mantle_weight(m_c, m_seed) * smootherstep((1.0_dp - sat)/seed_sat_ramp)

    end if

  end subroutine calc_seed_evap

  !! Particle-particle Brownian coagulation
  subroutine calc_coag(m_c, r_c, Kn, mom, mom_h, f_coag0, f_coag2)
    implicit none

    real(dp), intent(in) :: m_c, r_c, Kn
    real(dp), dimension(-4:18), intent(in) :: mom
    real(dp), dimension(6), intent(in) :: mom_h

    real(dp), intent(out) :: f_coag0, f_coag2

    real(dp) :: Knd0, phi0, Kl0, Kh0, nu_fac_l_0, nu_fac_h_0
    real(dp) :: Knd2, phi2, Kl2, Kh2, nu_fac_l_2, nu_fac_h_2

    real(dp), parameter :: c_ab = sqrt(2.0_dp) - 2.0_dp

    !! Number weighted factors use mom(j), mass weighted use mom(j+6)/mom(6)

    !! Kn << 1 regime
    nu_fac_l_0 = 1.0_dp + mom(2)*mom(-2) &
      & + Kn * (slip_A(Kn*mom(-2))*mom(-2) + slip_A(Kn*mom(-4)/mom(-2))*mom(2)*mom(-4))

    nu_fac_l_2 = 1.0_dp + mom(8)*mom(4)/mom(6)**2 &
      & + Kn * (slip_A(Kn*mom(4)/mom(6))*mom(4)/mom(6) &
      & + slip_A(Kn*mom(2)/mom(4))*mom(8)*mom(2)/mom(6)**2)

    !! Kn >> 1 regime
    !! Approximate sqrt(1/m1 + 1/m2), exact for m1 = m2
    nu_fac_h_0 = mom(4)*mom(-3) + 2.0_dp*mom(2)*mom(-1) + mom(1) &
      & + c_ab*(mom_h(3)*mom_h(1) + mom_h(2)**2)

    nu_fac_h_2 = (mom(10)*mom(3) + 2.0_dp*mom(8)*mom(5) &
      & + c_ab*(mom_h(6)*mom_h(4) + mom_h(5)**2))/mom(6)**2 + mom(7)/mom(6)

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
  subroutine calc_coal(r_c, Kn, mom, vf, f_coal0, f_coal2)
    implicit none

    real(dp), intent(in) :: r_c, Kn
    real(dp), dimension(-4:18), intent(in) :: mom
    real(dp), dimension(2), intent(in) :: vf

    real(dp), intent(out) :: f_coal0, f_coal2

    real(dp) :: d_vf, Kn_n, Kn_m, E, nu_fac_0, nu_fac_2, K0
    real(dp), dimension(0:6) :: M0, M2

    !! Number and mass weighted moments, M(p) = <(r/r_c)^p>
    M0(:) = mom(0:12:2)
    M2(:) = mom(6:18:2)/mom(6)

    !! Estimate differential velocity
    d_vf = dv_width(M0, r_c, Kn, rho_d)

    !! Calculate E for number density change
    Kn_n = Kn_coll(M0, Kn)
    E = coal_eff_coll(Kn_n, vf(1), rho_d)

    nu_fac_0 = mom(4) + mom(2)**2

    K0 = 2.0_dp * pi * r_c**2 * d_vf

    !! Coalesence flux (Zeroth moment) [cm3 s-1]
    f_coal0 = -0.5_dp * K0 * E * nu_fac_0

    !! Estimate differential velocity
    d_vf = dv_width(M2, r_c, Kn, rho_d)

    !! Calculate E for mass change
    Kn_m = Kn_coll(M2, Kn)
    E = coal_eff_coll(Kn_m, vf(2), rho_d)

    nu_fac_2 = mom(10)/mom(6) + (mom(8)/mom(6))**2

    K0 = 2.0_dp * pi * r_c**2 * d_vf

    !! Coalesence flux (Second moment) [cm3 s-1]
    f_coal2 = K0 * E * nu_fac_2

  end subroutine calc_coal

  !! Mean settling velocity difference, area weighted (after Seifert & Beheng 2006)
  real(dp) function dv_width(M, r, Kn, rho_d) result(dv)
    !! M(p) = <(r_p/r)^p>, Kn = Knudsen number at r
    implicit none
    real(dp), dimension(0:6), intent(in) :: M
    real(dp), intent(in) :: r, Kn, rho_d
    real(dp) :: St, Rey, AK, var, d_rho, x, c_R, s
    real(dp), dimension(0:2) :: a, V, V2

    !! Stokes velocity
    d_rho = max(rho_d - rho, 0.0_dp)
    St = (2.0_dp * grav * r**2 * d_rho)/(9.0_dp * eta)

    !! Drag factor and its slope at the collision weighted radius
    x = M(4)/M(3)
    c_R = ((0.45_dp*grav*(r*x)**3*rho*d_rho)/(54.0_dp*eta**2))**(0.4_dp)
    Rey = 1.0_dp + c_R
    s = 1.5_dp*c_R/Rey
    Rey = 1.0_dp/(Rey*sqrt(sqrt(Rey)))

    !! v = St*Rey*(a(2)*(r_p/r)^2 + a(1)*(r_p/r) + a(0))
    AK = slip_A(Kn*M(5)/M(6))*Kn
    a(2) = 1.0_dp - s
    a(1) = s*x + a(2)*AK
    a(0) = s*x*AK

    !! V(k) = <(r_p/r)^k v>, V2(k) = <(r_p/r)^k v^2>, in units of St*Rey
    V(:) = a(2)*M(2:4) + a(1)*M(1:3) + a(0)*M(0:2)
    V2(:) = a(2)**2*M(4:6) + 2.0_dp*a(2)*a(1)*M(3:5) + (a(1)**2 + 2.0_dp*a(2)*a(0))*M(2:4) &
      & + 2.0_dp*a(1)*a(0)*M(1:3) + a(0)**2*M(0:2)

    !! sqrt(2/pi) = mean to rms ratio of a normal distribution
    var = (V2(2) + M(2)*V2(0) + 2.0_dp*V2(1)*M(1) - 2.0_dp*V(2)*V(0) - 2.0_dp*V(1)**2)/(M(2) + M(1)**2)
    dv = sqrt(2.0_dp/pi) * St * Rey * sqrt(max(var, 0.0_dp))

  end function dv_width

  !! Collision weighted Knudsen number, <Kn r^2 v>/<r^2 v>
  real(dp) function Kn_coll(M, Kn) result(Kn_w)
    !! M(p) = <(r_p/r)^p>, Kn = Knudsen number at r
    implicit none
    real(dp), dimension(0:6), intent(in) :: M
    real(dp), intent(in) :: Kn
    real(dp) :: AK

    AK = slip_A(Kn*M(5)/M(6))*Kn
    Kn_w = Kn*(M(3) + AK*M(2))/(M(4) + AK*M(3))

  end function Kn_coll

  !! Collision efficiency at the collision weighted Knudsen number
  real(dp) function coal_eff_coll(Kn, vf, rho_d) result(E)
    !! vf = mean settling velocity of the collected particles
    implicit none
    real(dp), intent(in) :: Kn, vf, rho_d
    real(dp) :: r, v_l, v_s, Rey, d_rho

    !! Settling velocity of the collector
    r = mfp/Kn
    d_rho = max(rho_d - rho, 0.0_dp)
    Rey = 1.0_dp + ((0.45_dp*grav*r**3*rho*d_rho)/(54.0_dp*eta**2))**(0.4_dp)
    v_l = (2.0_dp*grav*r**2*d_rho)/(9.0_dp*eta) * (1.0_dp + slip_A(Kn)*Kn)/(Rey*sqrt(sqrt(Rey)))

    !! Collected particles
    v_s = min(vf, 0.5_dp*v_l)
    E = coal_eff(Kn, v_s*(v_l - v_s)/(grav*r), 2.0_dp*r*v_l*rho/eta)

  end function coal_eff_coll

  !! Moments of the gamma distribution truncated at the seed mass
  subroutine trunc_gam_moms(nu, x_seed, mom, mom_h)
    !! mom(j) = <(m/m_c)^(j/6)>
    !! mom_h(j) = <(m/m_c)^p>, p = -1/4, 1/12, 5/12, 3/4, 13/12, 17/12
    implicit none

    real(dp), intent(in) :: nu, x_seed
    real(dp), dimension(-4:18), intent(out) :: mom
    real(dp), dimension(6), intent(out) :: mom_h

    integer :: j
    real(dp) :: a, lx, x6, emx, fac, n6, w
    real(dp), dimension(-4:18) :: G   ! Γ(nu+j/6, x_seed)
    real(dp), dimension(-4:12) :: xa   ! x_seed^(nu+j/6)

    lx = log(x_seed)
    emx = exp(-x_seed)
    x6 = exp(lx/6.0_dp)
    xa(-4) = exp((nu - 4.0_dp/6.0_dp)*lx)
    do j = -3, 12
      xa(j) = xa(j-1)*x6
    end do

    do j = -4, 1
      G(j) = up_inc_gam_xa(nu + real(j,dp)/6.0_dp, x_seed, lx, xa(j), emx)
    end do

    do j = 2, 18
      a = nu + real(j-6,dp)/6.0_dp
      if (a > 0.0_dp) then
        G(j) = a*G(j-6) + xa(j-6)*emx
      else
        G(j) = up_inc_gam_xa(nu + real(j,dp)/6.0_dp, x_seed, lx, xa(j), emx)
      end if
    end do

    n6 = exp(-log(nu)/6.0_dp)
    fac = 1.0_dp/(G(0)*n6**4)
    do j = -4, 18
      mom(j) = G(j)*fac
      fac = fac*n6
    end do
    mom(0) = 1.0_dp

    do j = 1, 6
      w = mom(2*j-4)*mom(2*j-3)
      mom_h(j) = sqrt(w)*sqrt(sqrt(sqrt(sqrt(w/(mom(2*j-5)*mom(2*j-2))))))
    end do

  end subroutine trunc_gam_moms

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
      p_vap_sp = exp(-2.79146e4_dp/T + 3.46023e1_dp - 3.11287e-3_dp*T &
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
      print*, 'mini_cloud_3_gamma: no surface tension data for species ', trim(sp)
      error stop 'mini_cloud_3_gamma: surface tension is required for homogeneous nucleation of the cloud species'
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
        Eij = ((2.0_dp*sqrt(molg_g(i)*molg_g(j)))/(molg_g(i) + molg_g(j)))**0.375_dp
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

  !! Cunningham slip coefficient (Jung et al. 2012), beta = 1 + A*Kn
  elemental real(dp) function slip_A(Kn)
    implicit none
    real(dp), intent(in) :: Kn
    slip_A = 1.165_dp + 0.480_dp*exp(-1.001_dp/max(Kn, 1.0e-30_dp))
  end function slip_A

end module mini_cloud_3_gamma_mod
