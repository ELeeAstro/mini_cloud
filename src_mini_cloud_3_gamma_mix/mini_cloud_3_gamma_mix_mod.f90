module mini_cloud_3_gamma_mix_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  use gamma_func_mod, only : up_inc_gam_xa
  implicit none

  ! Fortran 2008 intrinsic precisions - recommended if possible
  !integer, parameter :: sp = REAL32
  integer, parameter :: dp = REAL64
  !integer, parameter :: qp = REAL128

  !! Species 1 is the seed material and the only nucleating species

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

  !! Global atmospheric variables
  real(dp) :: T, mu, nd_atm, rho, p, grav, Rd, cp
  real(dp) :: mfp_a, eta_a, nu_a, met, kap_a

  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3

  !! Maximum number of vapours per condensate
  integer, parameter :: nv_max = 2

  !! Cloud properties container
  type cld_sp

    integer :: idx

    character(len=20) :: sp
    real(dp) :: rho_d, mol_w_sp
    real(dp) :: r0, V0, m0, d0, r_seed, m_seed

    real(dp) :: sat, p_vap, sig, alp_c

    !! Vapours needed by the condensate, the first is the key vapour
    integer :: n_v
    character(len=20), dimension(nv_max) :: vap
    integer, dimension(nv_max) :: nu   ! Vapour units per formula unit
    integer, dimension(nv_max) :: iv   ! Index in q_v
    real(dp), dimension(nv_max) :: mol_w_v, v2c, vth, D, Rd_v
    real(dp), dimension(nv_max) :: q_v0   ! Undepleted mass mixing ratio

    integer :: inuc
    real(dp) :: Nf, alp_nuc, g

    real(dp) :: lh

  end type cld_sp

  integer :: ndust, nvap

  !! Cloud properties array
  type(cld_sp), dimension(:), allocatable :: cld

  !$omp threadprivate(T, mu, nd_atm, rho, p, grav, cp, Rd, mfp_a, eta_a, kap_a, nu_a, met, cld, ndust, nvap)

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

  public :: mini_cloud_3_gamma_mix, RHS_mom, jac_dum, reproject_q2
  private :: calc_coal, calc_coag, calc_cond, surf_ratio, vapour_share, calc_hom_nuc, calc_seed_evap, trunc_gam_moms, &
    & p_vap_sp, sig_sp, l_heat_sp, eta_a_mix, kappa_a_mix

  !! DLSODE message flag, shared between threads
  logical :: dlsode_msg_set = .False.

  contains

  subroutine mini_cloud_3_gamma_mix(ilay, T_in, P_in, grav_in, mu_in, met_in, cp_in, bg_VMR_in, t_end, sp_in, sp_bg, &
    & n_in, q_v, q_0, q_1, q_2, dTdt, &
    & sp_v, q_v0)
    implicit none

    ! Input variables
    integer, intent(in) :: n_in, ilay
    character(len=20), dimension(n_in), intent(in) :: sp_in
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, t_end, met_in, cp_in
    real(dp), dimension(:), intent(in) :: bg_VMR_in

    ! Input/Output tracer values
    real(dp), intent(inout) :: q_0, q_2
    real(dp), dimension(:), intent(inout) :: q_v      ! One per vapour
    real(dp), dimension(n_in), intent(inout) :: q_1
    real(dp), intent(out) :: dTdt

    ! Name and undepleted mass mixing ratio of each vapour in q_v
    ! Without these, each condensate has its own key vapour
    character(len=20), dimension(:), intent(in), optional :: sp_v
    real(dp), dimension(:), intent(in), optional :: q_v0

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
    integer :: jj, k

    !! Work variables
    integer :: n_bg
    real(dp), allocatable, dimension(:) :: VMR_bg
    real(dp), dimension(n_in) :: q_1_old
    real(dp) :: Q_latent

    ndust = n_in

    !! Number of vapours
    nvap = size(q_v)

    !! Alter input values to mini-cloud units
    !! (note, some are obvious not not changed in case specific models need different conversion factors)
    n_eq = ndust + nvap + 2

    !! Find the number density of the atmosphere
    T = T_in             ! Convert temperature to K
    p = P_in * 10.0_dp   ! Convert pascal to dyne cm-2

    !! Allocate bg gas VMR
    n_bg = size(bg_VMR_in)
    allocate(VMR_bg(n_bg))
    VMR_bg(:) = bg_VMR_in(:)

    !! Change mu_in to mu
    mu = mu_in ! Convert mean molecular weight to mu [g mol-1]

    !! Approx log10 metallicity of atmosphere
    met = met_in

    !! Change heat capacity of atmosphere to cgs [erg g-1 K-1]
    cp = cp_in * 1e7_dp * 1e-3_dp

    !! Change gravity to cgs [cm s-2]
    grav = grav_in * 100.0_dp

    !! Number density [cm-3] of layer
    nd_atm = p/(kb*T)

    !! Mass density of layer
    rho = (p*mu*amu)/(kb * T) ! Mass density [g cm-3]

    !! Thermal velocity

    !! Specific gas constant of layer [erg g-1 K-1]
    Rd = R_gas/mu

    !! Calculate dynamical viscosity for this layer
    call eta_a_mix(n_bg, sp_bg, VMR_bg, T, eta_a)

    !! Mixture kinematic viscosity
    nu_a = eta_a/rho

    !! Calculate mean free path for this layer
    mfp_a = (2.0_dp*eta_a/rho) * sqrt((pi * mu)/(8.0_dp*R_gas*T))

    !! Calculate the background thermal conductivity for this layer
    call kappa_a_mix(n_bg, sp_bg, VMR_bg, T, kap_a)

    !! Get the basic cloud species properties
    call cloud_sp(ndust, sp_in, T, rho, mu, sp_v, q_v0)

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
    rwork(7) = 0.0_dp       ! Minimum timestep

    iwork(5) = 0               ! Max order required
    iwork(6) = 1000000               ! Max number of internal steps
    iwork(7) = 1                ! Number of error messages

    allocate(y(n_eq))

    !! Keep q_2 within the distribution limits
    call reproject_q2(q_0, q_1, q_2, nd_atm, rho)

    !! Give tracer values to y
    !! y = [q_0, q_1(:), q_2, q_v(:)]
    y(1) = q_0
    y(2:2+ndust-1) = q_1(:)
    y(2+ndust) = q_2
    y(3+ndust:2+ndust+nvap) = q_v(:)

    !! Save initial value for q_1
    q_1_old(:) = q_1(:)

    !! Limit y values
    y(:) = max(y(:),tracer_floor)
    y(2+ndust) = max(q_2, q2_floor)

    !! Absolute tolerance for each tracer
    allocate(atol_v(n_eq))
    atol_v(:) = atol
    do jj = 1, ndust
      atol_v(1+jj) = max(atol, atol_q1_rel*(y(1+jj) + y(2+ndust+cld(jj)%iv(1))))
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
    do jj = 1, ndust
      do k = 1, cld(jj)%n_v
        y(2+ndust+cld(jj)%iv(k)) = y(2+ndust+cld(jj)%iv(k)) + cld(jj)%v2c(k)*min(y(1+jj), 0.0_dp)
      end do
    end do

    !! Limit y values
    q_2 = max(y(2+ndust), q2_floor)
    y(:) = max(y(:),tracer_floor)

    !! Give y values to tracers
    q_0 = y(1)
    q_1(:) = y(2:2+ndust-1)
    q_v(:) = y(3+ndust:2+ndust+nvap)

    !! Keep q_2 within the distribution limits
    call reproject_q2(q_0, q_1, q_2, nd_atm, rho)

    !! We can now calculate the temperature tendency from the change in condensed mass of each material
    Q_latent = sum(cld(:)%lh * (q_1_old(:) - q_1(:)))
    dTdt = -Q_latent/(cp*t_end)

    deallocate(y, rwork, iwork, d_g, LJ_g, molg_g, eta_g, VMR_bg, cld)

  end subroutine mini_cloud_3_gamma_mix

  subroutine reproject_q2(q_0, q_1, q_2, nd_atm_in, rho_in)
    !! Reset q_2 if nu is outside the limits, N*Z/M^2 = 1 + 1/nu
    !! q_0 and q_1 are not changed
    implicit none
    real(dp), intent(in) :: q_0, nd_atm_in, rho_in   ! air number density [cm-3] and mass density [g cm-3]
    real(dp), dimension(:), intent(in) :: q_1
    real(dp), intent(inout) :: q_2
    real(dp), parameter :: q_active = 2.0e-37_dp   ! Minimum q_1 for clouds
    real(dp), parameter :: x_lo = 1.0_dp + 1.0_dp/nu_max, x_hi = 1.0_dp + 1.0_dp/nu_min
    real(dp) :: q1t, x, c

    q1t = sum(q_1(:))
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
    real(dp) :: avail, phi_evap
    real(dp), intent(inout) :: time
    real(dp), dimension(n_eq), intent(in) :: y
    real(dp), dimension(n_eq), intent(out) :: f

    real(dp) :: f_coag0, f_coag2, f_coal0, f_coal2
    real(dp) :: m_c, r_c, Kn
    real(dp), dimension(2) :: vf

    integer :: j, k
    real(dp) :: N_c, rho_c_t, rho_d_m, V_tot, Z_c_t, x_seed, J_nuc, J_evap, m_seed
    real(dp), dimension(ndust) :: dq1
    real(dp) :: gam_fac, Rey, St, r_rey
    real(dp), dimension(ndust) :: rho_c, V_mix
    real(dp), dimension(nvap) :: rho_v
    real(dp), dimension(ndust,nv_max) :: p_v, n_v
    real(dp), dimension(ndust) :: f_nuc_hom, f_cond1, f_cond2, f_seed_evap

    real(dp) :: sig2, nu, lam, dZ_nuc, dZ_cond, dZ_coll
    real(dp), dimension(-4:18) :: mom
    real(dp), dimension(6) :: mom_h
    real(dp), dimension(n_eq) :: y_eval

    !! In this routine, you calculate the instantaneous new fluxes (f) for each moment
    !! The current values of each moment (y) are typically kept constant
    !! Basically, you solve for the RHS of the ODE for each moment

    !! Limit y values
    y_eval(:) = max(y(:),tracer_floor)
    y_eval(2+ndust) = max(y(2+ndust), q2_floor)
    f(:) = 0.0_dp

    !! Convert y to real physical numbers to calculate f
    N_c = max(y_eval(1)*nd_atm, 1.0e-300_dp) ! Convert to real number density
    rho_c(:) = y_eval(2:2+ndust-1)*rho         ! Convert to real mass density
    Z_c_t = y_eval(2+ndust)*rho                ! Convert to real second mass moment density
    rho_v(:) = y_eval(3+ndust:2+ndust+nvap)*rho   ! Convert to real mass density

    !! Find the true vapour VMR
    p_v(:,:) = 0.0_dp
    do j = 1, ndust
      do k = 1, cld(j)%n_v
        p_v(j,k) = rho_v(cld(j)%iv(k)) * cld(j)%Rd_v(k) * T     !! Pressure of vapour
      end do
    end do
    n_v(:,:) = p_v(:,:)/(kb*T)        !! Number density of vapour

    !! Total condensed mass density
    rho_c_t = sum(rho_c(:))
    rho_c_t = max(rho_c_t, N_c*cld(1)%m_seed)

    !! Total 2nd moment is carried by the single mixed particle distribution
    Z_c_t = max(Z_c_t, rho_c_t**2/N_c)

    !! Mean mass of particle
    m_c = max(rho_c_t/N_c, cld(1)%m_seed)

    !! Mean bulk density
    V_tot = sum(rho_c(:)/cld(:)%rho_d) ! Total condensed volume
    if (V_tot > 0.0_dp) then
      rho_d_m = sum(rho_c(:))/V_tot ! Use unfloored mass
      V_mix(:) = (rho_c(:)/cld(:)%rho_d)/V_tot ! Condensed volume mixing ratio
    else
      rho_d_m = cld(1)%rho_d
      V_mix(:) = 0.0_dp
      V_mix(1) = 1.0_dp
    end if

    !! Calculate lambda and nu gamma distribution parameters
    sig2 = max(Z_c_t/N_c - (rho_c_t/N_c)**2,cld(1)%m_seed**2)
    nu = max(m_c**2/sig2,nu_min)
    nu = min(nu,nu_max)
    lam = m_c/nu

    !! Seed mass and dimensionless seed mass (lower limit of the distribution)
    m_seed = cld(1)%m_seed
    x_seed = m_seed/lam

    !! Find the truncated gamma distribution moments
    call trunc_gam_moms(nu, x_seed, mom, mom_h)

    !! Mass weighted mean radius of particle
    r_c = max(((3.0_dp*m_c)/(4.0_dp*pi*rho_d_m))**(third), r_seed)

    !! Knudsen number
    Kn = mfp_a/r_c

    !! Now find moment dependent settling velocities (Jung et al. 2012 slip factor)
    St = (2.0_dp * grav * r_c**2 * (rho_d_m - rho))/(9.0_dp * eta_a)

    !! Zeroth moment
    r_rey = r_c*sqrt(mom(4))
    Rey = pow_m54(1.0_dp + ((0.45_dp*grav*r_rey**3*rho*max(rho_d_m - rho, 0.0_dp))/(54.0_dp*eta_a**2))**(0.4_dp))
    gam_fac = mom(4) + slip_A(Kn*mom(2)/mom(4))*Kn*mom(2)
    vf(1) = max(St * gam_fac * Rey, 1e-30_dp)

    !! First moment
    r_rey = r_c*sqrt(mom(10)/mom(6))
    Rey = pow_m54(1.0_dp + ((0.45_dp*grav*r_rey**3*rho*max(rho_d_m - rho, 0.0_dp))/(54.0_dp*eta_a**2))**(0.4_dp))
    gam_fac = (mom(10) + slip_A(Kn*mom(8)/mom(10))*Kn*mom(8))/mom(6)
    vf(2) = max(St * gam_fac * Rey, 1e-30_dp)

    !! Find supersaturation ratio
    do j = 1, ndust
      cld(j)%sat = p_v(j,1)/cld(j)%p_vap
      !! Reduction if the other vapours are depleted
      do k = 2, cld(j)%n_v
        cld(j)%sat = cld(j)%sat * (rho_v(cld(j)%iv(k))/(rho*cld(j)%q_v0(k)))**(real(cld(j)%nu(k),dp)/real(cld(j)%nu(1),dp))
      end do
    end do

    !! Calculate condensation rate
    call calc_cond(ndust, r_c, Kn, n_v(:,:), V_mix, mom, f_cond1, f_cond2)

    !! Calculate homogenous nucleation rate
    call calc_hom_nuc(ndust, n_v(:,1), f_nuc_hom)

    !! Calculate seed particle evaporation rate
    call calc_seed_evap(ndust, N_c, m_c, f_seed_evap)

    !! Calculate the coagulation rate
    call calc_coag(m_c, r_c, Kn, mom, mom_h, f_coag0, f_coag2)

    !! Calculate the coalescence rate
    call calc_coal(r_c, Kn, mom, vf, rho_d_m, f_coal0, f_coal2)

    !! Limit evaporation to the available mass
    do j = 1, ndust
      if (f_cond1(j) < 0.0_dp) then
        if (j == 1) then
          avail = max(rho_c(1) - N_c*cld(1)%m_seed, 0.0_dp)
        else
          avail = rho_c(j)
        end if
        phi_evap = avail/(avail + evap_taper_eps*N_c*cld(1)%m_seed)
        f_cond1(j) = f_cond1(j)*phi_evap
        f_cond2(j) = f_cond2(j)*phi_evap
      end if
    end do

    !! Calculate final net flux rate for each moment and vapour
    !! Seed evaporation removes particles of mean mass
    J_nuc = f_nuc_hom(1)
    J_evap = f_seed_evap(1)

    f(1) = J_nuc + J_evap + (f_coag0 + f_coal0)*N_c**2

    !! Condensate change for each species
    dq1(:) = f_cond1(:)*N_c + (rho_c(:)/N_c)*J_evap
    dq1(1) = dq1(1) + m_seed*J_nuc
    f(2:2+ndust-1) = dq1(:)

    !! Second moment
    dZ_nuc = m_seed**2 * J_nuc + (y_eval(2+ndust)*rho/N_c)*J_evap
    dZ_cond = 2.0_dp * rho_c_t * sum(f_cond2(:))
    dZ_coll = (f_coag2 + f_coal2)*rho_c_t**2
    f(2+ndust) = dZ_nuc + dZ_cond + dZ_coll

    !! Change of each vapour from its condensates
    f(3+ndust:2+ndust+nvap) = 0.0_dp
    do j = 1, ndust
      do k = 1, cld(j)%n_v
        f(2+ndust+cld(j)%iv(k)) = f(2+ndust+cld(j)%iv(k)) - cld(j)%v2c(k)*dq1(j)
      end do
    end do

    !! Convert f to ratios
    f(1) = f(1)/nd_atm
    f(2:2+ndust-1) = f(2:2+ndust-1)/rho
    f(2+ndust) = f(2+ndust)/rho
    f(3+ndust:2+ndust+nvap) = f(3+ndust:2+ndust+nvap)/rho

  end subroutine RHS_mom

  pure elemental real(dp) function pow_m54(x) result(y)
    !! x^(-5/4)
    implicit none
    real(dp), intent(in) :: x
    y = 1.0_dp/(x*sqrt(sqrt(x)))
  end function pow_m54

  !! Condensation and evaporation
  subroutine calc_cond(ndust, r_c, Kn, n_v, V_mix, mom, dmdt1, dmdt2)
    implicit none

    integer, intent(in) :: ndust
    real(dp), intent(in) :: r_c, Kn
    real(dp), dimension(ndust,nv_max), intent(in) :: n_v
    real(dp), dimension(ndust), intent(in) :: V_mix
    real(dp), dimension(-4:18), intent(in) :: mom

    real(dp), dimension(ndust), intent(out) :: dmdt1, dmdt2

    integer :: j, k, nv
    real(dp) :: dmdt_low1, dmdt_low2
    real(dp) :: driving1, driving2
    real(dp) :: Knd_m, Knd_m2, Kn_crit_m, Kn_crit_m2
    real(dp), dimension(nv_max) :: low_coeff, high_coeff, f_share
    real(dp), dimension(nv_max) :: beta1, beta2, rate1, rate2
    integer :: k1, k2

    do j = 1, ndust

      nv = cld(j)%n_v

      do k = 1, nv

        !! Rate coefficients without the supersaturation factor
        !! 1/nu formula units per vapour impact (Helling & Woitke 2006)
        low_coeff(k) = 4.0_dp * pi * r_c * cld(j)%D(k) * (cld(j)%m0/real(cld(j)%nu(k),dp))
        high_coeff(k) = 4.0_dp * pi * r_c**2 * cld(j)%vth(k) * (cld(j)%m0/real(cld(j)%nu(k),dp)) * cld(j)%alp_c

        !! Critical Knudsen number
        Kn_crit_m = Kn * (high_coeff(k)*mom(4))/(low_coeff(k)*mom(2))
        Kn_crit_m2 = Kn * (high_coeff(k)*mom(10))/(low_coeff(k)*mom(8))

        !! Kn' (Woitke & Helling 2003)
        Knd_m  = Kn/Kn_crit_m
        Knd_m2 = Kn/Kn_crit_m2

        !! Transition regime interpolation (Fuchs & Sutugin 1971)
        beta1(k) = fuchs_sutugin(Knd_m, cld(j)%alp_c)
        beta2(k) = fuchs_sutugin(Knd_m2, cld(j)%alp_c)

        !! Growing condensates share the collisions of each vapour
        f_share(k) = 1.0_dp
        if (cld(j)%sat > 1.0_dp) f_share(k) = vapour_share(ndust, j, k)

        rate1(k) = max(low_coeff(k)*beta1(k)*f_share(k)*n_v(j,k), 1.0e-300_dp)
        rate2(k) = max(low_coeff(k)*beta2(k)*f_share(k)*n_v(j,k), 1.0e-300_dp)

      end do

      !! The scarcest vapour limits the rate (Helling & Woitke 2006)
      k1 = minloc(rate1(1:nv), dim=1)
      k2 = minloc(rate2(1:nv), dim=1)
      driving1 = n_v(j,k1) * (1.0_dp - surf_ratio(nv, cld(j)%nu(1:nv), rate1(1:nv), k1, cld(j)%sat))
      driving2 = n_v(j,k2) * (1.0_dp - surf_ratio(nv, cld(j)%nu(1:nv), rate2(1:nv), k2, cld(j)%sat))

      !! Diffusive limited regime (Kn << 1) [g s-1]
      dmdt_low1 = low_coeff(k1) * driving1 * mom(2)
      dmdt_low2 = low_coeff(k2) * driving2 * mom(8)/mom(6)

      !! If evaporation, weight rate by current condensed volume ratio (Woitke et al. 2020)
      if (cld(j)%sat < 1.0_dp) then
        dmdt_low1 = dmdt_low1 * V_mix(j)
        dmdt_low2 = dmdt_low2 * V_mix(j)
      else
        dmdt_low1 = dmdt_low1 * f_share(k1)
        dmdt_low2 = dmdt_low2 * f_share(k2)
      end if

      !! Mass change rate
      dmdt1(j) = dmdt_low1 * beta1(k1)
      dmdt2(j) = dmdt_low2 * beta2(k2)

    end do

  end subroutine calc_cond

  !! Ratio of surface to gas density for the limiting vapour kl, from S = 1 at the particle surface
  pure function surf_ratio(n_v, nu, rate, kl, sat) result(u)
    implicit none

    integer, intent(in) :: n_v, kl
    integer, dimension(n_v), intent(in) :: nu
    real(dp), dimension(n_v), intent(in) :: rate
    real(dp), intent(in) :: sat

    real(dp) :: u

    integer :: i, k
    real(dp) :: x, dx, ex, g, dg, b, ln_ss
    real(dp), dimension(n_v) :: w, a

    if (n_v == 1) then
      u = 1.0_dp/sat
      return
    end if

    !! Exponents per key vapour, rates relative to the other vapours
    w(:) = real(nu(:),dp)/real(nu(1),dp)
    a(:) = rate(kl)/rate(:)
    ln_ss = log(min(sat, 1.0e300_dp))

    !! Newton iteration for x = log(u)
    x = -ln_ss/sum(w(:)*a(:))
    do i = 1, 100
      ex = exp(min(x, 700.0_dp))
      g = ln_ss + w(kl)*x
      dg = w(kl)
      do k = 1, n_v
        if (k == kl) cycle
        b = max(1.0_dp - a(k) + a(k)*ex, 1.0e-300_dp)
        g = g + w(k)*log(b)
        dg = dg + w(k)*a(k)*ex/b
      end do
      dx = g/dg
      x = x - dx
      if (abs(dx) < 1.0e-13_dp*max(1.0_dp, abs(x))) exit
    end do

    u = exp(min(x, 700.0_dp))

  end function surf_ratio

  !! Share of the collisions of vapour k for condensate j, weighted by 1 - 1/S
  function vapour_share(ndust, j, k) result(f_share)
    implicit none

    integer, intent(in) :: ndust, j, k

    real(dp) :: f_share

    integer :: i
    real(dp) :: w_sum
    real(dp), dimension(ndust) :: w_S

    !! Weight 1 - 1/S for growing condensates, zero otherwise
    w_S(:) = 1.0_dp - 1.0_dp/max(cld(:)%sat, 1.0_dp)

    w_sum = 0.0_dp
    do i = 1, ndust
      if (any(cld(i)%iv(1:cld(i)%n_v) == cld(j)%iv(k))) w_sum = w_sum + w_S(i)
    end do
    f_share = w_S(j)/w_sum

  end function vapour_share

  !! modified classical nucleation theory (MCNT)
  subroutine calc_hom_nuc(ndust, n_v, J_hom)
    implicit none

    integer, intent(in) :: ndust
    real(dp), dimension(ndust), intent(in) :: n_v

    real(dp), dimension(ndust), intent(out) :: J_hom

    integer :: j
    real(dp) :: ln_ss, theta_inf, N_inf, N_star, N_star_1, dg_rt, Zel, tau_gr
    real(dp) :: f0, kbT

    real(dp) :: alpha, Nf

    do j = 1, ndust

      if (cld(j)%inuc == 0) then
        J_hom(j) = 0.0_dp
        cycle
      end if

      if (cld(j)%sat > 1.0_dp) then

        if (cld(j)%sp == 'SiO') then
          !! Special nucleation rate for SiO (Gail et al. 2013)
          J_hom(j) = n_v(j)**2 * exp(1.33_dp - 4.40e12_dp / (T**3 * log(cld(j)%sat)**2))

        else

          ! Efficency Variables
          ln_ss = log(cld(j)%sat) ! Natural log of saturation ratio
          f0 = 4.0_dp * pi * cld(j)%r0**2 ! Monomer Area
          kbT = kb * T         ! kb * T

          alpha = cld(j)%alp_nuc
          Nf = cld(j)%Nf

          !! Find Nstar, theta_inf -> Dg/RT (Eq. 11 Lee et al. (2015a))
          theta_inf = (f0 * cld(j)%sig)/(kbT)  !Theta_infty eq.8 (Lee et al. (2015a)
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
            & / (2.0_dp * pi * cld(j)%mol_w_v(1) * amu)) * n_v(j)

          !! Finally calculate J_star [cm-3 s-1] ! Note underfloat limiter here
          J_hom(j) = n_v(j) * tau_gr * Zel * exp(max(-300.0_dp, N_star_1*ln_ss - dg_rt))
        end if

      else
        !! Unsaturated, zero nucleation
        J_hom(j) = 0.0_dp
      end if
    end do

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
  subroutine calc_seed_evap(ndust, N_c, m_c, J_evap)
    implicit none

    integer, intent(in) :: ndust
    real(dp), intent(in) :: N_c
    real(dp), intent(in) :: m_c

    real(dp), dimension(ndust), intent(out) :: J_evap

    integer :: j
    real(dp) :: tau_evap

    do j = 1, ndust

      if (cld(j)%inuc == 0) then
        J_evap(j) = 0.0_dp
        cycle
      end if

      if (cld(j)%sat >= 1.0_dp) then

        !! Saturated, seeds cannot evaporate
        J_evap(j) = 0.0_dp

      else

        !! Check if average mass is around 0.1% the seed particle mass
        !! This means the core is (probably) exposed to the air and can evaporate freely
        tau_evap = 0.1_dp
        J_evap(j) = -N_c/tau_evap * seed_mantle_weight(m_c, cld(j)%m_seed) &
          & * smootherstep((1.0_dp - cld(j)%sat)/seed_sat_ramp)

      end if

    end do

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

    Kl0 = (4.0_dp*kb*T)/(3.0_dp*eta_a) * nu_fac_l_0
    Kl2 = (4.0_dp*kb*T)/(3.0_dp*eta_a) * nu_fac_l_2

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
  subroutine calc_coal(r_c, Kn, mom, vf, rho_d_m, f_coal0, f_coal2)
    implicit none

    real(dp), intent(in) :: r_c, Kn, rho_d_m
    real(dp), dimension(-4:18), intent(in) :: mom
    real(dp), dimension(2), intent(in) :: vf

    real(dp), intent(out) :: f_coal0, f_coal2

    real(dp) :: d_vf, Kn_n, Kn_m, E, nu_fac_0, nu_fac_2, K0
    real(dp), dimension(0:6) :: M0, M2

    !! Number and mass weighted moments, M(p) = <(r/r_c)^p>
    M0(:) = mom(0:12:2)
    M2(:) = mom(6:18:2)/mom(6)

    !! Estimate differential velocity
    d_vf = dv_width(M0, r_c, Kn, rho_d_m)

    !! Calculate E for number density change
    Kn_n = Kn_coll(M0, Kn)
    E = coal_eff_coll(Kn_n, vf(1), rho_d_m)

    nu_fac_0 = mom(4) + mom(2)**2

    K0 = 2.0_dp * pi * r_c**2 * d_vf

    !! Coalesence flux (Zeroth moment) [cm3 s-1]
    f_coal0 = -0.5_dp * K0 * E * nu_fac_0

    !! Estimate differential velocity
    d_vf = dv_width(M2, r_c, Kn, rho_d_m)

    !! Calculate E for mass change
    Kn_m = Kn_coll(M2, Kn)
    E = coal_eff_coll(Kn_m, vf(2), rho_d_m)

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
    St = (2.0_dp * grav * r**2 * d_rho)/(9.0_dp * eta_a)

    !! Drag factor and its slope at the collision weighted radius
    x = M(4)/M(3)
    c_R = ((0.45_dp*grav*(r*x)**3*rho*d_rho)/(54.0_dp*eta_a**2))**(0.4_dp)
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
    r = mfp_a/Kn
    d_rho = max(rho_d - rho, 0.0_dp)
    Rey = 1.0_dp + ((0.45_dp*grav*r**3*rho*d_rho)/(54.0_dp*eta_a**2))**(0.4_dp)
    v_l = (2.0_dp*grav*r**2*d_rho)/(9.0_dp*eta_a) * (1.0_dp + slip_A(Kn)*Kn)/(Rey*sqrt(sqrt(Rey)))

    !! Collected particles
    v_s = min(vf, 0.5_dp*v_l)
    E = coal_eff(Kn, v_s*(v_l - v_s)/(grav*r), 2.0_dp*r*v_l*rho/eta_a)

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

  subroutine cloud_sp(ndust, sp_in, T, rho, mu, sp_v, q_v0)
    implicit none

    integer, intent(in) :: ndust
    character(len=20), dimension(ndust), intent(in) :: sp_in
    real(dp), intent(in) :: T, rho, mu
    character(len=20), dimension(:), intent(in), optional :: sp_v
    real(dp), dimension(:), intent(in), optional :: q_v0

    integer :: j, k, l, n_v

    !! Species with missing vapour pressure or latent heat data
    do j = 1, ndust
      select case(trim(sp_in(j)))
      case('Fe2O3','MgS','SiS')
        print*, 'mini_cloud_3_gamma_mix: no vapour pressure data for species ', trim(sp_in(j))
        error stop 'mini_cloud_3_gamma_mix: unsupported condensate species (no vapour pressure data)'
      end select
    end do

    !! Check the vapours
    if (present(sp_v) .neqv. present(q_v0)) then
      error stop 'mini_cloud_3_gamma_mix: sp_v and q_v0 must be given together'
    end if
    if (present(sp_v)) then
      if ((size(sp_v) /= nvap) .or. (size(q_v0) /= nvap)) then
        error stop 'mini_cloud_3_gamma_mix: q_v, sp_v and q_v0 must have the same size'
      end if
    else if (nvap /= ndust) then
      error stop 'mini_cloud_3_gamma_mix: q_v needs one value per condensate without sp_v'
    end if

    !! Allocate global cld type array
    allocate(cld(ndust))

    !! Look over number of dust species
    do j = 1, ndust

      !! First get the constant values from a select case
      cld(j)%idx = j
      cld(j)%sp = sp_in(j)

      !! Calculate the basic cloud properties
      !! One vapour per condensate unless given below
      cld(j)%n_v = 1
      cld(j)%nu(:) = 1

      select case(trim(cld(j)%sp))

      case('C')

        cld(j)%mol_w_sp = 12.0107_dp
        cld(j)%rho_d = 2.27_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 5.0_dp
        cld(j)%alp_nuc = 1.0_dp

        ! Key reaction: C -> C[s]
        cld(j)%vap(1) = 'C'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('TiC')

        cld(j)%mol_w_sp = 59.8777_dp
        cld(j)%rho_d = 4.93_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: 2 Ti + C2H2 -> 2 TiC[s] + H2
        cld(j)%vap(1) = 'Ti'
        cld(j)%mol_w_v(1) = 47.8670_dp

      case('SiC')

        cld(j)%mol_w_sp = 40.0962_dp
        cld(j)%rho_d = 3.21_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Si2C -> SiC[s] + Si
        cld(j)%vap(1) = 'Si2C'
        cld(j)%mol_w_v(1) = 68.1817_dp

      case('CaTiO3')

        cld(j)%mol_w_sp = 135.943_dp
        cld(j)%rho_d = 3.98_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Ca + TiO + 2 H2O -> CaTiO3[s] + 2 H2
        ! All Ti gas as TiO2
        cld(j)%n_v = 2
        cld(j)%vap(1:2) = (/'TiO2', 'Ca  '/)
        cld(j)%nu(1:2) = (/1, 1/)
        cld(j)%mol_w_v(1:2) = (/79.866_dp, 40.0780_dp/)

      case('Al2O3')

        cld(j)%mol_w_sp = 101.961_dp
        cld(j)%rho_d = 3.986_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: 2 Al + 3 H2O -> Al2O3[s] + 3 H2
        cld(j)%vap(1) = 'Al'
        cld(j)%nu(1) = 2
        cld(j)%mol_w_v(1) = 26.98153860_dp

      case('TiO2')

        cld(j)%mol_w_sp = 79.866_dp
        cld(j)%rho_d = 4.23_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 0.0_dp
        cld(j)%alp_nuc = 1.0_dp

        ! Key reaction: TiO2 -> TiO2[s]
        cld(j)%vap(1) = 'TiO2'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('VO')

        cld(j)%mol_w_sp = 66.94090_dp
        cld(j)%rho_d = 5.76_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: VO -> VO[s]
        cld(j)%vap(1) = 'VO'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('Fe')

        cld(j)%mol_w_sp = 55.845_dp
        cld(j)%rho_d = 7.87_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Fe -> Fe[s]
        cld(j)%vap(1) = 'Fe'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('FeO')

        cld(j)%mol_w_sp = 71.8444_dp
        cld(j)%rho_d = 5.99_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Fe + H2O -> FeO[s] + H2
        cld(j)%vap(1) = 'Fe'
        cld(j)%mol_w_v(1) = 55.845_dp

      case('Fe2O3')

        cld(j)%mol_w_sp = 159.6882_dp
        cld(j)%rho_d = 5.25_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: 2 Fe + 3 H2O -> Fe2O3[s] + 3 H2
        cld(j)%vap(1) = 'Fe'
        cld(j)%nu(1) = 2
        cld(j)%mol_w_v(1) = 55.845_dp

      case('FeS')

        cld(j)%mol_w_sp = 87.91_dp
        cld(j)%rho_d = 4.84_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Fe + H2S -> FeS[s] + H2
        cld(j)%n_v = 2
        cld(j)%vap(1:2) = (/'Fe ', 'H2S'/)
        cld(j)%nu(1:2) = (/1, 1/)
        cld(j)%mol_w_v(1:2) = (/55.845_dp, 34.08_dp/)

      case('Mg2SiO4')

        cld(j)%mol_w_sp = 140.693_dp
        cld(j)%rho_d = 3.21_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: 2 Mg + SiO + 3 H2O -> Mg2SiO4[s] + 3 H2
        cld(j)%n_v = 2
        cld(j)%vap(1:2) = (/'Mg ', 'SiO'/)
        cld(j)%nu(1:2) = (/2, 1/)
        cld(j)%mol_w_v(1:2) = (/24.305_dp, 44.085_dp/)

      case('MgSiO3')

        cld(j)%mol_w_sp = 100.389_dp
        cld(j)%rho_d = 3.19_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Mg + SiO + 2 H2O -> MgSiO3[s] + H2
        cld(j)%n_v = 2
        cld(j)%vap(1:2) = (/'Mg ', 'SiO'/)
        cld(j)%nu(1:2) = (/1, 1/)
        cld(j)%mol_w_v(1:2) = (/24.305_dp, 44.085_dp/)

      case('MgO')

        cld(j)%mol_w_sp = 40.3044_dp
        cld(j)%rho_d = 3.6_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Mg + H2O -> MgO[s] + H2
        cld(j)%vap(1) = 'Mg'
        cld(j)%mol_w_v(1) = 24.305_dp

      case('MgS')

        cld(j)%mol_w_sp = 56.37_dp
        cld(j)%rho_d = 2.84_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Mg + H2S -> MgS[s] + H2
        cld(j)%vap(1) = 'Mg'
        cld(j)%mol_w_v(1) = 24.305_dp

      case('SiO2')

        cld(j)%mol_w_sp = 60.084_dp
        cld(j)%rho_d = 2.648_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: SiO + H2O -> SiO2[s] + H2
        cld(j)%vap(1) = 'SiO'
        cld(j)%mol_w_v(1) = 44.085_dp

      case('SiO')

        cld(j)%mol_w_sp = 44.085_dp
        cld(j)%rho_d = 2.18_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 0.0_dp
        cld(j)%alp_nuc = 1.0_dp

        ! Key reaction: SiO -> SiO[s]
        cld(j)%vap(1) = 'SiO'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('SiS')

        cld(j)%mol_w_sp = 60.1505_dp
        cld(j)%rho_d = 2.18_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: SiS -> SiS[s]
        cld(j)%vap(1) = 'SiS'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('Cr')

        cld(j)%mol_w_sp = 51.996_dp
        cld(j)%rho_d = 7.19_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Cr -> Cr[s]
        cld(j)%vap(1) = 'Cr'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('MnS')

        cld(j)%mol_w_sp = 87.003_dp
        cld(j)%rho_d =  4.08_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Mn + H2S -> MnS[s] + H2
        cld(j)%vap(1) = 'Mn'
        cld(j)%mol_w_v(1) = 54.938045_dp

      case('Na2S')

        cld(j)%mol_w_sp = 78.0445_dp
        cld(j)%rho_d =  1.856_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: 2 Na + H2S -> Na2S[s] + H2
        cld(j)%vap(1) = 'Na'
        cld(j)%nu(1) = 2
        cld(j)%mol_w_v(1) = 22.98976928_dp

      case('ZnS')

        cld(j)%mol_w_sp = 97.445_dp
        cld(j)%rho_d = 4.09_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: Zn + H2S -> ZnS[s] + H2
        cld(j)%vap(1) = 'Zn'
        cld(j)%mol_w_v(1) = 65.38_dp

      case('KCl')

        cld(j)%mol_w_sp = 74.551_dp
        cld(j)%rho_d = 1.99_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 5.0_dp
        cld(j)%alp_nuc = 1.0_dp

        ! Key reaction: KCl -> KCl[s]
        cld(j)%vap(1) = 'KCl'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('NaCl')

        cld(j)%mol_w_sp =  58.443_dp
        cld(j)%rho_d = 2.165_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 5.0_dp
        cld(j)%alp_nuc = 1.0_dp

        ! Key reaction: NaCl -> NaCl[s]
        cld(j)%vap(1) = 'NaCl'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('NH4Cl')

        cld(j)%mol_w_sp = 53.4915_dp
        cld(j)%rho_d = 1.52_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: NH3 + HCl -> NH4Cl[s]
        cld(j)%n_v = 2
        cld(j)%vap(1:2) = (/'HCl', 'NH3'/)
        cld(j)%nu(1:2) = (/1, 1/)
        cld(j)%mol_w_v(1:2) = (/36.4609_dp, 17.031_dp/)

      case('H2O')

        cld(j)%mol_w_sp = 18.015_dp
        cld(j)%rho_d = 0.93_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: H2O -> H2O[l/s]
        cld(j)%vap(1) = 'H2O'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('NH3')

        cld(j)%mol_w_sp = 17.031_dp
        cld(j)%rho_d = 0.87_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: NH3 -> NH3[s]
        cld(j)%vap(1) = 'NH3'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('CH4')

        cld(j)%mol_w_sp = 16.043_dp
        cld(j)%rho_d = 0.425_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: CH4 -> CH4[s]
        cld(j)%vap(1) = 'CH4'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('CO')

        cld(j)%mol_w_sp = 28.0101_dp
        cld(j)%rho_d = 1.14_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: CO -> CO[s]
        cld(j)%vap(1) = 'CO'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('CO2')

        cld(j)%mol_w_sp = 44.0095_dp
        cld(j)%rho_d = 1.98_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: CO2 -> CO2[s]
        cld(j)%vap(1) = 'CO2'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('H2SO4')

        cld(j)%mol_w_sp = 98.0785_dp
        cld(j)%rho_d = 1.8302_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: SO3 + H2O -> H2SO4[l]
        cld(j)%vap(1) = 'SO3'
        cld(j)%mol_w_v(1) = 80.0632_dp

      case ('NH4SH')

        cld(j)%mol_w_sp = 51.1114_dp
        cld(j)%rho_d = 1.17_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: NH3 + H2S -> NH4SH[s]
        cld(j)%n_v = 2
        cld(j)%vap(1:2) = (/'H2S', 'NH3'/)
        cld(j)%nu(1:2) = (/1, 1/)
        cld(j)%mol_w_v(1:2) = (/34.08_dp, 17.031_dp/)

      case('H2S')

        cld(j)%mol_w_sp = 34.08_dp
        cld(j)%rho_d = 1.12_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: H2S -> H2S[s]
        cld(j)%vap(1) = 'H2S'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case('O2')

        cld(j)%mol_w_sp = 31.9988_dp
        cld(j)%rho_d = 1.141_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0

        ! Key reaction: O2 -> (beta)O2[s]
        cld(j)%vap(1) = 'O2'
        cld(j)%mol_w_v(1) = cld(j)%mol_w_sp

      case default
        print*, 'Cloud species not found: ',   trim(cld(j)%sp)
        print*, 'STOP'
        stop
      end select

      !! Find the index of each vapour in q_v
      if (present(sp_v)) then
        n_v = 0
        do k = 1, cld(j)%n_v
          do l = 1, nvap
            if (sp_v(l) /= cld(j)%vap(k)) cycle
            n_v = n_v + 1
            cld(j)%iv(n_v) = l
            cld(j)%nu(n_v) = cld(j)%nu(k)
            cld(j)%mol_w_v(n_v) = cld(j)%mol_w_v(k)
            cld(j)%q_v0(n_v) = q_v0(l)
            exit
          end do
          if (n_v == 0) then
            print*, 'mini_cloud_3_gamma_mix: key vapour missing in sp_v: ', trim(cld(j)%sp), ' needs ', trim(cld(j)%vap(1))
            error stop 'mini_cloud_3_gamma_mix: key vapour missing in sp_v'
          end if
        end do
        !! Vapours that are not in sp_v are assumed to be undepleted
        cld(j)%n_v = n_v
      else
        n_v = 1
        cld(j)%n_v = 1
        cld(j)%iv(1) = j
      end if

      !! Vapour mass per condensed mass
      cld(j)%v2c(1:n_v) = real(cld(j)%nu(1:n_v),dp)*cld(j)%mol_w_v(1:n_v)/cld(j)%mol_w_sp

      !! Find the constant values for the cloud species
      cld(j)%m0 = cld(j)%mol_w_sp * amu
      cld(j)%V0 = cld(j)%m0 / cld(j)%rho_d
      cld(j)%r0 = ((3.0_dp*cld(j)%V0)/(4.0_dp*pi))**(third)
      if (cld(j)%inuc == 0) then
        cld(j)%m_seed = 0.0_dp
      else
        cld(j)%m_seed = V_seed * cld(j)%rho_d
      end if
      cld(j)%d0 = 2.0_dp * cld(j)%r0

      !! Find the constant values for the cloud species
      !! that are specific for the layer

      !! Saturation vapour pressure [dyne]
      cld(j)%p_vap = p_vap_sp(cld(j)%sp, T)

      !! Thermal velocity of vapour [cm s-1]
      cld(j)%vth(1:n_v) = sqrt((kb*T)/(2.0_dp*pi*cld(j)%mol_w_v(1:n_v)*amu))

      !! Gaseous diffusion constant of vapour [cm2 s-1]
      !! - note d0 estimated!
      cld(j)%D(1:n_v) = 5.0_dp/(16.0_dp*Avo*cld(j)%d0**2*rho) * &
        & sqrt((R_gas*T*mu)/(2.0_dp*pi) * (cld(j)%mol_w_v(1:n_v) + mu)/cld(j)%mol_w_v(1:n_v))

      !! Surface tension is only needed for nucleating species
      if (cld(j)%inuc == 1) then
        cld(j)%sig = sig_sp(cld(j)%sp, T)
      else
        cld(j)%sig = 0.0_dp
      end if

      !! Specific gas constant of vapour [erg g-1 K-1]
      cld(j)%Rd_v(1:n_v) = R_gas/cld(j)%mol_w_v(1:n_v)

      !! Latent heat of species [erg g-1]
      !! Convert from per key vapour unit to per formula unit
      cld(j)%lh = real(cld(j)%nu(1),dp) * l_heat_sp(cld(j)%sp, T, cld(j)%mol_w_sp)

      !! Calculate g factor for condensation
      !cld(j)%g = (cld(j)%D*cld(j)%lh*cld(j)%m0)/(kap_a*T) * (cld(j)%lh/(cld(j)%Rd_v*T) - 1.0_dp) + cld(j)%Rd_v*T
      !cld(j)%g = 1.0_dp/cld(j)%g

    end do

    !! Condensates with the same key vapour need sp_v
    if (.not. present(sp_v)) then
      do j = 2, ndust
        if (any(cld(1:j-1)%vap(1) == cld(j)%vap(1))) then
          print*, 'mini_cloud_3_gamma_mix: condensates share the key vapour ', trim(cld(j)%vap(1)), ', give sp_v and q_v0'
          error stop 'mini_cloud_3_gamma_mix: condensates share a key vapour, give sp_v and q_v0'
        end if
      end do
    end if

    !! Only species 1 can nucleate
    if (cld(1)%inuc /= 1) then
      error stop 'mini_cloud_3_gamma_mix: species 1 must be the nucleating seed species (C, TiO2, SiO, KCl or NaCl)'
    end if
    if (any(cld(2:)%inuc == 1)) then
      error stop 'mini_cloud_3_gamma_mix: only one nucleating species is supported; list it first'
    end if

  end subroutine cloud_sp

  !! Vapour pressure for each species
  function p_vap_sp(sp, T) result(p_vap)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T

    real(dp) :: TC, f
    !real(dp) :: A, B, C
    real(dp) :: p_vap

    ! Return vapour pressure in dyne
    select case(trim(sp))
    case('C')
      ! Gail & Sedlmayr (2013) - I think...
      p_vap = exp(3.27860e1_dp - 8.65139e4_dp/(T + 4.80395e-1_dp))
    case('TiC')
      ! Kimura et al. (2023)
      p_vap = 10.0_dp**(-33600.0_dp/T + 7.652_dp) * atm
    case('SiC')
      ! Elspeth 5 polynomial JANAF-NIST fit
      p_vap =  exp(-9.51431385e4_dp/T + 3.72019157e1_dp + 1.09809718e-3_dp*T &
        & -5.63629542e-7_dp*T**2 + 6.97886017e-11_dp*T**3)
    case('CaTiO3')
      ! Ti over CaTiO3[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      ! Second factor is total Ti gas / TiO2 gas
      p_vap = 10.0_dp**(25.47_dp - 64690.0_dp/T - log10(p/1e6_dp) - 2.0_dp*met) * bar &
        & * (1.0_dp + 10.0_dp**(4.87_dp - 6392.0_dp/T - met))
      ! Wakeford et al. (2017) -  taken from VIRGA
      !p_vap = 10.0_dp**(-72160.0_dp/T + 30.24_dp - log10(p/1e6_dp) - 2.0_dp*met) * bar
      ! Kozasa et al. (1987)
      !p_vap = exp(-79568.2_dp/T + 42.0204_dp) * atm
    case('TiO2')
      ! GGChem 5 polynomial NIST fit - TiO2 molecule over TiO2[s]
      ! Second factor is total Ti gas / TiO2 gas - fit to FastChem 4 (Kitzmann et al. 2024),
      ! Amarsi & Grevesse (2026) abundances
      p_vap = exp(-7.70443e4_dp/T +  4.03144e1_dp - 2.59140e-3_dp*T &
        &  + 6.02422e-7_dp*T**2 - 6.86899e-11_dp*T**3) &
        & * (1.0_dp + 10.0_dp**(4.87_dp - 6392.0_dp/T - met))
    case('VO')
      ! NIST 5 param fit - VO molecule over VO[s]
      ! Second factor is total V gas / VO gas (VO2 and V) - fit to FastChem 4 (Kitzmann et al. 2024),
      ! Amarsi & Grevesse (2026) abundances
      p_vap = exp(-6.74603e4_dp/T + 3.82717e1_dp - 2.78551e-3_dp*T &
        & + 5.72078e-7_dp*T**2 - 7.41840e-11_dp*T**3) &
        & * (1.0_dp + 10.0_dp**(-3.68_dp + 5396.0_dp/T + met) + 10.0_dp**(3.62_dp - 7354.0_dp/T - met))
    case('Al2O3')
      ! Al over Al2O3[s] (Al atoms + AlOH) - fit to FastChem 4 (Kitzmann et al. 2024),
      ! Amarsi & Grevesse (2026) abundances
      p_vap = (10.0_dp**(15.16_dp - 40520.0_dp/T - 1.5_dp*met) &
        & + 10.0_dp**(7.67_dp - 26432.0_dp/T + 0.5_dp*log10(p/1e6_dp) - 0.5_dp*met)) * bar
      ! Wakeford et al. (2017) - taken from CARMA
      !p_vap = 10.0_dp**(17.7_dp - 45892.6_dp/T - 1.66_dp*met) * bar
      ! Kozasa et al. (1987)
      !p_vap = exp(-73503.0_dp/T + 22.005_dp) * atm
    case('Fe')
      ! Fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(8.54_dp - 21855.0_dp/T - 5.15e-4_dp*T) * bar
      ! Visscher et al. (2010) - taken from CARMA
      !p_vap = 10.0_dp**(7.23_dp - 20995.0_dp/T) * bar
      ! Elspeth note: Changed to Ackerman & Marley et al. (2001) expression
      ! if (T > 1800.0_dp) then
      !   p_vap = exp(9.86_dp - 37120.0_dp/T) * bar
      ! else
      !   p_vap = exp(15.71_dp - 47664.0_dp/T) * bar
      ! end if
    case('FeS')
      ! Fe over FeS[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(14.48_dp - 25514.0_dp/T - 9.43e-4_dp*T - met) * bar
      ! GGChem 5 polynomial NIST fit - FeS molecule over FeS[s]
      !p_vap = exp(-5.69922e4_dp/T + 3.86753e1_dp - 4.68301e-3_dp*T &
      !  & + 1.03559e-6_dp*T**2 - 8.42872e-11_dp*T**3)
    case('FeO')
      ! Fe over FeO[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(12.39_dp - 23027.0_dp/T - 6.05e-4_dp*T - met) * bar
      ! GGChem 5 polynomial NIST fit - FeO molecule over FeO[s]
      !p_vap = exp(-6.30018e4_dp/T + 3.66364e1_dp - 2.42990e-3_dp*T &
      !  & + 3.18636e-7_dp*T**2)
    case('Mg2SiO4')
      ! Mg over Mg2SiO4[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(20.75_dp - 41429.0_dp/T - 2.50e-4_dp*T - 0.5_dp*log10(p/1e6_dp) - 2.0_dp*met) * bar
      ! Visscher et al. (2010)/Visscher notes - taken from CARMA
      !p_vap = 10.0_dp**(14.88_dp - 32488.0_dp/T - 1.4_dp*met - 0.2_dp*log10(p/1e6_dp)) * bar
      ! Kozasa et al. (1989) - Seems to be too high
      !p_vap = p*10.0**(8.25_dp -  27250.0_dp/T - log10(p/1e6_dp) + 3.58_dp)
    case('MgSiO3','MgSiO3_amorph')
      ! Mg over MgSiO3[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(32.67_dp - 57930.0_dp/T - 1.26e-3_dp*T - log10(p/1e6_dp) - 3.0_dp*met) * bar
      ! Visscher - taken from VIRGA
      !p_vap = 10.0_dp**(13.43_dp - 28665.0_dp/T - met) * bar
      ! Ackerman & Marley (2001)
      !p_vap = exp(-58663.0_dp/T + 25.37_dp) * bar
    case('MgO')
      ! Mg over MgO[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(11.28_dp - 25389.0_dp/T - met) * bar
      ! GGChem 5 polynomial NIST fit
      !p_vap = exp(-7.91838e4_dp/T + 3.57312e1_dp + 1.45021e-4_dp*T &
      !  &  - 8.47194e-8*T**2 + 4.49221e-12_dp*T**3)
      ! Corrected expression using NASA9 coefficents
      !p_vap = exp(-8.44591675e4_dp/T + 4.58952742e1_dp + 4.38797163e-3_dp*T - 9.84437451e-8_dp*T**2 - 7.30855823e-11_dp*T**3)
    case('SiO2','SiO2_amorph')
      ! SiO over SiO2[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(13.19_dp - 27795.0_dp/T - met) * bar
      ! GGChem 5 polynomial NIST fit - SiO2 molecule over SiO2[s]
      !p_vap = exp(-7.28086e4_dp/T + 3.65312e1_dp - 2.56109e-4_dp*T &
      !  & - 5.24980e-7_dp*T**2 + 1.53343E-10_dp*T**3)
    case('SiO')
      ! Gail et al. (2013)
      p_vap = exp(-49520.0_dp/T + 32.52_dp)
    case('Cr')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-4.78455e+4_dp/T + 3.22423e1_dp - 5.28710e-4_dp*T &
        &  - 6.17347e-8_dp*T**2 + 2.88469e-12_dp*T**3)
     case('MnS')
      ! Mn over MnS[s], without MnH - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(11.82_dp - 23625.0_dp/T - met) * bar
      ! Morley et al. (2012)
      !p_vap = 10.0_dp**(11.532_dp - 23810.0_dp/T - met) * bar
    case('MgS')
      ! Mg over MgS[s] - fit to FastChem 4 (Kitzmann et al. 2024), Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(12.44_dp - 23741.0_dp/T - met) * bar
    case('Na2S')
      ! Morley et al. (2012)
      p_vap =  10.0_dp**(8.550_dp - 13889.0_dp/T - 0.5_dp*met) * bar
    case('ZnS')
      ! Zn over ZnS[s] - Barin (1995) solid data (GGChem fit) with FastChem 4 gas (Kitzmann et al. 2024),
      ! Amarsi & Grevesse (2026) abundances
      p_vap = 10.0_dp**(12.90_dp - 15803.0_dp/T - met) * bar
      ! Elspeth 5 polynomial Barin data fit - ZnS molecule over ZnS[s]
      !p_vap = exp(-4.75507888e4_dp/T + 3.66993865e1_dp - 2.49490016e-3_dp*T &
      !  &  + 7.29116854e-7_dp*T**2 - 1.12734453e-10_dp*T**3)
      ! Morley et al. (2012)
      !p_vap = 10.0_dp**(12.812_dp - 15873.0_dp/T - met) * bar
    case('KCl')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-2.69250e4_dp/T + 3.39574e+1_dp - 2.04903e-3_dp*T &
        & -2.83957e-7_dp*T**2 + 1.82974e-10_dp*T**3)
      ! Morley et al. (2012)
      !p_vap =  10.0_dp**(7.611_dp - 11382.0_dp/T) * bar
    case('NaCl')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-2.79146e4_dp/T + 3.46023e1_dp - 3.11287e-3_dp*T &
        & + 5.30965e-7_dp*T**2 -2.59584e-12_dp*T**3)
    case('S2')
      !--- Zahnle et al. (2016) ---
      if (T < 413.0_dp) then
        p_vap = exp(27.0_dp - 18500.0_dp/T) * bar
      else
        p_vap = exp(16.1_dp - 14000.0_dp/T) * bar
      end if
    case('S8')
      !--- Zahnle et al. (2016) ---
      if (T < 413.0_dp) then
        p_vap = exp(20.0_dp - 11800.0_dp/T) * bar
      else
        p_vap = exp(9.6_dp - 7510.0_dp/T) * bar
      end if
    case('NH4Cl')
      ! HCl over NH4Cl[s] - JANAF equilibrium constant (FastChem 4, Kitzmann et al. 2024), all N as NH3
      ! at Amarsi & Grevesse (2026) abundances
      ! Limited to 1e5 bar, where the salt is fully dissociated
      p_vap = min(10.0_dp**(18.65_dp - 9173.0_dp/T - log10(p/1e6_dp) - met), 1.0e5_dp) * bar
      ! Unknown, total pressure over NH4Cl[s]
      !p_vap = 10.0_dp**(7.0220_dp - 4302.0_dp/T) * bar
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
        p_vap = exp(9.550426_dp - 5723.265_dp/T + 3.53068_dp*log(T) - 0.00728332_dp*T) * pa
      else if (T < 1048.0_dp) then
        p_vap = exp(54.842763_dp - 6763.22_dp/T - 4.210_dp*log(T) + 0.000367_dp*T &
          & + tanh(0.0415_dp*(T - 218.8_dp)) &
          & * (53.878_dp - 1331.22_dp/T - 9.44523_dp*log(T) + 0.014025_dp*T)) * pa
      else
        p_vap = exp(54.842763_dp - 6763.22_dp/1048.0_dp - 4.210_dp*log(1048.0_dp) + 0.000367_dp*1048.0_dp &
          & + tanh(0.0415_dp*(1048.0_dp - 218.8_dp)) &
          & * (53.878_dp - 1331.22_dp/1048.0_dp - 9.44523_dp*log(1048.0_dp) + 0.014025_dp*1048.0_dp)) * pa
      end if
    case('NH3')
      ! Blakley et al. (2024) - experimental to low T and pressure
      ! p_vap = exp(-5.55_dp - 3605.0_dp/T + 4.82792_dp*log(T) - 0.024895_dp*T + 2.1669e-5_dp*T**2 - 2.3575e-8_dp *T**3) * bar
      ! Ackerman & Marley (2001) NH3 ice vapour pressure expression fit from Weast (1971) data
      !p_vap = exp(10.53_dp - 2161.0_dp/T - 86596.0_dp/T**2)  * bar
      ! Fray & Schmitt (2009)
      p_vap = exp(15.96_dp - 3537.0_dp/T - 3.310e4_dp/T**2 + 1.742e6_dp/T**3 - 2.995e7_dp/T**4) * bar
    case('CH4')
      ! Frey & Schmitt (2009)
      p_vap = exp(1.051e1_dp - 1.110e3_dp/T - 4.341e3_dp/T**2 + 1.035e5_dp/T**3 - 7.910e5_dp/T**4) * bar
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
      ! H2S over NH4SH[s] - Lewis (1969) equilibrium constant, all N as NH3
      ! at Amarsi & Grevesse (2026) abundances
      ! Limited to 1e5 bar, where the salt is fully dissociated
      p_vap = min(10.0_dp**(18.75_dp - 4705.0_dp/T - log10(p/1e6_dp) - met), 1.0e5_dp) * bar
      !--- E.Lee's fit to Walker & Lumsden (1897), total pressure over NH4SH[s] ---
      !p_vap = 10.0_dp**(7.8974_dp - 2409.4_dp/T) * bar
    case('H2S')
      ! Frey & Schmitt (2009)
      p_vap = exp(12.98_dp - 2.707e3_dp/T) * bar
    case('H2SO4')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-1.01294e4_dp/T + 3.55465e1_dp - 8.34848e-3_dp*T)
    case('CO')
      ! Frey & Schmitt (2009)
      if (T < 61.55_dp) then
        p_vap = exp(1.043e1_dp - 7.213e2_dp/T - 1.074e4_dp/T**2 + 2.341e5_dp/T**3 - 2.392e6_dp/T**4 + 9.478e6_dp/T**5) * bar
      else
        p_vap = exp(1.025e1_dp - 7.482e2_dp/T - 5.843e3_dp/T**2 + 3.939e4_dp/T**3) * bar
      end if
      ! Yaws
      !p_vap = 10.0_dp**(51.8145e0_dp - 7.8824e2_dp/T - 2.2734e1_dp*log10(T) &
      !  & + 5.1225e-2_dp*T + 4.6603e-11_dp*T**2) * mmHg
    case('CO2')
      ! Frey & Schmitt (2009)
      if (T < 194.7_dp) then
        p_vap = exp(1.476e1_dp - 2.571e3_dp/T - 7.781e4_dp/T**2 + 4.325e6_dp/T**3 - 1.207e8_dp/T**4 + 1.350e9_dp/T**5) * bar
      else
        p_vap = exp(1.861e1_dp - 4.154e3_dp/T + 1.041e5_dp/T**2) * bar
      end if
      ! Yaws
      !p_vap = 10.0_dp**(35.0187e0_dp - 1.5119e3_dp/T - 1.1335e1_dp*log10(T) &
      !  & + 9.3383e-3_dp*T + 7.7626e-10_dp*T**2) * mmHg
    case('O2')
      ! Blakley et al. (2024) - experimental to low T and pressure (beta O2)
      p_vap = exp(15.29_dp - 1166.2_dp/T - 0.75587_dp*log(T) + 0.14188_dp*T - 1.8665e-3_dp*T**2 + 7.582e-6_dp *T**3) * bar
    case default
      print*, 'Vapour pressure species not found: ', trim(sp)
      print*, 'STOP'
      stop
    end select

  end function p_vap_sp

  !! Surface tension for each species
  function sig_sp(sp, T) result(sig)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T

    real(dp) :: TC, sig

    TC = T - 273.15_dp

    ! Return surface tension in erg cm-2
    select case(trim(sp))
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
    case('MgS')
      ! Gail and Sedlmayr (1986)
      sig = 800.0_dp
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
      ! USCG (1984) - can be updated to more accurate expression
      sig = 14.0_dp
    case('H2S')
      ! Nehb and Vydra (2006)
      sig = 58.1_dp
    case('S2','S8')
      ! Fanelli 1950
      sig = 60.8_dp
    case default
      print*, 'Species surface tension not found: ', trim(sp)
      print*, 'STOP'
      stop
    end select

    sig = max(10.0_dp, sig)

    ! Pradhan et al. (2009):
    ! Si : 732 - 0.086*(T - 1685.0)
    ! CaO : 791 - 0.0935*T

  end function sig_sp

  !! latent heat for each species
  function l_heat_sp(sp, T, mol_w) result(L_heat)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T, mol_w

    real(dp) :: L_heat, f_Ti, f_Al, f_V, f_VO2

    ! Total Ti gas / TiO2 gas - 1
    f_Ti = 10.0_dp**(4.87_dp - 6392.0_dp/T - met)

    ! AlOH / Al atoms at saturation
    f_Al = 10.0_dp**(-7.49_dp + 14088.0_dp/T + 0.5_dp*log10(p/1e6_dp) + met)

    ! V / VO and VO2 / VO gas
    f_V = 10.0_dp**(3.62_dp - 7354.0_dp/T - met)
    f_VO2 = 10.0_dp**(-3.68_dp + 5396.0_dp/T + met)

    ! Return latent heat in erg g-1.
    ! Use Clausius-Clapeyron on the active vapour pressure expression:
    ! L = (R_gas/mol_w) * T**2 * d(ln p_vap)/dT.
    select case(trim(sp))
    case('C')
      ! Gail & Sedlmayr shifted inverse-temperature carbon fit.
      L_heat = R_gas/mol_w * 8.65139e4_dp * (T/(T + 4.80395e-1_dp))**2
    case('TiC')
      ! Kimura et al. base-10 inverse-temperature TiC fit.
      L_heat = R_gas/mol_w * 33600.0_dp * log(10.0_dp)
    case('SiC')
      ! JANAF/NIST polynomial SiC fit in ln(p_vap).
      L_heat = R_gas/mol_w * (9.51431385e4_dp + 1.09809718e-3_dp*T**2 &
        & - 2.0_dp*5.63629542e-7_dp*T**3 + 3.0_dp*6.97886017e-11_dp*T**4)
    case('CaTiO3')
      ! FastChem base-10 Ti over CaTiO3 fit with pressure and metallicity terms.
      L_heat = R_gas/mol_w * (64690.0_dp + 6392.0_dp*f_Ti/(1.0_dp + f_Ti)) * log(10.0_dp)
    case('Al2O3')
      ! FastChem base-10 Al over Al2O3 fit with pressure and metallicity terms.
      L_heat = R_gas/mol_w * (40520.0_dp + 26432.0_dp*f_Al)/(1.0_dp + f_Al) * log(10.0_dp)
    case('TiO2')
      ! GGChem/NIST polynomial TiO2 fit in ln(p_vap), with the FastChem Ti gas / TiO2 gas ratio.
      L_heat = R_gas/mol_w * (7.70443e4_dp - 2.59140e-3_dp*T**2 &
        & + 2.0_dp*6.02422e-7_dp*T**3 - 3.0_dp*6.86899e-11_dp*T**4 &
        & + 6392.0_dp*f_Ti/(1.0_dp + f_Ti) * log(10.0_dp))
    case('VO')
      ! NIST polynomial VO fit in ln(p_vap), with the FastChem V gas / VO gas ratio.
      L_heat = R_gas/mol_w * (6.74603e4_dp - 2.78551e-3_dp*T**2 &
        & + 2.0_dp*5.72078e-7_dp*T**3 - 3.0_dp*7.41840e-11_dp*T**4 &
        & + (7354.0_dp*f_V - 5396.0_dp*f_VO2)/(1.0_dp + f_V + f_VO2) * log(10.0_dp))
    case('Fe')
      ! FastChem base-10 Fe fit.
      L_heat = R_gas/mol_w * (21855.0_dp - 5.15e-4_dp*T**2) * log(10.0_dp)
    case('FeS')
      ! FastChem base-10 Fe over FeS fit with metallicity term.
      L_heat = R_gas/mol_w * (25514.0_dp - 9.43e-4_dp*T**2) * log(10.0_dp)
    case('FeO')
      ! FastChem base-10 Fe over FeO fit with metallicity term.
      L_heat = R_gas/mol_w * (23027.0_dp - 6.05e-4_dp*T**2) * log(10.0_dp)
    case('MgS')
      ! FastChem base-10 Mg over MgS fit with metallicity term.
      L_heat = R_gas/mol_w * 23741.0_dp * log(10.0_dp)
    case('Mg2SiO4')
      ! FastChem base-10 Mg over Mg2SiO4 fit with pressure and metallicity terms.
      L_heat = R_gas/mol_w * (41429.0_dp - 2.50e-4_dp*T**2) * log(10.0_dp)
    case('MgSiO3','MgSiO3_amorph')
      ! FastChem base-10 Mg over MgSiO3 fit with pressure and metallicity terms.
      L_heat = R_gas/mol_w * (57930.0_dp - 1.26e-3_dp*T**2) * log(10.0_dp)
    case('MgO')
      ! FastChem base-10 Mg over MgO fit with metallicity term.
      L_heat = R_gas/mol_w * 25389.0_dp * log(10.0_dp)
    case('SiO2','SiO2_amorph')
      ! FastChem base-10 SiO over SiO2 fit with metallicity term.
      L_heat = R_gas/mol_w * 27795.0_dp * log(10.0_dp)
    case('SiO')
      ! Gail et al. inverse-temperature SiO fit.
      L_heat = R_gas/mol_w * 49520.0_dp
    case('Cr')
      ! GGChem/NIST polynomial Cr fit in ln(p_vap).
      L_heat = R_gas/mol_w * (4.78455e4_dp - 5.28710e-4_dp*T**2 &
        & - 2.0_dp*6.17347e-8_dp*T**3 + 3.0_dp*2.88469e-12_dp*T**4)
    case('MnS')
      ! FastChem base-10 Mn over MnS fit with metallicity term.
      L_heat = R_gas/mol_w * 23625.0_dp * log(10.0_dp)
    case('Na2S')
      ! Morley base-10 inverse-temperature Na2S fit with metallicity term.
      L_heat = R_gas/mol_w * 13889.0_dp * log(10.0_dp)
    case('ZnS')
      ! Barin/FastChem base-10 Zn over ZnS fit with metallicity term.
      L_heat = R_gas/mol_w * 15803.0_dp * log(10.0_dp)
    case('KCl')
      ! GGChem/NIST polynomial KCl fit in ln(p_vap).
      L_heat = R_gas/mol_w * (2.69250e4_dp - 2.04903e-3_dp*T**2 &
        & - 2.0_dp*2.83957e-7_dp*T**3 + 3.0_dp*1.82974e-10_dp*T**4)
    case('NaCl')
      ! GGChem/NIST polynomial NaCl fit in ln(p_vap).
      L_heat = R_gas/mol_w * (2.79146e4_dp - 3.11287e-3_dp*T**2 &
        & + 2.0_dp*5.30965e-7_dp*T**3 - 3.0_dp*2.59584e-12_dp*T**4)
    case('NH4Cl')
      ! JANAF/FastChem base-10 HCl over NH4Cl fit with pressure and metallicity terms.
      L_heat = R_gas/mol_w * 9173.0_dp * log(10.0_dp)
    case('H2O')
      ! Murphy & Koop latent heat: Eq. (5) for ice and Eq. (9) for liquid water.
      if (T <= 273.16_dp) then
        L_heat = (46782.5_dp + 35.8925_dp*T - 0.07414_dp*T**2 &
          & + 541.5_dp*exp(-(T/123.75_dp)**2)) * 1.0e7_dp/mol_w
      else
        L_heat = (56579.0_dp - 42.212_dp*T + exp(0.1149_dp*(281.6_dp - T))) &
          & * 1.0e7_dp/mol_w
      end if
    case('NH3')
      ! Fray & Schmitt polynomial NH3 fit in inverse powers of T.
      L_heat = R_gas/mol_w * (3537.0_dp + 2.0_dp*3.310e4_dp/T &
        & - 3.0_dp*1.742e6_dp/T**2 + 4.0_dp*2.995e7_dp/T**3)
    case('CH4')
      ! Fray & Schmitt polynomial CH4 fit in inverse powers of T.
      L_heat = R_gas/mol_w * (1.110e3_dp + 2.0_dp*4.341e3_dp/T &
        & - 3.0_dp*1.035e5_dp/T**2 + 4.0_dp*7.910e5_dp/T**3)
    case('NH4SH')
      ! Lewis (1969) base-10 H2S over NH4SH with pressure and metallicity terms.
      L_heat = R_gas/mol_w * 4705.0_dp * log(10.0_dp)
    case('H2S')
      ! Fray & Schmitt inverse-temperature H2S fit.
      L_heat = R_gas/mol_w * 2.707e3_dp
    case('S2')
      ! Zahnle piecewise inverse-temperature S2 fit.
      if (T < 413.0_dp) then
        L_heat = R_gas/mol_w * 18500.0_dp
      else
        L_heat = R_gas/mol_w * 14000.0_dp
      end if
    case('S8')
      ! Zahnle piecewise inverse-temperature S8 fit.
      if (T < 413.0_dp) then
        L_heat = R_gas/mol_w * 11800.0_dp
      else
        L_heat = R_gas/mol_w * 7510.0_dp
      end if
    case('CO')
      ! Fray & Schmitt piecewise CO fit in inverse powers of T.
      if (T < 61.55_dp) then
        L_heat = R_gas/mol_w * (7.213e2_dp + 2.0_dp*1.074e4_dp/T &
          & - 3.0_dp*2.341e5_dp/T**2 + 4.0_dp*2.392e6_dp/T**3 &
          & - 5.0_dp*9.478e6_dp/T**4)
      else
        L_heat = R_gas/mol_w * (7.482e2_dp + 2.0_dp*5.843e3_dp/T &
          & - 3.0_dp*3.939e4_dp/T**2)
      end if
    case('CO2')
      ! Fray & Schmitt piecewise CO2 fit in inverse powers of T.
      if (T < 194.7_dp) then
        L_heat = R_gas/mol_w * (2.571e3_dp + 2.0_dp*7.781e4_dp/T &
          & - 3.0_dp*4.325e6_dp/T**2 + 4.0_dp*1.207e8_dp/T**3 &
          & - 5.0_dp*1.350e9_dp/T**4)
      else
        L_heat = R_gas/mol_w * (4.154e3_dp - 2.0_dp*1.041e5_dp/T)
      end if
    case('H2SO4')
      ! GGChem/NIST polynomial H2SO4 fit in ln(p_vap).
      L_heat = R_gas/mol_w * (1.01294e4_dp - 8.34848e-3_dp*T**2)
    case('O2')
      ! Blakley beta-O2 polynomial fit in ln(p_vap).
      L_heat = R_gas/mol_w * (1166.2_dp - 0.75587_dp*T + 0.14188_dp*T**2 &
        & - 2.0_dp*1.8665e-3_dp*T**3 + 3.0_dp*7.582e-6_dp*T**4)
    case default
      print*, 'Latent heat: dust species not found: ', trim(sp)
      print*, 'STOP'
      stop
    end select

  end function l_heat_sp

  subroutine kappa_a_mix(n_bg, sp_bg, VMR_bg, T, kappa_out)
    implicit none

    integer, intent(in) :: n_bg
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), dimension(n_bg), intent(in) :: VMR_bg
    real(dp), intent(in) :: T

    real(dp), intent(out) :: kappa_out

    integer :: i, j, n
    real(dp) :: top, bot
    real(dp) :: kappa_sum, phi_ij_top, phi_ij_bot, phi_ij
    real(dp) :: Tr

    !! H2 coefficents from Assael et al. (2011)
    real(dp), dimension(7), parameter :: &
      & A1 = (/-3.40976e-1_dp, 4.5882e0_dp, -1.4508e0_dp, &
      & 3.26394e-1_dp, 3.16939e-3_dp, 1.90592e-4_dp, -1.13900e-6_dp/)
    real(dp), dimension(4), parameter :: &
      & A2 = (/1.38497e2_dp,-2.21878e1_dp, 4.57151_dp, 1.0_dp/)

    real(dp), allocatable, dimension(:) :: lam_g

    allocate(lam_g(n_bg))

    do n = 1, n_bg
      select case(trim(sp_bg(n)))

      case('H')

        !! Pavlov (2017,2019)
        lam_g(n) = 263.5_dp*T**0.751_dp * (1.0_dp - 6.689e-5_dp*T + 3.350e-8_dp*T**2)

      case('O')

        !! Pavlov (2017,2019)
        lam_g(n) = 46.70_dp*T**0.77_dp * (1.0_dp - 2.228e-5_dp*T + 5.545e-8_dp*T**2)

      case('H2')

        !! Assael et al. (2011)

        top = 0.0_dp
        do i = 1, 7
          top = top + A1(i) * (T/33.145_dp)**(i-1)
        end do

        bot = 0.0_dp
        do i = 1, 4
          bot = bot + A2(i) * (T/33.145_dp)**(i-1)
        end do

        !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = top/bot * 1e7_dp * 1e-2_dp

      case('He')

        !! Pavlov (2017,2019)
        lam_g(n) = -688.0_dp + 591.4_dp*sqrt(T) + 23.64_dp*T &
          & - 0.2095_dp*T**1.5_dp + 1.0979e-3_dp*T**2

      case('H2O')

        !! Sengers et al. (1984) - low pressure limits
        Tr = T/647.27_dp
        lam_g(n) = sqrt(Tr)/(2.02223_dp + 14.11166_dp/Tr + 5.25597_dp/Tr**2 - 2.01870_dp/Tr**3)

        !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = lam_g(n) * 1e7_dp * 1e-2_dp

      case('N2')

        !! Sotiriadou, Assael, Huber (2025)
        Tr = T/126.192_dp
        lam_g(n) = (-50.4059_dp + 1457.09_dp*Tr - 2580.5_dp*Tr**2 + 3616.59_dp*Tr**3 - 695.367_dp*Tr**4 &
          & + 129.796_dp*Tr**5 + 4.03114_dp*Tr**6) &
          & / (99.3852_dp - 151.972_dp*Tr + 229.102_dp*Tr**2 - 22.9451_dp*Tr**3 + 6.0789_dp*Tr**4 + Tr**5)

        !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

        !! Pavlov (2017,2019)
        !lam_g(n) = -3520.0_dp + 720.5_dp*sqrt(T) - 41.93*T &
        !  & + 1.613_dp*T**1.5 - 0.02685_dp*T**2 + 1.665e-4*T**2.5

      case('O2')

        !! Pavlov (2017,2019)
        lam_g(n) = -3169.0_dp + 735.7_dp*sqrt(T) - 53.83_dp*T &
          & + 2.583_dp*T**1.5_dp - 0.05325_dp*T**2 + 4.083e-4_dp*T**2.5_dp

      case('NH3')

        !! Monogenidou, Assael & Huber (2018)
        Tr = T/405.56_dp
        lam_g(n) = (86.9294_dp - 170.5502_dp*Tr +  608.0287_dp*Tr**2 - 100.9764_dp*Tr**3 +  85.1986_dp*Tr**4) &
          & / (4.68994_dp + 9.21307_dp*Tr - 1.53637_dp*Tr**2 + Tr**3)

          !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case('CO2')

        !! Huber et al. (2016)
        Tr = T/304.1282_dp
        lam_g(n) = sqrt(Tr)/(1.51874307e-2_dp + 2.80674040e-2_dp/Tr + 2.28564190e-2_dp/Tr**2 - 7.41624210e-3_dp/Tr**3)

        !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case('CO')

        !! Huber & Harvey (2011) - CRC handbook constant at 300 K
        lam_g(n) = 25.0_dp

        !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case('CH4')

        !! Huber & Harvey (2011) - CRC handbook constant at 300 K
        lam_g(n) = 34.4_dp

        !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case('C2H2')

        !! Huber & Harvey (2011) - CRC handbook constant at 300 K
        lam_g(n) = 21.4_dp

        !! Convert to erg s-1 cm-1 K-1
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case default
        !! No data for background gas, set to zero
        lam_g(n) = 0.0_dp
      end select

    end do

    !! Mix gases using the Wilke (1950) viscosity/conductivity mixing rule
    !! Now we loop twice over to find the mixture value using the Wilke (1950) mixing rule
    kappa_out = 0.0_dp
    do i = 1, n_bg
      kappa_sum = 0.0_dp
      if ((VMR_bg(i) < 1e-20_dp) .or. (lam_g(i) < 1e-20_dp)) then
        cycle
      end if
      do j = 1, n_bg
        if (VMR_bg(j) < 1e-20_dp) then
          cycle
        end if
        phi_ij_top = (1.0_dp + sqrt(eta_g(i)/eta_g(j)) * (molg_g(j)/molg_g(i))**(0.25_dp))**2
        phi_ij_bot = (4.0_dp/sqrt(2.0_dp)) * sqrt(1.0_dp + (molg_g(i)/molg_g(j)))
        phi_ij = phi_ij_top  / phi_ij_bot
        kappa_sum = kappa_sum + VMR_bg(j) * phi_ij
      end do
      kappa_out = kappa_out + (VMR_bg(i) * lam_g(i)) / kappa_sum
    end do

    deallocate(lam_g)

  end subroutine kappa_a_mix

  !! eta for background gas
  subroutine eta_a_mix(n_bg, sp_bg, VMR_bg, T, eta_out)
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
      select case(trim(sp_bg(i)))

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
        print*, 'Background gas species data not found: ', trim(sp_bg(i))
        print*, 'STOP'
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

  end subroutine eta_a_mix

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

end module mini_cloud_3_gamma_mix_mod
