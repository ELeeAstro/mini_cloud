module mini_cloud_3_lognormal_mix_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  implicit none

  integer, parameter :: dp = REAL64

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
  real(dp), parameter :: bar = 1.0e6_dp
  real(dp), parameter :: atm = 1.01325e6_dp
  real(dp), parameter :: pa = 10.0_dp
  real(dp), parameter :: mmHg = 1333.22387415_dp

  !! Global atmospheric variables
  real(dp) :: T, mu, nd_atm, rho, p, grav, Rd, cp
  real(dp) :: mfp_a, eta_a, nu_a, cT, met, kap_a

  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3

  !! Cloud properties container
  type cld_sp

    integer :: idx

    character(len=20) :: sp
    real(dp) :: rho_d, mol_w_sp, Rd_v
    real(dp) :: r0, V0, m0, d0, r_seed, m_seed

    real(dp) :: sat, p_vap, vth, sig, D, alp_c, Kn_crit

    real(dp) :: mol_w_v, m_v, v2c

    integer :: inuc
    real(dp) :: Nf, alp_nuc, g

    real(dp) :: lh

  end type cld_sp

  integer :: ndust

  !! Cloud properties array
  type(cld_sp), dimension(:), allocatable :: cld

  !$omp threadprivate(T, mu, nd_atm, rho, p, grav, cp, Rd, mfp_a, eta_a, kap_a, nu_a, cT, met, cld, ndust)

  !! Diameter, LJ potential and molecular weight for background gases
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

  !! Arrays for background gas mixture viscosity
  real(dp), allocatable, dimension(:) :: d_g, LJ_g, molg_g, eta_g

  !$omp threadprivate(d_g, LJ_g, molg_g, eta_g)


  !! Bounds on the mass-space lognormal width sigma_m (radius-space sigma_r = sigma_m**(1/3)).
  !! Used for the rates in RHS_mom and by reproject_q2; mini_cloud_vf*_mod use the same values.
  real(dp), parameter, public :: sig_m_min = 1.01_dp    ! sigma_r ~ 1.0033
  real(dp), parameter, public :: sig_m_max = 27.0_dp    ! sigma_r = 3
  real(dp), parameter :: lnsig2_min = log(sig_m_min)**2
  real(dp), parameter :: lnsig2_max = log(sig_m_max)**2

  public :: mini_cloud_3_lognormal_mix, RHS_mom, jac_dum, reproject_q2
  private :: calc_coal, calc_coag, calc_cond, calc_hom_nuc, calc_seed_evap, &
    & p_vap_sp, sig_sp, l_heat_sp, eta_a_mix, kappa_a_mix, cloud_sp

  contains

  subroutine mini_cloud_3_lognormal_mix(ilay, T_in, P_in, grav_in, mu_in, met_in, cp_in, &
      & bg_VMR_in, t_end, sp_in, sp_bg, n_in, q_v, q_0, q_1, q_2, dTdt)
    implicit none

    integer, intent(in) :: n_in, ilay
    character(len=20), dimension(n_in), intent(in) :: sp_in
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, t_end, met_in, cp_in
    real(dp), dimension(:), intent(in) :: bg_VMR_in

    real(dp), intent(inout) :: q_0, q_2
    real(dp), dimension(n_in), intent(inout) :: q_v, q_1
    real(dp), intent(out) :: dTdt

    integer :: ncall
    integer :: i_q0, i_q1_s, i_q1_e, i_q2, i_qv_s, i_qv_e

    real(dp) :: t_now

    integer :: n_eq
    real(dp), allocatable, dimension(:) :: y
    real(dp), allocatable, dimension(:) :: rwork
    integer, allocatable, dimension(:) :: iwork
    integer :: itol, itask, istate, iopt, mf
    integer :: rworkdim, iworkdim
    real(dp) :: rtol, atol

    integer :: n_bg
    real(dp), allocatable, dimension(:) :: VMR_bg
    real(dp), dimension(n_in) :: q_1_old
    real(dp) :: Q_latent

    ndust = n_in

    ! State vector for one internally mixed grain population:
    !   y(1)              = q_0, total particle number mixing ratio
    !   y(2:1+ndust)     = q_1(:), per-material condensed mass mixing ratios
    !   y(2+ndust)       = q_2, total mixed-particle second mass moment / rho**2
    !   y(3+ndust:...)   = q_v(:), per-material vapour mass mixing ratios
    n_eq = 2*ndust + 2

    i_q0   = 1
    i_q1_s = 2
    i_q1_e = 1 + ndust
    i_q2   = 2 + ndust
    i_qv_s = 3 + ndust
    i_qv_e = 2 + 2*ndust

    T = T_in
    p = P_in * 10.0_dp

    n_bg = size(bg_VMR_in)
    allocate(VMR_bg(n_bg))
    VMR_bg(:) = bg_VMR_in(:)

    mu = mu_in
    met = met_in
    cp = cp_in * 1e7_dp * 1e-3_dp
    grav = grav_in * 100.0_dp

    nd_atm = p/(kb*T)
    rho = (p*mu*amu)/(kb * T)
    cT = sqrt((2.0_dp * kb * T) / (mu * amu))
    Rd = R_gas/mu

    call eta_a_mix(n_bg, sp_bg, VMR_bg, T, eta_a)
    nu_a = eta_a/rho
    mfp_a = (2.0_dp*eta_a/rho) * sqrt((pi * mu)/(8.0_dp*R_gas*T))

    call kappa_a_mix(n_bg, sp_bg, VMR_bg, T, kap_a)

    call cloud_sp(ndust, sp_in, T, rho, mu)

    itask = 1
    istate = 1
    iopt = 1

    mf = 22
    rworkdim = 22 + 9*n_eq + n_eq**2
    iworkdim = 20 + n_eq
    allocate(rwork(rworkdim), iwork(iworkdim))

    itol = 1
    rtol = 1.0e-3_dp
    atol = 1.0e-30_dp

    rwork(:) = 0.0_dp
    iwork(:) = 0

    rwork(1) = 0.0_dp
    rwork(5) = 0.0_dp
    rwork(6) = 0.0_dp
    rwork(7) = 0.0_dp

    iwork(5) = 0
    iwork(6) = 1000000
    iwork(7) = 1

    allocate(y(n_eq))

    y(i_q0) = q_0
    y(i_q1_s:i_q1_e) = q_1(:)
    y(i_q2) = q_2
    y(i_qv_s:i_qv_e) = q_v(:)

    q_1_old(:) = q_1(:)

    y(:) = max(y(:),1e-30_dp)

    t_now = 0.0_dp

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

    y(:) = max(y(:),1e-30_dp)

    q_0 = y(i_q0)
    q_1(:) = y(i_q1_s:i_q1_e)
    q_2 = y(i_q2)
    q_v(:) = y(i_qv_s:i_qv_e)

    call reproject_q2(q_0, q_1(:), q_2, nd_atm)

    Q_latent = sum(cld(:)%lh * (q_1_old(:) - q_1(:)))
    dTdt = -Q_latent/(cp*t_end)

    deallocate(y, rwork, iwork, d_g, LJ_g, molg_g, eta_g, VMR_bg, cld)

  end subroutine mini_cloud_3_lognormal_mix

  subroutine reproject_q2(q_0, q_1, q_2, nd_atm_in)
    !! Keep the stored second moment consistent with the sigma_m bounds used for the rates.
    !! ln^2 sigma_m = ln(N Z / M^2) = ln(q_0 q_2 n_atm / q_1^2). Inside [lnsig2_min, lnsig2_max] q_2 is
    !! left untouched (it floats freely and sets sigma); outside, q_2 is reset so sigma_m sits on the
    !! bound. q_0 (number) and q_1 (mass) are never changed. N Z / M^2 < 1 is unrealisable for any
    !! distribution (negative variance) and is lifted to the lower bound. Call after the microphysics
    !! solve and after vertical transport. Cloud-free layers (tracers at the 1e-30 floor) are skipped.
    implicit none
    real(dp), intent(in) :: q_0, nd_atm_in
    real(dp), dimension(:), intent(in) :: q_1
    real(dp), intent(inout) :: q_2
    real(dp), parameter :: q_active = 2.0e-30_dp   ! condensed-mass (q_1) activity threshold, 2x the 1e-30 tracer floor. q_0 is not tested: mass with q_0 at the floor must still settle
    real(dp) :: q1t, lnsig2

    q1t = sum(q_1(:))
    if ((q_0 <= 0.0_dp) .or. (q1t <= q_active)) return   ! active = condensed mass present; q_0 may sit at the floor

    lnsig2 = log(max(q_0 * max(q_2, 1.0e-300_dp) * nd_atm_in / q1t**2, 1.0e-300_dp))
    if (lnsig2 > lnsig2_max) then
      q_2 = q1t**2 * exp(lnsig2_max) / (q_0 * nd_atm_in)
    else if (lnsig2 < lnsig2_min) then
      q_2 = q1t**2 * exp(lnsig2_min) / (q_0 * nd_atm_in)
    end if

  end subroutine reproject_q2

  subroutine RHS_mom(n_eq, time, y, f)
    implicit none

    integer, intent(in) :: n_eq
    real(dp), intent(inout) :: time
    real(dp), dimension(n_eq), intent(in) :: y
    real(dp), dimension(n_eq), intent(out) :: f

    integer :: j
    integer :: i_q0, i_q1_s, i_q1_e, i_q2, i_qv_s, i_qv_e

    real(dp) :: f_coag0, f_coag2, f_coal0, f_coal2
    real(dp) :: m_c, m_med, r_c, r_med, r_n
    real(dp) :: beta, vf_s, vf_e, vf, fx
    real(dp) :: N_c, rho_c_t, rho_d_m, Z_c_t, x_seed
    real(dp) :: lnsig2
    real(dp) :: Kn, Kn_b, Kn_n, Kn_m, Kn_m2
    real(dp) :: vol_sum, J_seed, dZ_nuc, dZ_cond, dZ_coll

    real(dp), dimension(ndust) :: rho_c, rho_v, V_mix
    real(dp), dimension(ndust) :: p_v, n_v
    real(dp), dimension(ndust) :: f_nuc_hom, f_cond1, f_cond2, f_seed_evap
    real(dp), dimension(n_eq) :: yl

    i_q0   = 1
    i_q1_s = 2
    i_q1_e = 1 + ndust
    i_q2   = 2 + ndust
    i_qv_s = 3 + ndust
    i_qv_e = 2 + 2*ndust

    !! Floored local copy: DLSODE's y must not be modified here (it is the solver's trial state,
    !! also used for the finite-difference Jacobian, mf = 22).
    yl(:) = max(y(:),1e-30_dp)
    f(:) = 0.0_dp

    N_c      = yl(i_q0)*nd_atm
    rho_c(:) = yl(i_q1_s:i_q1_e)*rho
    Z_c_t    = yl(i_q2)*rho**2
    rho_v(:) = yl(i_qv_s:i_qv_e)*rho

    p_v(:) = rho_v(:) * cld(:)%Rd_v * T
    n_v(:) = p_v(:)/(kb*T)

    rho_c_t = sum(rho_c(:))
    x_seed = cld(1)%m_seed

    m_c = max(rho_c_t/N_c, x_seed)

    ! Additive-volume mixed-material density for compact internally mixed grains.
    vol_sum = sum(rho_c(:)/cld(:)%rho_d)
    if (vol_sum > 0.0_dp) then
      rho_d_m = rho_c_t / vol_sum
      V_mix(:) = (rho_c(:)/cld(:)%rho_d) / vol_sum
    else
      rho_d_m = cld(1)%rho_d
      V_mix(:) = 0.0_dp
      V_mix(1) = 1.0_dp
    end if

    ! Lognormal sigma_g from the total mixed-particle mass moments.
    lnsig2 = min(max(log((N_c*Z_c_t)/(rho_c_t**2)), lnsig2_min), lnsig2_max)

    m_med = max(m_c * exp(-0.5_dp * lnsig2), x_seed)

    r_med = max(((3.0_dp*m_med)/(4.0_dp*pi*rho_d_m))**(third), r_seed)
    !! Number-mean radius <r> = r_med exp(ln^2 sigma_r / 2) = r_med exp(ln^2 sigma_m / 18)
    r_n   = max(r_med * exp(lnsig2/18.0_dp), r_seed)
    r_c   = max(((3.0_dp*m_c)  /(4.0_dp*pi*rho_d_m))**(third), r_seed)

    Kn = mfp_a/r_med

    Kn_n  = Kn * exp( 1.0_dp/18.0_dp * lnsig2)
    Kn_m  = Kn * exp(-5.0_dp/18.0_dp * lnsig2)
    Kn_m2 = Kn * exp(-11.0_dp/18.0_dp * lnsig2)

    Kn_b = min(Kn_m, 100.0_dp)
    beta = 1.0_dp + Kn_b*(1.165_dp + 0.483_dp * exp(-0.997_dp/Kn_b))

    vf_s = (2.0_dp * beta * grav * r_c**2 * (rho_d_m - rho))/(9.0_dp * eta_a) &
      & * (1.0_dp + ((0.45_dp*grav*r_c**3*rho*rho_d_m)/(54.0_dp*eta_a**2))**(0.4_dp))**(-1.25_dp)

    vf_e = (sqrt(pi)*grav*rho_d_m*r_c)/(2.0_dp*cT*rho)

    fx = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Kn)))
    vf = fx*vf_s + (1.0_dp - fx)*vf_e

    cld(:)%sat = p_v(:)/cld(:)%p_vap

    call calc_cond(ndust, r_med, Kn, Kn_m, Kn_m2, n_v, V_mix, lnsig2, f_cond1, f_cond2)

    ! Prevent unphysical growth from depleted vapour and unphysical evaporation
    ! of a material that is absent from the mixed grains.
    do j = 1, ndust
      if ((rho_v(j)/rho <= 1e-28_dp) .and. (f_cond1(j) > 0.0_dp)) then
        f_cond1(j) = 0.0_dp
        f_cond2(j) = 0.0_dp
      end if
      if ((rho_c(j)/rho <= 1e-28_dp) .and. (f_cond1(j) < 0.0_dp)) then
        f_cond1(j) = 0.0_dp
        f_cond2(j) = 0.0_dp
      end if
    end do

    call calc_hom_nuc(ndust, n_v, f_nuc_hom)

    call calc_seed_evap(ndust, N_c, m_c, f_cond1, f_seed_evap)

    call calc_coag(m_med, r_med, lnsig2, Kn, f_coag0, f_coag2)

    call calc_coal(r_med, r_n, r_c, vf, lnsig2, Kn_n, Kn_m, f_coal0, f_coal2)

    ! This mixed-grain closure assumes species 1 is the unique seed-forming
    ! material. Other materials change the composition of the same particle
    ! population by surface growth/evaporation.
    J_seed = f_nuc_hom(1) + f_seed_evap(1)

    f(i_q0) = J_seed + (f_coag0 + f_coal0)*N_c**2

    f(i_q1_s:i_q1_e) = f_cond1(:)*N_c
    f(i_q1_s) = f(i_q1_s) + x_seed*J_seed

    dZ_nuc  = x_seed**2 * J_seed
    dZ_cond = 2.0_dp * rho_c_t * sum(f_cond2(:))
    dZ_coll = (f_coag2 + f_coal2) * rho_c_t**2
    f(i_q2) = dZ_nuc + dZ_cond + dZ_coll

    f(i_qv_s:i_qv_e) = -cld(:)%v2c*f_cond1(:)*N_c
    f(i_qv_s) = f(i_qv_s) - x_seed*J_seed

    f(i_q0) = f(i_q0)/nd_atm
    f(i_q1_s:i_q1_e) = f(i_q1_s:i_q1_e)/rho
    f(i_q2) = f(i_q2)/rho**2
    f(i_qv_s:i_qv_e) = f(i_qv_s:i_qv_e)/rho

  end subroutine RHS_mom
  subroutine calc_cond(ndust, r_med, Kn, Kn_m, Kn_m2, n_v, V_mix, lnsig2, dmdt1, dmdt2)
    implicit none

    integer, intent(in) :: ndust
    real(dp), intent(in) :: r_med, Kn, Kn_m, Kn_m2, lnsig2
    real(dp), dimension(ndust), intent(in) :: n_v, V_mix

    real(dp), dimension(ndust), intent(out) :: dmdt1, dmdt2

    integer :: j
    real(dp) :: dmdt_low1, dmdt_high1, dmdt_low2, dmdt_high2
    real(dp) :: low_coeff, high_coeff, driving
    real(dp) :: Knd_m, Knd_m2, fx_m, fx_m2, Kn_crit_m, Kn_crit_m2

    do j = 1, ndust

      !! Rate coefficients with the common driving factor n_v (1 - 1/S) removed. The regime switch
      !! (Kn_crit) depends only on these, so it stays finite at S = 1 and for V_mix = 0.
      low_coeff  = 4.0_dp * pi * r_med * cld(j)%D * cld(j)%m0
      high_coeff = 4.0_dp * pi * r_med**2 * cld(j)%vth * cld(j)%m0 * cld(j)%alp_c
      driving = n_v(j) * (1.0_dp - 1.0_dp/cld(j)%sat)

      dmdt_low1 = low_coeff * driving * exp(1.0_dp/18.0_dp * lnsig2)
      dmdt_low2 = low_coeff * driving * exp(7.0_dp/18.0_dp * lnsig2)

      dmdt_high1 = high_coeff * driving * exp(2.0_dp/9.0_dp * lnsig2)
      dmdt_high2 = high_coeff * driving * exp(8.0_dp/9.0_dp * lnsig2)

      if (cld(j)%sat < 1.0_dp) then
        dmdt_high1 = dmdt_high1 * V_mix(j)
        dmdt_low1  = dmdt_low1  * V_mix(j)
        dmdt_high2 = dmdt_high2 * V_mix(j)
        dmdt_low2  = dmdt_low2  * V_mix(j)
      end if

      Kn_crit_m  = Kn * (high_coeff/low_coeff) * exp((2.0_dp/9.0_dp - 1.0_dp/18.0_dp) * lnsig2)
      Kn_crit_m2 = Kn * (high_coeff/low_coeff) * exp((8.0_dp/9.0_dp - 7.0_dp/18.0_dp) * lnsig2)

      Knd_m  = Kn_m  / Kn_crit_m
      Knd_m2 = Kn_m2 / Kn_crit_m2

      fx_m  = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Knd_m)))
      fx_m2 = 0.5_dp * (1.0_dp - tanh(2.0_dp*log10(Knd_m2)))

      dmdt1(j) = dmdt_low1 * fx_m  + dmdt_high1 * (1.0_dp - fx_m)
      dmdt2(j) = dmdt_low2 * fx_m2 + dmdt_high2 * (1.0_dp - fx_m2)

    end do

  end subroutine calc_cond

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

        ln_ss = log(cld(j)%sat)
        f0 = 4.0_dp * pi * cld(j)%r0**2
        kbT = kb * T

        alpha = cld(j)%alp_nuc
        Nf = cld(j)%Nf

        theta_inf = (f0 * cld(j)%sig)/(kbT)
        N_inf = (((twothird) * theta_inf) / ln_ss)**3

        N_star = 1.0_dp + (N_inf / 8.0_dp) &
          & * (1.0_dp + sqrt(1.0_dp + 2.0_dp*(Nf/N_inf)**third) &
          & - 2.0_dp*(Nf/N_inf)**third)**3
        N_star = max(1.00001_dp, N_star)
        N_star_1 = N_star - 1.0_dp

        dg_rt = theta_inf * (N_star_1 / (N_star_1**third + Nf**third))

        Zel = sqrt((theta_inf / (9.0_dp * pi * (N_star_1)**(4.0_dp/3.0_dp))) &
          & * ((1.0_dp + 2.0_dp*(Nf/N_star_1)**third)/(1.0_dp + (Nf/N_star_1)**third)**3))

        tau_gr = (f0 * N_star**(twothird)) * alpha * sqrt(kbT &
          & / (2.0_dp * pi * cld(j)%mol_w_v * amu)) * n_v(j)

        J_hom(j) = n_v(j) * tau_gr * Zel * exp(max(-300.0_dp, N_star_1*ln_ss - dg_rt))

        if (J_hom(j) < 1e-10_dp) J_hom(j) = 0.0_dp

      else
        J_hom(j) = 0.0_dp
      end if

    end do

  end subroutine calc_hom_nuc

  subroutine calc_seed_evap(ndust, N_c, m_c, f_cond, J_evap)
    implicit none

    integer, intent(in) :: ndust
    real(dp), intent(in) :: N_c, m_c
    real(dp), dimension(ndust), intent(in) :: f_cond

    real(dp), dimension(ndust), intent(out) :: J_evap

    integer :: j
    real(dp) :: tau_evap

    do j = 1, ndust

      if (cld(j)%inuc == 0) then
        J_evap(j) = 0.0_dp
        cycle
      end if

      if (f_cond(j) >= 0.0_dp) then
        J_evap(j) = 0.0_dp
      else
        if (m_c <= (1.001_dp * cld(j)%m_seed)) then
          tau_evap = 0.1_dp
          J_evap(j) = -N_c/tau_evap
        else
          J_evap(j) = 0.0_dp
        end if
      end if

    end do

  end subroutine calc_seed_evap

  subroutine calc_coag(m_med, r_med, lnsig2, Kn_in, f_coag0, f_coag2)
    implicit none

    real(dp), intent(in) :: m_med, r_med, lnsig2, Kn_in

    real(dp), intent(out) :: f_coag0, f_coag2

    real(dp) :: Knd0, phi0, Kl0, Kh0, exp_fac_l_0, exp_fac_h_0
    real(dp) :: Knd2, phi2, Kl2, Kh2, exp_fac_l_2, exp_fac_h_2

    real(dp) :: Kn
    real(dp), parameter :: A = 1.639_dp, H = 1.0_dp/sqrt(2.0_dp)

    Kn = min(Kn_in, 100.0_dp)

    exp_fac_l_0 = (1.0_dp + exp(1.0_dp/9.0_dp * lnsig2) + Kn*A*(exp(1.0_dp/18.0_dp * lnsig2) + exp(5.0_dp/18.0_dp * lnsig2)))
    exp_fac_l_2 = (1.0_dp + exp(1.0_dp/9.0_dp * lnsig2) + Kn*A*(exp(-5.0_dp/18.0_dp * lnsig2) + exp(-1.0_dp/18.0_dp * lnsig2)))

    exp_fac_h_0 = H * (exp(25.0_dp/72.0_dp * lnsig2) + 2.0_dp*exp(5.0_dp/72.0_dp * lnsig2) + exp(1.0_dp/72.0_dp * lnsig2))
    exp_fac_h_2 = H * (exp(37.0_dp/72.0_dp * lnsig2) + 2.0_dp*exp(17.0_dp/72.0_dp * lnsig2) + exp(13.0_dp/72.0_dp * lnsig2))

    Kl0 = (4.0_dp*kb*T)/(3.0_dp*eta_a) * exp_fac_l_0
    Kl2 = (4.0_dp*kb*T)/(3.0_dp*eta_a) * exp_fac_l_2

    Kh0 = 2.0_dp * sqrt((8.0_dp*pi*kb*T)/m_med) * r_med**2 * exp_fac_h_0
    Kh2 = 2.0_dp * sqrt((8.0_dp*pi*kb*T)/m_med) * r_med**2 * exp_fac_h_2

    Knd0 = (2.0_dp*sqrt(2.0_dp)/pi) * Kl0/Kh0
    phi0 = 1.0_dp/sqrt(1.0_dp + pi**2/8.0_dp * Knd0**2)

    Knd2 = (2.0_dp*sqrt(2.0_dp)/pi) * Kl2/Kh2
    phi2 = 1.0_dp/sqrt(1.0_dp + pi**2/8.0_dp * Knd2**2)

    f_coag0 = -0.5_dp * Kl0 * phi0
    f_coag2 = Kl2 * phi2

  end subroutine calc_coag

  subroutine calc_coal(r_med, r_n, r_c, vf, lnsig2, Kn_n, Kn_m, f_coal0, f_coal2)
    implicit none

    real(dp), intent(in) :: r_med, r_n, r_c, vf, lnsig2, Kn_n, Kn_m

    real(dp), intent(out) :: f_coal0, f_coal2

    real(dp) :: d_vf, Stk, E_n, E_m, exp_fac_0, exp_fac_2, K0
    real(dp), parameter :: eps = 0.5_dp

    d_vf = eps * vf

    if (Kn_n >= 1.0_dp) then
      E_n = 1.0_dp
    else
      Stk = (vf * d_vf)/(grav * r_n)
      E_n = max(0.0_dp, 1.0_dp - 0.42_dp*Stk**(-0.75_dp))
    end if

    if (Kn_m >= 1.0_dp) then
      E_m = 1.0_dp
    else
      Stk = (vf * d_vf)/(grav * r_c)
      E_m = max(0.0_dp, 1.0_dp - 0.42_dp*Stk**(-0.75_dp))
    end if

    exp_fac_0 = (exp(2.0_dp/9.0_dp * lnsig2) + exp(1.0_dp/9.0_dp * lnsig2))
    exp_fac_2 = (exp(8.0_dp/9.0_dp * lnsig2) + exp(7.0_dp/9.0_dp * lnsig2))

    K0 = 2.0_dp * pi * r_med**2 * d_vf

    f_coal0 = -0.5_dp * K0 * E_n * exp_fac_0
    f_coal2 =           K0 * E_m * exp_fac_2

  end subroutine calc_coal

  subroutine cloud_sp(ndust, sp_in, T, rho, mu)
    implicit none

    integer, intent(in) :: ndust
    character(len=20), dimension(ndust), intent(in) :: sp_in
    real(dp), intent(in) :: T, rho, mu

    integer :: j

    allocate(cld(ndust))

    do j = 1, ndust

      cld(j)%idx = j
      cld(j)%sp = sp_in(j)

      select case(trim(cld(j)%sp))

      case('C')
        cld(j)%mol_w_sp = 12.0107_dp
        cld(j)%rho_d = 2.27_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 5.0_dp
        cld(j)%alp_nuc = 1.0_dp
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('TiC')
        cld(j)%mol_w_sp = 59.8777_dp
        cld(j)%rho_d = 4.93_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 47.8670_dp
        cld(j)%v2c = (2.0_dp*cld(j)%mol_w_v)/(2.0_dp*cld(j)%mol_w_sp)

      case('SiC')
        cld(j)%mol_w_sp = 40.0962_dp
        cld(j)%rho_d = 3.21_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 68.1817_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('CaTiO3')
        cld(j)%mol_w_sp = 135.943_dp
        cld(j)%rho_d = 3.98_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 40.0780_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('Al2O3')
        cld(j)%mol_w_sp = 101.961_dp
        cld(j)%rho_d = 3.986_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 26.98153860_dp
        cld(j)%v2c = 2.0_dp*cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('TiO2')
        cld(j)%mol_w_sp = 79.866_dp
        cld(j)%rho_d = 4.23_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 0.0_dp
        cld(j)%alp_nuc = 1.0_dp
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('VO')
        cld(j)%mol_w_sp = 66.94090_dp
        cld(j)%rho_d = 5.76_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('Fe')
        cld(j)%mol_w_sp = 55.845_dp
        cld(j)%rho_d = 7.87_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('FeO')
        cld(j)%mol_w_sp = 71.8444_dp
        cld(j)%rho_d = 5.99_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 55.845_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('Fe2O3')
        cld(j)%mol_w_sp = 159.6882_dp
        cld(j)%rho_d = 5.25_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 55.845_dp
        cld(j)%v2c = 2.0_dp*cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('FeS')
        cld(j)%mol_w_sp = 87.91_dp
        cld(j)%rho_d = 4.84_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 55.845_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('Mg2SiO4')
        cld(j)%mol_w_sp = 140.693_dp
        cld(j)%rho_d = 3.21_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 24.305_dp
        cld(j)%v2c = 2.0_dp*cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('MgSiO3')
        cld(j)%mol_w_sp = 100.389_dp
        cld(j)%rho_d = 3.19_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 24.305_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('MgO')
        cld(j)%mol_w_sp = 40.3044_dp
        cld(j)%rho_d = 3.6_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 24.305_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('MgS')
        cld(j)%mol_w_sp = 56.37_dp
        cld(j)%rho_d = 2.84_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 24.305_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('SiO2')
        cld(j)%mol_w_sp = 60.084_dp
        cld(j)%rho_d = 2.648_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 44.085_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('SiO')
        cld(j)%mol_w_sp = 44.085_dp
        cld(j)%rho_d = 2.18_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 0.0_dp
        cld(j)%alp_nuc = 1.0_dp
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('SiS')
        cld(j)%mol_w_sp = 60.1505_dp
        cld(j)%rho_d = 2.18_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('Cr')
        cld(j)%mol_w_sp = 51.996_dp
        cld(j)%rho_d = 7.19_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('MnS')
        cld(j)%mol_w_sp = 87.003_dp
        cld(j)%rho_d = 4.08_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 54.938045_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('Na2S')
        cld(j)%mol_w_sp = 78.0445_dp
        cld(j)%rho_d = 1.856_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 22.98976928_dp
        cld(j)%v2c = 2.0_dp*cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('ZnS')
        cld(j)%mol_w_sp = 97.445_dp
        cld(j)%rho_d = 4.09_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 65.38_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('KCl')
        cld(j)%mol_w_sp = 74.551_dp
        cld(j)%rho_d = 1.99_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 5.0_dp
        cld(j)%alp_nuc = 1.0_dp
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('NaCl')
        cld(j)%mol_w_sp = 58.443_dp
        cld(j)%rho_d = 2.165_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 1
        cld(j)%Nf = 5.0_dp
        cld(j)%alp_nuc = 1.0_dp
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('NH4Cl')
        cld(j)%mol_w_sp = 53.4915_dp
        cld(j)%rho_d = 1.52_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 36.4609_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('H2O')
        cld(j)%mol_w_sp = 18.015_dp
        cld(j)%rho_d = 0.93_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('NH3')
        cld(j)%mol_w_sp = 17.031_dp
        cld(j)%rho_d = 0.87_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('CH4')
        cld(j)%mol_w_sp = 16.043_dp
        cld(j)%rho_d = 0.425_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('CO')
        cld(j)%mol_w_sp = 28.0101_dp
        cld(j)%rho_d = 1.14_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('CO2')
        cld(j)%mol_w_sp = 44.0095_dp
        cld(j)%rho_d = 1.98_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('H2SO4')
        cld(j)%mol_w_sp = 98.0785_dp
        cld(j)%rho_d = 1.8302_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 80.0632_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('NH4SH')
        cld(j)%mol_w_sp = 51.1114_dp
        cld(j)%rho_d = 1.17_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = 34.08_dp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('H2S')
        cld(j)%mol_w_sp = 34.08_dp
        cld(j)%rho_d = 1.12_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case('O2')
        cld(j)%mol_w_sp = 31.9988_dp
        cld(j)%rho_d = 1.141_dp
        cld(j)%alp_c = 1.0_dp
        cld(j)%inuc = 0
        cld(j)%mol_w_v = cld(j)%mol_w_sp
        cld(j)%v2c = cld(j)%mol_w_v/cld(j)%mol_w_sp

      case default
        print*, 'Cloud species not found: ', trim(cld(j)%sp)
        print*, 'STOP'
        stop
      end select

      cld(j)%m0 = cld(j)%mol_w_sp * amu
      cld(j)%V0 = cld(j)%m0 / cld(j)%rho_d
      cld(j)%r0 = ((3.0_dp*cld(j)%V0)/(4.0_dp*pi))**(third)
      if (cld(j)%inuc == 0) then
        cld(j)%m_seed = 0.0_dp
      else
        cld(j)%m_seed = V_seed * cld(j)%rho_d
      end if
      cld(j)%d0 = 2.0_dp * cld(j)%r0

      cld(j)%p_vap = p_vap_sp(cld(j)%sp, T)
      cld(j)%vth = sqrt((kb*T)/(2.0_dp*pi*cld(j)%mol_w_v*amu))
      cld(j)%D = 5.0_dp/(16.0_dp*Avo*cld(j)%d0**2*rho) * &
        & sqrt((R_gas*T*mu)/(2.0_dp*pi) * (cld(j)%mol_w_v + mu)/cld(j)%mol_w_v)
      cld(j)%sig = sig_sp(cld(j)%sp, T)
      cld(j)%Rd_v = R_gas/cld(j)%mol_w_v
      cld(j)%lh = l_heat_sp(cld(j)%sp, T, cld(j)%mol_w_sp)

    end do

  end subroutine cloud_sp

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
      ! Wakeford et al. (2017) -  taken from VIRGA
      p_vap = 10.0_dp**(-72160.0_dp/T + 30.24_dp - log10(p/1e6_dp) - 2.0_dp*met) * bar
      ! Kozasa et al. (1987)
      !p_vap = exp(-79568.2_dp/T + 42.0204_dp) * atm
    case('TiO2')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-7.70443e4_dp/T +  4.03144e1_dp - 2.59140e-3_dp*T &
        &  + 6.02422e-7_dp*T**2 - 6.86899e-11_dp*T**3)
    case('VO')
      ! NIST 5 param fit
      p_vap = exp(-6.74603e4_dp/T + 3.82717e1_dp - 2.78551e-3_dp*T &
        & + 5.72078e-7_dp*T**2 - 7.41840e-11_dp*T**3)
    case('Al2O3')
      ! Wakeford et al. (2017) - taken from CARMA
      p_vap = 10.0_dp**(17.7_dp - 45892.6_dp/T - 1.66_dp*met) * bar
      ! Kozasa et al. (1987)
      !p_vap = exp(-73503.0_dp/T + 22.005_dp) * atm
    case('Fe')
      ! Visscher et al. (2010) - taken from CARMA
      p_vap = 10.0_dp**(7.23_dp - 20995.0_dp/T) * bar
      ! Elspeth note: Changed to Ackerman & Marley et al. (2001) expression
      ! if (T > 1800.0_dp) then
      !   p_vap = exp(9.86_dp - 37120.0_dp/T) * bar
      ! else
      !   p_vap = exp(15.71_dp - 47664.0_dp/T) * bar
      ! end if
    case('FeS')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-5.69922e4_dp/T + 3.86753e1_dp - 4.68301e-3_dp*T &
        & + 1.03559e-6_dp*T**2 - 8.42872e-11_dp*T**3)
    case('FeO')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-6.30018e4_dp/T + 3.66364e1_dp - 2.42990e-3_dp*T &
        & + 3.18636e-7_dp*T**2)
    case('Mg2SiO4')
      ! Visscher et al. (2010)/Visscher notes - taken from CARMA
      p_vap = 10.0_dp**(14.88_dp - 32488.0_dp/T - 1.4_dp*met - 0.2_dp*log10(p/1e6_dp)) * bar
      ! Kozasa et al. (1989) - Seems to be too high
      !p_vap = p*10.0**(8.25_dp -  27250.0_dp/T - log10(p/1e6_dp) + 3.58_dp)
    case('MgSiO3','MgSiO3_amorph')
      ! Visscher - taken from VIRGA
      p_vap = 10.0_dp**(13.43_dp - 28665.0_dp/T - met) * bar
      ! Ackerman & Marley (2001)
      !p_vap = exp(-58663.0_dp/T + 25.37_dp) * bar
    case('MgO')
      ! GGChem 5 polynomial NIST fit
      !p_vap = exp(-7.91838e4_dp/T + 3.57312e1_dp + 1.45021e-4_dp*T &
      !  &  - 8.47194e-8*T**2 + 4.49221e-12_dp*T**3)
      ! Corrected expression using NASA9 coefficents
      p_vap = exp(-8.44591675e4_dp/T + 4.58952742e1_dp + 4.38797163e-3_dp*T - 9.84437451e-8_dp*T**2 - 7.30855823e-11_dp*T**3)
    case('SiO2','SiO2_amorph')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-7.28086e4_dp/T + 3.65312e1_dp - 2.56109e-4_dp*T &
        & - 5.24980e-7_dp*T**2 + 1.53343E-10_dp*T**3) 
    case('SiO')
      ! Gail et al. (2013)
      p_vap = exp(-49520.0_dp/T + 32.52_dp)
    case('Cr')
      ! GGChem 5 polynomial NIST fit
      p_vap = exp(-4.78455e+4_dp/T + 3.22423e1_dp - 5.28710e-4_dp*T & 
        &  - 6.17347e-8_dp*T**2 + 2.88469e-12_dp*T**3)
     case('MnS')
      ! Morley et al. (2012)
      p_vap = 10.0_dp**(11.532_dp - 23810.0_dp/T - met) * bar
    case('Na2S')
      ! Morley et al. (2012)
      p_vap =  10.0_dp**(8.550_dp - 13889.0_dp/T - 0.5_dp*met) * bar
    case('ZnS')
      ! Elspeth 5 polynomial Barin data fit
      p_vap = exp(-4.75507888e4_dp/T + 3.66993865e1_dp - 2.49490016e-3_dp*T &
        &  + 7.29116854e-7_dp*T**2 - 1.12734453e-10_dp*T**3)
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
      p_vap = exp(-2.79146e4_dp/T + 3.46023e1_dp - 3.11287e3_dp*T & 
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
      ! Unknown - I think I fit this?
      p_vap = 10.0_dp**(7.0220_dp - 4302.0_dp/T) * bar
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
      !--- E.Lee's fit to Walker & Lumsden (1897) ---
      p_vap = 10.0_dp**(7.8974_dp - 2409.4_dp/T) * bar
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

  function sig_sp(sp, T) result(sig)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T

    real(dp) :: TC, sig

    TC = T - 273.15_dp

    select case(trim(sp))
    case('C')
      sig = 1400.0_dp
    case('TiC')
      sig = 1242.0_dp
    case('SiC')
      sig = 1800.0_dp
    case('CaTiO3')
      sig = 494.0_dp
    case('TiO2')
      sig = 589.79_dp - 0.0708_dp * T
    case('Fe')
      sig = 1862.0_dp - 0.39_dp * (TC - 1530.0_dp)
    case('Fe2O3')
      sig = 410.0_dp
    case('FeO')
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 585.0_dp
    case('Al2O3')
      sig = 1024.0_dp - 0.177_dp * T
    case('MgSiO3')
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 197.3_dp + 0.098_dp * T
    case('Mg2SiO4')
      sig = 436.0_dp
    case('SiO')
      sig = 500.0_dp
    case('SiO2')
      ! Janz 1992 - https://data.nist.gov/od/id/mds2-2298
      sig = 243.2_dp + 0.031_dp * T
    case('MgO')
      ! Pradhan et al. (2009)
      sig = 1170_dp - 0.636_dp*T
    case('Cr')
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
      sig = 141.0_dp - 0.15_dp*TC
    case('NH3')
      sig = 23.4_dp
    case('NH4Cl')
      sig = 56.0_dp
    case('NH4SH')
      sig = 50.0_dp
    case('CH4')
      sig = 14.0_dp
    case('H2S')
      sig = 58.1_dp
    case('S2','S8')
      sig = 60.8_dp
    case default
      print*, 'Species surface tension not found: ', trim(sp)
      print*, 'STOP'
      stop
    end select

    sig = max(10.0_dp, sig)

  end function sig_sp

  !! latent heat for each species
  function l_heat_sp(sp, T, mol_w) result(L_heat)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T, mol_w

    real(dp) :: L_heat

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
      ! Wakeford/VIRGA base-10 CaTiO3 fit with pressure and metallicity terms.
      L_heat = R_gas/mol_w * 72160.0_dp * log(10.0_dp)
    case('Al2O3')
      ! Wakeford/CARMA base-10 Al2O3 fit with metallicity term.
      L_heat = R_gas/mol_w * 45892.6_dp * log(10.0_dp)
    case('TiO2')
      ! GGChem/NIST polynomial TiO2 fit in ln(p_vap).
      L_heat = R_gas/mol_w * (7.70443e4_dp - 2.59140e-3_dp*T**2 &
        & + 2.0_dp*6.02422e-7_dp*T**3 - 3.0_dp*6.86899e-11_dp*T**4)
    case('VO')
      ! NIST polynomial VO fit in ln(p_vap).
      L_heat = R_gas/mol_w * (6.74603e4_dp - 2.78551e-3_dp*T**2 &
        & + 2.0_dp*5.72078e-7_dp*T**3 - 3.0_dp*7.41840e-11_dp*T**4)
    case('Fe')
      ! Visscher/CARMA base-10 inverse-temperature Fe fit.
      L_heat = R_gas/mol_w * 20995.0_dp * log(10.0_dp)
    case('FeS')
      ! GGChem/NIST polynomial FeS fit in ln(p_vap).
      L_heat = R_gas/mol_w * (5.69922e4_dp - 4.68301e-3_dp*T**2 &
        & + 2.0_dp*1.03559e-6_dp*T**3 - 3.0_dp*8.42872e-11_dp*T**4)
    case('FeO')
      ! GGChem/NIST polynomial FeO fit in ln(p_vap).
      L_heat = R_gas/mol_w * (6.30018e4_dp - 2.42990e-3_dp*T**2 &
        & + 2.0_dp*3.18636e-7_dp*T**3)
    case('MgS')
      ! No active MgS vapour pressure expression is defined in p_vap_sp.
      print*, 'Latent heat: no active vapour pressure expression for ', trim(sp)
      print*, 'STOP'
      stop
    case('Mg2SiO4')
      ! Visscher/CARMA base-10 Mg2SiO4 fit with pressure and metallicity terms.
      L_heat = R_gas/mol_w * 32488.0_dp * log(10.0_dp)
    case('MgSiO3','MgSiO3_amorph')
      ! Visscher/VIRGA base-10 MgSiO3 fit with metallicity term.
      L_heat = R_gas/mol_w * 28665.0_dp * log(10.0_dp)
    case('MgO')
      ! Corrected NASA9/GGChem polynomial MgO fit in ln(p_vap).
      L_heat = R_gas/mol_w * (8.44591675e4_dp + 4.38797163e-3_dp*T**2 &
        & - 2.0_dp*9.84437451e-8_dp*T**3 - 3.0_dp*7.30855823e-11_dp*T**4)
    case('SiO2','SiO2_amorph')
      ! GGChem/NIST polynomial SiO2 fit in ln(p_vap).
      L_heat = R_gas/mol_w * (7.28086e4_dp - 2.56109e-4_dp*T**2 &
        & - 2.0_dp*5.24980e-7_dp*T**3 + 3.0_dp*1.53343e-10_dp*T**4)
    case('SiO')
      ! Gail et al. inverse-temperature SiO fit.
      L_heat = R_gas/mol_w * 49520.0_dp
    case('Cr')
      ! GGChem/NIST polynomial Cr fit in ln(p_vap).
      L_heat = R_gas/mol_w * (4.78455e4_dp - 5.28710e-4_dp*T**2 &
        & - 2.0_dp*6.17347e-8_dp*T**3 + 3.0_dp*2.88469e-12_dp*T**4)
    case('MnS')
      ! Morley base-10 inverse-temperature MnS fit with metallicity term.
      L_heat = R_gas/mol_w * 23810.0_dp * log(10.0_dp)
    case('Na2S')
      ! Morley base-10 inverse-temperature Na2S fit with metallicity term.
      L_heat = R_gas/mol_w * 13889.0_dp * log(10.0_dp)
    case('ZnS')
      ! Barin/GGChem polynomial ZnS fit in ln(p_vap).
      L_heat = R_gas/mol_w * (4.75507888e4_dp - 2.49490016e-3_dp*T**2 &
        & + 2.0_dp*7.29116854e-7_dp*T**3 - 3.0_dp*1.12734453e-10_dp*T**4)
    case('KCl')
      ! GGChem/NIST polynomial KCl fit in ln(p_vap).
      L_heat = R_gas/mol_w * (2.69250e4_dp - 2.04903e-3_dp*T**2 &
        & - 2.0_dp*2.83957e-7_dp*T**3 + 3.0_dp*1.82974e-10_dp*T**4)
    case('NaCl')
      ! GGChem/NIST polynomial NaCl fit in ln(p_vap).
      L_heat = R_gas/mol_w * (2.79146e4_dp - 3.11287e3_dp*T**2 &
        & + 2.0_dp*5.30965e-7_dp*T**3 - 3.0_dp*2.59584e-12_dp*T**4)
    case('NH4Cl')
      ! Base-10 inverse-temperature NH4Cl fit.
      L_heat = R_gas/mol_w * 4302.0_dp * log(10.0_dp)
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
      ! Walker & Lumsden base-10 inverse-temperature NH4SH fit.
      L_heat = R_gas/mol_w * 2409.4_dp * log(10.0_dp)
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
        lam_g(n) = 263.5_dp*T**0.751_dp * (1.0_dp - 6.689e-5_dp*T + 3.350e-8_dp*T**2)

      case('O')
        lam_g(n) = 46.70_dp*T**0.77_dp * (1.0_dp - 2.228e-5_dp*T + 5.545e-8_dp*T**2)

      case('H2')
        top = 0.0_dp
        do i = 1, 7
          top = top + A1(i) * (T/33.145_dp)**(i-1)
        end do
        bot = 0.0_dp
        do i = 1, 4
          bot = bot + A2(i) * (T/33.145_dp)**(i-1)
        end do
        lam_g(n) = top/bot * 1e7_dp * 1e-2_dp

      case('He')
        lam_g(n) = -688.0_dp + 591.4_dp*sqrt(T) + 23.64_dp*T &
          & - 0.2095_dp*T**1.5 + 1.0979e-3_dp*T**2

      case('H2O')
        Tr = T/647.27_dp
        lam_g(n) = sqrt(Tr)/(2.02223_dp + 14.11166_dp/Tr + 5.25597_dp/Tr**2 - 2.01870_dp/Tr**3)
        lam_g(n) = lam_g(n) * 1e7_dp * 1e-2_dp

      case('N2')
        Tr = T/126.192_dp
        lam_g(n) = (-50.4059_dp + 1457.09_dp*Tr - 2580.5_dp*Tr**2 + 3616.59_dp*Tr**3 &
          & - 695.367_dp*Tr**4 + 129.796_dp*Tr**5 + 4.03114_dp*Tr**6) &
          & / (99.3852_dp - 151.972_dp*Tr + 229.102_dp*Tr**2 - 22.9451_dp*Tr**3 + 6.0789_dp*Tr**4 + Tr**5)
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case('O2')
        lam_g(n) = -3169.0_dp + 735.7_dp*sqrt(T) - 53.83_dp*T &
          & + 2.583_dp*T**1.5 - 0.05325_dp*T**2 + 4.083e-4_dp*T**2.5

      case('NH3')
        Tr = T/405.56_dp
        lam_g(n) = (86.9294_dp - 170.5502_dp*Tr + 608.0287_dp*Tr**2 &
          & - 100.9764_dp*Tr**3 + 85.1986_dp*T**4) &
          & / (4.68994_dp + 9.21307_dp*Tr - 1.53637_dp*Tr**2 + Tr**3)
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case('CO2')
        Tr = T/304.1282_dp
        lam_g(n) = sqrt(Tr)/(1.51874307e-2_dp + 2.80674040e-2_dp/Tr &
          & + 2.28564190e-2_dp/Tr**2 - 7.41624210e-3_dp/Tr**3)
        lam_g(n) = lam_g(n) * 1e4_dp * 1e-2_dp

      case('CO')
        lam_g(n) = 25.0_dp * 1e4_dp * 1e-2_dp

      case('CH4')
        lam_g(n) = 34.4_dp * 1e4_dp * 1e-2_dp

      case('C2H2')
        lam_g(n) = 21.4_dp * 1e4_dp * 1e-2_dp

      case default
        lam_g(n) = 0.0_dp
      end select

    end do

    kappa_out = 0.0_dp
    do i = 1, n_bg
      kappa_sum = 0.0_dp
      if ((VMR_bg(i) < 1e-20_dp) .or. (lam_g(i) < 1e-20_dp)) cycle
      do j = 1, n_bg
        if (VMR_bg(j) < 1e-20_dp) cycle
        phi_ij_top = (1.0_dp + sqrt(eta_g(i)/eta_g(j)) * (molg_g(j)/molg_g(i))**(0.25_dp))**2
        phi_ij_bot = (4.0_dp/sqrt(2.0_dp)) * sqrt(1.0_dp + (molg_g(i)/molg_g(j)))
        phi_ij = phi_ij_top / phi_ij_bot
        kappa_sum = kappa_sum + VMR_bg(j) * phi_ij
      end do
      kappa_out = kappa_out + (VMR_bg(i) * lam_g(i)) / kappa_sum
    end do

    deallocate(lam_g)

  end subroutine kappa_a_mix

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

    allocate(d_g(n_bg), LJ_g(n_bg), molg_g(n_bg), eta_g(n_bg))

    do i = 1, n_bg
      select case(trim(sp_bg(i)))
      case('OH')
        d_g(i) = d_OH;  LJ_g(i) = LJ_OH;  molg_g(i) = molg_OH
      case('H2')
        d_g(i) = d_H2;  LJ_g(i) = LJ_H2;  molg_g(i) = molg_H2
      case('H2O')
        d_g(i) = d_H2O; LJ_g(i) = LJ_H2O; molg_g(i) = molg_H2O
      case('H')
        d_g(i) = d_H;   LJ_g(i) = LJ_H;   molg_g(i) = molg_H
      case('CO')
        d_g(i) = d_CO;  LJ_g(i) = LJ_CO;  molg_g(i) = molg_CO
      case('CO2')
        d_g(i) = d_CO2; LJ_g(i) = LJ_CO2; molg_g(i) = molg_CO2
      case('O')
        d_g(i) = d_O;   LJ_g(i) = LJ_O;   molg_g(i) = molg_O
      case('CH4')
        d_g(i) = d_CH4; LJ_g(i) = LJ_CH4; molg_g(i) = molg_CH4
      case('C2H2')
        d_g(i) = d_C2H2; LJ_g(i) = LJ_C2H2; molg_g(i) = molg_C2H2
      case('NH3')
        d_g(i) = d_NH3; LJ_g(i) = LJ_NH3; molg_g(i) = molg_NH3
      case('N2')
        d_g(i) = d_N2;  LJ_g(i) = LJ_N2;  molg_g(i) = molg_N2
      case('HCN')
        d_g(i) = d_HCN; LJ_g(i) = LJ_HCN; molg_g(i) = molg_HCN
      case('He')
        d_g(i) = d_He;  LJ_g(i) = LJ_He;  molg_g(i) = molg_He
      case default
        print*, 'Background gas species data not found: ', trim(sp_bg(i))
        print*, 'STOP'
        stop
      end select
    end do

    do i = 1, n_bg
      eta_g(i) = (5.0_dp/16.0_dp) * (sqrt(pi*(molg_g(i)*amu)*kb*T)/(pi*d_g(i)**2)) &
        & * ((((kb*T)/LJ_g(i))**(0.16_dp))/1.22_dp)
    end do

    bot = 0.0_dp
    do i = 1, n_bg
      bot = bot + VMR_bg(i) * sqrt(molg_g(i))
    end do
    y(:) = (VMR_bg(:) * sqrt(molg_g(:)))/bot

    eta_out = 0.0_dp
    do i = 1, n_bg
      do j = 1, n_bg
        Eij = ((2.0_dp*sqrt(molg_g(i)*molg_g(j)))/(molg_g(i) + molg_g(j)))**0.375_dp
        part = (y(i)*y(j))/(sqrt(eta_g(i)*eta_g(j))) * Eij
        eta_out = eta_out + part
      end do
    end do

    eta_out = 1.0_dp/eta_out

  end subroutine eta_a_mix

  subroutine jac_dum (NEQ, X, Y, ML, MU, PD, NROWPD)
    integer, intent(in) :: NEQ, ML, MU, NROWPD
    real(dp), intent(in) :: X
    real(dp), dimension(NEQ), intent(in) :: Y
    real(dp), dimension(NROWPD, NEQ), intent(inout) :: PD
  end subroutine jac_dum

end module mini_cloud_3_lognormal_mix_mod
