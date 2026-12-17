module mini_cloud_sat_rel_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  implicit none

  integer, parameter :: dp = REAL64

  real(dp), parameter :: bar = 1.0e6_dp ! bar to dyne
  real(dp), parameter :: atm = 1.01325e6_dp ! atm to dyne
  real(dp), parameter :: pa = 10.0_dp ! pa to dyne
  real(dp), parameter :: mmHg = 1333.22387415_dp  ! mmHg to dyne

  real(dp), parameter :: pi = 4.0_dp*atan(1.0_dp) ! value of pi
  real(dp), parameter :: twopi = pi * 2.0_dp

  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp ! g mol-1 (note, has to be cgs g mol-1 !!!)
  real(dp), parameter :: R = 8.31446261815324e7_dp

  !! Maximum number of vapours per condensate
  integer, parameter :: nv_max = 2

  !! Condensate properties for mini_cloud_sat_rel_mult
  type cond_sp
    integer :: n_v
    integer, dimension(nv_max) :: nu   ! Vapour units per formula unit
    integer, dimension(nv_max) :: iv   ! Index in q_v
    real(dp), dimension(nv_max) :: v2c, q_v0
    real(dp) :: q_s                    ! Saturation mass mixing ratio of the key vapour
  end type cond_sp

  type(cond_sp), dimension(:), allocatable :: cs
  integer :: ncond, nvap

  !$omp threadprivate(cs, ncond, nvap)

  public :: mini_cloud_sat_rel, mini_cloud_sat_rel_mult, mini_cloud_sat_rel_nh4sh, &
    & dqdt, dqdt_mult, dqdt_nh4sh, latent_heat_sp
  private :: p_vap_sp, vapour_sp, surf_ratio

contains

  subroutine mini_cloud_sat_rel(i, t_step, mol_w_sp, mol_w_v, sp, rho_d, &
    & T_in, P_in, rho_in, met, tau_cond, q_v, q_c)
    implicit none

    integer, intent(in) :: i
    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: t_step
    real(dp), intent(in) :: mol_w_sp, mol_w_v, rho_d, T_in, P_in, rho_in, met, tau_cond

    real(dp), intent(inout) :: q_v, q_c

    real(dp) :: t_now

    integer :: itol, iout, idid
    real(dp) :: rtol, atol

    integer, parameter :: n = 2
    integer, parameter :: lwork = 8*n + 21 !8*N+5*NRDENS+21
    integer, parameter :: liwork = 21
    real(dp), dimension(lwork) :: work
    integer, dimension(liwork) :: iwork

    !! Work variables
    real(dp) :: Tl, pl, rho, Rd_v, p_vap, q_s, nu_key, v2c
    real(dp), dimension(n) :: y
    integer :: ipar
    real(dp), dimension(3) :: rpar

    !! Convert inputs to cgs units
    Tl = T_in
    pl = P_in * 10.0_dp ! Pa to dyne
    rho = rho_in

    !! Vapour pressure and saturation vapour pressure
    p_vap = p_vap_sp(sp, Tl, pl, met)

    !! Equilibrium (sat = 1) vapour mass density rho_s [g cm^-3]
    Rd_v = R/mol_w_v
    q_s = (p_vap/(Rd_v * Tl))/rho

    !! Key vapour units per formula unit
    select case(trim(sp))
    case('Al2O3','Fe2O3','Mg2SiO4','Na2S')
      nu_key = 2.0_dp
    case default
      nu_key = 1.0_dp
    end select

    !! Vapour mass per condensed mass
    v2c = nu_key*mol_w_v/mol_w_sp

    !! Start time integration
    t_now = 0.0_dp

    !! Parameters for dopri5 Runge-Kutta
    itol = 0
    rtol = 1e-3_dp
    atol = 1e-30_dp

    iout = 0

    !! Set ipar and rpar to send through variables into dopri5 to calculate dqdt
    ipar = 0
    rpar(1) = q_s
    rpar(2) = tau_cond
    rpar(3) = v2c

    work(:) = 0.0_dp
    iwork(:) = 0

    !! initial conditions - convert to VMR from MMR
    y(1) = max(q_v,1e-37_dp)
    y(2) = max(q_c,1e-37_dp)

    call dopri5(n,dqdt,t_now,y,t_step, &
      &         rtol,atol,itol, &
      &         solout,iout, &
      &         work,lwork,iwork,liwork,rpar,ipar,idid)

    !! Final results, convert back to MMR
    q_v = max(y(1),1e-37_dp)
    q_c = max(y(2),1e-37_dp)

    if (idid /= 1) then
      print*, 'error in dopri5: ', idid
    end if

  end subroutine mini_cloud_sat_rel

  !! Saturation relaxation for several condensates which can share vapours
  subroutine mini_cloud_sat_rel_mult(i, t_step, n_in, mol_w_sp, sp, sp_v, q_v0, &
    & T_in, P_in, rho_in, met, tau_cond, q_v, q_c)
    implicit none

    integer, intent(in) :: i, n_in
    character(len=20), dimension(n_in), intent(in) :: sp
    character(len=20), dimension(:), intent(in) :: sp_v   ! Name of each vapour in q_v
    real(dp), dimension(:), intent(in) :: q_v0            ! Undepleted mass mixing ratio of each vapour
    real(dp), dimension(n_in), intent(in) :: mol_w_sp
    real(dp), intent(in) :: t_step, T_in, P_in, rho_in, met, tau_cond

    real(dp), dimension(:), intent(inout) :: q_v          ! One per vapour
    real(dp), dimension(n_in), intent(inout) :: q_c

    integer :: j, k, l, n_v
    character(len=20), dimension(nv_max) :: vap
    integer, dimension(nv_max) :: nu
    real(dp), dimension(nv_max) :: mol_w_v

    real(dp) :: t_now

    integer :: itol, iout, idid, n, lwork
    real(dp) :: rtol, atol

    integer, parameter :: liwork = 21
    real(dp), dimension(8*(n_in+size(q_v)) + 21) :: work
    integer, dimension(liwork) :: iwork

    !! Work variables
    real(dp) :: Tl, pl, p_vap
    real(dp), dimension(n_in+size(q_v)) :: y
    integer :: ipar
    real(dp), dimension(1) :: rpar

    ncond = n_in
    nvap = size(q_v)
    if ((size(sp_v) /= nvap) .or. (size(q_v0) /= nvap)) then
      error stop 'mini_cloud_sat_rel_mult: q_v, sp_v and q_v0 must have the same size'
    end if

    !! Convert inputs to cgs units
    Tl = T_in
    pl = P_in * 10.0_dp ! Pa to dyne

    allocate(cs(ncond))

    do j = 1, ncond

      !! Find the index of each vapour in q_v
      call vapour_sp(sp(j), n_v, vap, nu, mol_w_v)
      cs(j)%n_v = 0
      do k = 1, n_v
        do l = 1, nvap
          if (sp_v(l) /= vap(k)) cycle
          cs(j)%n_v = cs(j)%n_v + 1
          cs(j)%iv(cs(j)%n_v) = l
          cs(j)%nu(cs(j)%n_v) = nu(k)
          cs(j)%q_v0(cs(j)%n_v) = q_v0(l)
          !! Vapour mass per condensed mass
          cs(j)%v2c(cs(j)%n_v) = real(nu(k),dp)*mol_w_v(k)/mol_w_sp(j)
          exit
        end do
        if (cs(j)%n_v == 0) then
          print*, 'mini_cloud_sat_rel_mult: key vapour missing in sp_v: ', trim(sp(j)), ' needs ', trim(vap(1))
          error stop 'mini_cloud_sat_rel_mult: key vapour missing in sp_v'
        end if
      end do

      !! Vapour pressure and saturation mass mixing ratio of the key vapour
      p_vap = p_vap_sp(sp(j), Tl, pl, met)
      cs(j)%q_s = max((p_vap/(R/mol_w_v(1) * Tl))/rho_in, 1.0e-300_dp)

    end do

    !! Start time integration
    t_now = 0.0_dp

    !! Parameters for dopri5 Runge-Kutta
    n = nvap + ncond
    lwork = 8*n + 21
    itol = 0
    rtol = 1e-3_dp
    atol = 1e-30_dp
    iout = 0

    ipar = 0
    rpar(1) = tau_cond

    work(:) = 0.0_dp
    iwork(:) = 0

    !! initial conditions
    y(1:nvap) = max(q_v(:),1e-37_dp)
    y(nvap+1:n) = max(q_c(:),1e-37_dp)

    call dopri5(n,dqdt_mult,t_now,y,t_step, &
      &         rtol,atol,itol, &
      &         solout,iout, &
      &         work,lwork,iwork,liwork,rpar,ipar,idid)

    !! Return over-evaporated condensate to the vapour
    do j = 1, ncond
      do k = 1, cs(j)%n_v
        y(cs(j)%iv(k)) = y(cs(j)%iv(k)) + cs(j)%v2c(k)*min(y(nvap+j), 0.0_dp)
      end do
    end do

    !! Final results
    q_v(:) = max(y(1:nvap),1e-37_dp)
    q_c(:) = max(y(nvap+1:n),1e-37_dp)

    if (idid /= 1) then
      print*, 'error in dopri5: ', idid, ' layer: ', i
    end if

    deallocate(cs)

  end subroutine mini_cloud_sat_rel_mult

  !! Saturation relaxation for NH4SH
  !! NH4SH(s) <-> NH3(g) + H2S(g), Kp = P_NH3 * P_H2S [bar^2]
  subroutine mini_cloud_sat_rel_nh4sh(t_step, T_in, P_in, mu_in, tau_cond, &
    & mol_w_nh3, mol_w_h2s, mol_w_nh4sh, q_nh3, q_h2s, q_nh4sh)
    implicit none

    real(dp), intent(in) :: t_step, T_in, P_in, mu_in, tau_cond
    real(dp), intent(in) :: mol_w_nh3, mol_w_h2s, mol_w_nh4sh
    real(dp), intent(inout) :: q_nh3, q_h2s, q_nh4sh

    real(dp) :: t_now

    integer :: itol, iout, idid
    real(dp) :: rtol, atol

    integer, parameter :: n = 3
    integer, parameter :: lwork = 8*n + 21
    integer, parameter :: liwork = 21
    real(dp), dimension(lwork) :: work
    integer, dimension(liwork) :: iwork

    real(dp) :: Tl, P_bar, Kp, tau_eff
    real(dp), dimension(n) :: y
    integer :: ipar
    real(dp), dimension(2) :: rpar

    Tl = T_in
    P_bar = (P_in * 10.0_dp)/bar ! Pa -> dyne cm-2 -> bar

    !! NH4SH(s) <-> NH3(g) + H2S(g), Kp = P_NH3 * P_H2S [bar^2] - Lewis (1969)
    Kp = exp(34.137_dp - 10834.0_dp/Tl)
    tau_eff = max(tau_cond, 1.0e-30_dp)

    t_now = 0.0_dp
    itol = 0
    rtol = 1e-3_dp
    atol = 1e-30_dp
    iout = 0
    ipar = 0
    rpar(1) = Kp / max(P_bar*P_bar, 1.0e-300_dp)
    rpar(2) = tau_eff

    work(:) = 0.0_dp
    iwork(:) = 0

    y(1) = max(q_nh3, 1.0e-37_dp) * mu_in/mol_w_nh3
    y(2) = max(q_h2s, 1.0e-37_dp) * mu_in/mol_w_h2s
    y(3) = max(q_nh4sh, 1.0e-37_dp) * mu_in/mol_w_nh4sh

    call dopri5(n,dqdt_nh4sh,t_now,y,t_step, &
      &         rtol,atol,itol, &
      &         solout,iout, &
      &         work,lwork,iwork,liwork,rpar,ipar,idid)

    q_nh3 = max(y(1) * mol_w_nh3/mu_in, 1.0e-37_dp)
    q_h2s = max(y(2) * mol_w_h2s/mu_in, 1.0e-37_dp)
    q_nh4sh = max(y(3) * mol_w_nh4sh/mu_in, 1.0e-37_dp)

    if (idid /= 1) then
      print*, 'error in dopri5 NH4SH: ', idid
    end if

  end subroutine mini_cloud_sat_rel_nh4sh

  !! Calculate tracer fluxes
  subroutine dqdt(n,x,y,f,rpar,ipar)
    implicit none

    integer, intent(in) :: n
    integer, intent(in) :: ipar

    real(dp), intent(in) :: x
    real(dp), dimension(n), intent(inout) :: y
    real(dp), dimension(3), intent(in) :: rpar

    real(dp), dimension(n), intent(out) :: f

    real(dp) :: q_v, q_c, q_s, tau_cond, v2c

    !! y(1) = q_v
    !! y(2) = q_c
    !! rpar(1) = q_s
    !! rpar(2) = tau_cond
    !! rpar(3) = v2c

    q_v = max(y(1),1e-37_dp)
    q_c = max(y(2),1e-37_dp)
    q_s = rpar(1)
    tau_cond = rpar(2)
    v2c = rpar(3)

    if (q_v < q_s) then
      !! Vapour is undersaturated - adjust vapour by evaporating from q_c
      f(1) = min(q_s - q_v, v2c*q_c)/tau_cond
    else if (q_v > q_s) then
      !! Vapour is supersaturated - adjust vapour by condensing from q_v
      f(1) = -(q_v - q_s)/tau_cond
    else
      !! Do nothing as q_v = q_s
      f(1) = 0.0_dp
    end if

    !! RHS of condensate is negative vapour RHS per condensed mass
    f(2) = -f(1)/v2c

  end subroutine dqdt

  !! Calculate tracer fluxes for condensates which can share vapours
  subroutine dqdt_mult(n,x,y,f,rpar,ipar)
    implicit none

    integer, intent(in) :: n
    integer, intent(in) :: ipar

    real(dp), intent(in) :: x
    real(dp), dimension(n), intent(inout) :: y
    real(dp), dimension(1), intent(in) :: rpar

    real(dp), dimension(n), intent(out) :: f

    integer :: i, j, k, nv
    real(dp) :: tau_cond, dq, w_sum
    real(dp), dimension(nvap) :: q_v
    real(dp), dimension(ncond) :: q_c, sat, w_S
    real(dp), dimension(nv_max) :: q_lim

    !! y(1:nvap) = q_v
    !! y(nvap+1:n) = q_c
    !! rpar(1) = tau_cond

    q_v(:) = max(y(1:nvap),1e-37_dp)
    q_c(:) = max(y(nvap+1:n),1e-37_dp)
    tau_cond = rpar(1)

    !! Find supersaturation ratio
    do j = 1, ncond
      sat(j) = q_v(cs(j)%iv(1))/cs(j)%q_s
      !! Reduction if the other vapours are depleted
      do k = 2, cs(j)%n_v
        sat(j) = sat(j) * (q_v(cs(j)%iv(k))/cs(j)%q_v0(k))**(real(cs(j)%nu(k),dp)/real(cs(j)%nu(1),dp))
      end do
    end do
    w_S(:) = 1.0_dp - 1.0_dp/max(sat(:), 1.0_dp)

    f(:) = 0.0_dp
    do j = 1, ncond

      nv = cs(j)%n_v

      !! Condensate that each vapour can form
      do k = 1, nv
        q_lim(k) = q_v(cs(j)%iv(k))/cs(j)%v2c(k)
        !! Growing condensates share each vapour, weighted by 1 - 1/S
        if (sat(j) > 1.0_dp) then
          w_sum = 0.0_dp
          do i = 1, ncond
            if (any(cs(i)%iv(1:cs(i)%n_v) == cs(j)%iv(k))) w_sum = w_sum + w_S(i)
          end do
          q_lim(k) = max(q_lim(k)*w_S(j)/w_sum, 1.0e-300_dp)
        end if
      end do

      !! The scarcest vapour limits the change, evaporation is limited by the condensate
      k = minloc(q_lim(1:nv), dim=1)
      dq = q_lim(k) * (1.0_dp - surf_ratio(nv, cs(j)%nu(1:nv), q_lim(1:nv), k, sat(j)))
      dq = max(dq, -q_c(j))/tau_cond

      f(nvap+j) = dq
      do k = 1, nv
        f(cs(j)%iv(k)) = f(cs(j)%iv(k)) - cs(j)%v2c(k)*dq
      end do

    end do

  end subroutine dqdt_mult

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

  !! Vapours needed by each condensate, the first is the key vapour
  subroutine vapour_sp(sp, n_v, vap, nu, mol_w_v)
    implicit none

    character(len=20), intent(in) :: sp

    integer, intent(out) :: n_v
    character(len=20), dimension(nv_max), intent(out) :: vap
    integer, dimension(nv_max), intent(out) :: nu
    real(dp), dimension(nv_max), intent(out) :: mol_w_v

    n_v = 1
    vap(:) = ''
    nu(:) = 1
    mol_w_v(:) = 0.0_dp

    select case(trim(sp))
    case('C')
      ! Key reaction: C -> C[s]
      vap(1) = 'C'
      mol_w_v(1) = 12.0107_dp
    case('TiC')
      ! Key reaction: 2 Ti + C2H2 -> 2 TiC[s] + H2
      vap(1) = 'Ti'
      mol_w_v(1) = 47.8670_dp
    case('SiC')
      ! Key reaction: Si2C -> SiC[s] + Si
      vap(1) = 'Si2C'
      mol_w_v(1) = 68.1817_dp
    case('CaTiO3')
      ! Key reaction: Ca + TiO + 2 H2O -> CaTiO3[s] + 2 H2
      ! All Ti gas as TiO2
      n_v = 2
      vap(1:2) = (/'TiO2', 'Ca  '/)
      nu(1:2) = (/1, 1/)
      mol_w_v(1:2) = (/79.866_dp, 40.0780_dp/)
    case('Al2O3')
      ! Key reaction: 2 Al + 3 H2O -> Al2O3[s] + 3 H2
      vap(1) = 'Al'
      nu(1) = 2
      mol_w_v(1) = 26.98153860_dp
    case('TiO2')
      ! Key reaction: TiO2 -> TiO2[s]
      vap(1) = 'TiO2'
      mol_w_v(1) = 79.866_dp
    case('VO')
      ! Key reaction: VO -> VO[s]
      vap(1) = 'VO'
      mol_w_v(1) = 66.94090_dp
    case('Fe')
      ! Key reaction: Fe -> Fe[s]
      vap(1) = 'Fe'
      mol_w_v(1) = 55.845_dp
    case('FeO')
      ! Key reaction: Fe + H2O -> FeO[s] + H2
      vap(1) = 'Fe'
      mol_w_v(1) = 55.845_dp
    case('Fe2O3')
      ! Key reaction: 2 Fe + 3 H2O -> Fe2O3[s] + 3 H2
      vap(1) = 'Fe'
      nu(1) = 2
      mol_w_v(1) = 55.845_dp
    case('FeS')
      ! Key reaction: Fe + H2S -> FeS[s] + H2
      n_v = 2
      vap(1:2) = (/'Fe ', 'H2S'/)
      nu(1:2) = (/1, 1/)
      mol_w_v(1:2) = (/55.845_dp, 34.08_dp/)
    case('Mg2SiO4')
      ! Key reaction: 2 Mg + SiO + 3 H2O -> Mg2SiO4[s] + 3 H2
      n_v = 2
      vap(1:2) = (/'Mg ', 'SiO'/)
      nu(1:2) = (/2, 1/)
      mol_w_v(1:2) = (/24.305_dp, 44.085_dp/)
    case('MgSiO3','MgSiO3_amorph')
      ! Key reaction: Mg + SiO + 2 H2O -> MgSiO3[s] + H2
      n_v = 2
      vap(1:2) = (/'Mg ', 'SiO'/)
      nu(1:2) = (/1, 1/)
      mol_w_v(1:2) = (/24.305_dp, 44.085_dp/)
    case('MgO')
      ! Key reaction: Mg + H2O -> MgO[s] + H2
      vap(1) = 'Mg'
      mol_w_v(1) = 24.305_dp
    case('MgS')
      ! Key reaction: Mg + H2S -> MgS[s] + H2
      vap(1) = 'Mg'
      mol_w_v(1) = 24.305_dp
    case('SiO2')
      ! Key reaction: SiO + H2O -> SiO2[s] + H2
      vap(1) = 'SiO'
      mol_w_v(1) = 44.085_dp
    case('SiO')
      ! Key reaction: SiO -> SiO[s]
      vap(1) = 'SiO'
      mol_w_v(1) = 44.085_dp
    case('SiS')
      ! Key reaction: SiS -> SiS[s]
      vap(1) = 'SiS'
      mol_w_v(1) = 60.1505_dp
    case('Cr')
      ! Key reaction: Cr -> Cr[s]
      vap(1) = 'Cr'
      mol_w_v(1) = 51.996_dp
    case('MnS')
      ! Key reaction: Mn + H2S -> MnS[s] + H2
      vap(1) = 'Mn'
      mol_w_v(1) = 54.938045_dp
    case('Na2S')
      ! Key reaction: 2 Na + H2S -> Na2S[s] + H2
      vap(1) = 'Na'
      nu(1) = 2
      mol_w_v(1) = 22.98976928_dp
    case('ZnS')
      ! Key reaction: Zn + H2S -> ZnS[s] + H2
      vap(1) = 'Zn'
      mol_w_v(1) = 65.38_dp
    case('KCl')
      ! Key reaction: KCl -> KCl[s]
      vap(1) = 'KCl'
      mol_w_v(1) = 74.551_dp
    case('NaCl')
      ! Key reaction: NaCl -> NaCl[s]
      vap(1) = 'NaCl'
      mol_w_v(1) = 58.443_dp
    case('NH4Cl')
      ! Key reaction: NH3 + HCl -> NH4Cl[s]
      n_v = 2
      vap(1:2) = (/'HCl', 'NH3'/)
      nu(1:2) = (/1, 1/)
      mol_w_v(1:2) = (/36.4609_dp, 17.031_dp/)
    case('H2O')
      ! Key reaction: H2O -> H2O[l/s]
      vap(1) = 'H2O'
      mol_w_v(1) = 18.015_dp
    case('NH3')
      ! Key reaction: NH3 -> NH3[s]
      vap(1) = 'NH3'
      mol_w_v(1) = 17.031_dp
    case('CH4')
      ! Key reaction: CH4 -> CH4[s]
      vap(1) = 'CH4'
      mol_w_v(1) = 16.043_dp
    case('CO')
      ! Key reaction: CO -> CO[s]
      vap(1) = 'CO'
      mol_w_v(1) = 28.0101_dp
    case('CO2')
      ! Key reaction: CO2 -> CO2[s]
      vap(1) = 'CO2'
      mol_w_v(1) = 44.0095_dp
    case('H2SO4')
      ! Key reaction: SO3 + H2O -> H2SO4[l]
      vap(1) = 'SO3'
      mol_w_v(1) = 80.0632_dp
    case('NH4SH')
      ! Key reaction: NH3 + H2S -> NH4SH[s]
      vap(1) = 'H2S'
      mol_w_v(1) = 34.08_dp
    case('H2S')
      ! Key reaction: H2S -> H2S[s]
      vap(1) = 'H2S'
      mol_w_v(1) = 34.08_dp
    case('O2')
      ! Key reaction: O2 -> (beta)O2[s]
      vap(1) = 'O2'
      mol_w_v(1) = 31.9988_dp
    case default
      print*, 'mini_cloud_sat_rel: no vapours given for ', trim(sp)
      error stop 'mini_cloud_sat_rel: no vapours given for this species'
    end select

  end subroutine vapour_sp

  !! Calculate NH4SH saturation-adjustment tracer fluxes in VMR units.
  subroutine dqdt_nh4sh(n,x,y,f,rpar,ipar)
    implicit none

    integer, intent(in) :: n
    integer, intent(in) :: ipar

    real(dp), intent(in) :: x
    real(dp), dimension(n), intent(inout) :: y
    real(dp), dimension(2), intent(in) :: rpar

    real(dp), dimension(n), intent(out) :: f

    real(dp) :: vmr_nh3, vmr_h2s, vmr_nh4sh
    real(dp) :: product_eq, tau_cond, discrim, dx_eq

    !! y(1) = NH3 VMR
    !! y(2) = H2S VMR
    !! y(3) = NH4SH solid molar mixing ratio
    !! rpar(1) = Kp/P_bar^2
    !! rpar(2) = tau_cond

    vmr_nh3 = max(y(1), 1.0e-37_dp)
    vmr_h2s = max(y(2), 1.0e-37_dp)
    vmr_nh4sh = max(y(3), 0.0_dp)
    product_eq = rpar(1)
    tau_cond = rpar(2)

    !! Signed equilibrium reaction extent. Positive condenses, negative evaporates.
    discrim = (vmr_nh3 - vmr_h2s)**2 + 4.0_dp*product_eq
    dx_eq = 0.5_dp * (vmr_nh3 + vmr_h2s - sqrt(discrim))
    dx_eq = min(dx_eq, vmr_nh3, vmr_h2s)
    dx_eq = max(dx_eq, -vmr_nh4sh)

    f(1) = -dx_eq/tau_cond
    f(2) = -dx_eq/tau_cond
    f(3) =  dx_eq/tau_cond

  end subroutine dqdt_nh4sh

  !! Vapour pressure for each species
  function p_vap_sp(sp, T, p, met) result(p_vap)
    implicit none

    character(len=20), intent(in) :: sp
    real(dp), intent(in) :: T
    real(dp), intent(in) :: p, met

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
      print*, 'NH4SH saturation is governed by the joint NH3/H2S equilibrium,'
      print*, 'not a single vapour pressure. Use mini_cloud_sat_rel_nh4sh instead.'
      stop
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

  !! Latent heat for each species, derived analytically from
  !! L = (R/mol_w) * T**2 * d(ln p_vap)/dT applied to the corresponding
  !! p_vap_sp fit above (ported from src_mini_cloud_3_gamma_mix).
  function latent_heat_sp(sp, T, mol_w, met, p) result(L_heat)
    implicit none

    character(len=*), intent(in) :: sp
    real(dp), intent(in) :: T, mol_w
    real(dp), intent(in), optional :: met, p

    real(dp) :: L_heat, f_Ti, f_Al, f_V, f_VO2, met_l, p_l

    !! Metallicity, solar if not given
    met_l = 0.0_dp
    if (present(met)) met_l = met

    !! Pressure [dyne cm-2], 1 bar if not given
    p_l = 1e6_dp
    if (present(p)) p_l = p

    !! Total Ti gas / TiO2 gas - 1
    f_Ti = 10.0_dp**(4.87_dp - 6392.0_dp/T - met_l)

    !! AlOH / Al atoms at saturation
    f_Al = 10.0_dp**(-7.49_dp + 14088.0_dp/T + 0.5_dp*log10(p_l/1e6_dp) + met_l)

    !! V / VO and VO2 / VO gas
    f_V = 10.0_dp**(3.62_dp - 7354.0_dp/T - met_l)
    f_VO2 = 10.0_dp**(-3.68_dp + 5396.0_dp/T + met_l)

    !! Return latent heat in erg g-1.
    select case(trim(sp))
    case('C')
      ! Gail & Sedlmayr shifted inverse-temperature carbon fit.
      L_heat = R/mol_w * 8.65139e4_dp * (T/(T + 4.80395e-1_dp))**2
    case('TiC')
      ! Kimura et al. base-10 inverse-temperature TiC fit.
      L_heat = R/mol_w * 33600.0_dp * log(10.0_dp)
    case('SiC')
      ! JANAF/NIST polynomial SiC fit in ln(p_vap).
      L_heat = R/mol_w * (9.51431385e4_dp + 1.09809718e-3_dp*T**2 &
        & - 2.0_dp*5.63629542e-7_dp*T**3 + 3.0_dp*6.97886017e-11_dp*T**4)
    case('CaTiO3')
      ! FastChem base-10 Ti over CaTiO3 fit with pressure and metallicity terms.
      L_heat = R/mol_w * (64690.0_dp + 6392.0_dp*f_Ti/(1.0_dp + f_Ti)) * log(10.0_dp)
    case('TiO2')
      ! GGChem/NIST polynomial TiO2 fit in ln(p_vap), with the FastChem Ti gas / TiO2 gas ratio.
      L_heat = R/mol_w * (7.70443e4_dp - 2.59140e-3_dp*T**2 &
        & + 2.0_dp*6.02422e-7_dp*T**3 - 3.0_dp*6.86899e-11_dp*T**4 &
        & + 6392.0_dp*f_Ti/(1.0_dp + f_Ti) * log(10.0_dp))
    case('VO')
      ! NIST polynomial VO fit in ln(p_vap), with the FastChem V gas / VO gas ratio.
      L_heat = R/mol_w * (6.74603e4_dp - 2.78551e-3_dp*T**2 &
        & + 2.0_dp*5.72078e-7_dp*T**3 - 3.0_dp*7.41840e-11_dp*T**4 &
        & + (7354.0_dp*f_V - 5396.0_dp*f_VO2)/(1.0_dp + f_V + f_VO2) * log(10.0_dp))
    case('Al2O3')
      ! FastChem base-10 Al over Al2O3 fit with pressure and metallicity terms.
      L_heat = R/mol_w * (40520.0_dp + 26432.0_dp*f_Al)/(1.0_dp + f_Al) * log(10.0_dp)
    case('Fe')
      ! FastChem base-10 Fe fit.
      L_heat = R/mol_w * (21855.0_dp - 5.15e-4_dp*T**2) * log(10.0_dp)
    case('FeS')
      ! FastChem base-10 Fe over FeS fit with metallicity term.
      L_heat = R/mol_w * (25514.0_dp - 9.43e-4_dp*T**2) * log(10.0_dp)
    case('FeO')
      ! FastChem base-10 Fe over FeO fit with metallicity term.
      L_heat = R/mol_w * (23027.0_dp - 6.05e-4_dp*T**2) * log(10.0_dp)
    case('Mg2SiO4')
      ! FastChem base-10 Mg over Mg2SiO4 fit with pressure and metallicity terms.
      L_heat = R/mol_w * (41429.0_dp - 2.50e-4_dp*T**2) * log(10.0_dp)
    case('MgSiO3','MgSiO3_amorph')
      ! FastChem base-10 Mg over MgSiO3 fit with pressure and metallicity terms.
      L_heat = R/mol_w * (57930.0_dp - 1.26e-3_dp*T**2) * log(10.0_dp)
    case('MgO')
      ! FastChem base-10 Mg over MgO fit with metallicity term.
      L_heat = R/mol_w * 25389.0_dp * log(10.0_dp)
    case('SiO2','SiO2_amorph')
      ! FastChem base-10 SiO over SiO2 fit with metallicity term.
      L_heat = R/mol_w * 27795.0_dp * log(10.0_dp)
    case('SiO')
      ! Gail et al. inverse-temperature SiO fit.
      L_heat = R/mol_w * 49520.0_dp
    case('Cr')
      ! GGChem/NIST polynomial Cr fit in ln(p_vap).
      L_heat = R/mol_w * (4.78455e4_dp - 5.28710e-4_dp*T**2 &
        & - 2.0_dp*6.17347e-8_dp*T**3 + 3.0_dp*2.88469e-12_dp*T**4)
    case('MgS')
      ! FastChem base-10 Mg over MgS fit with metallicity term.
      L_heat = R/mol_w * 23741.0_dp * log(10.0_dp)
    case('MnS')
      ! FastChem base-10 Mn over MnS fit with metallicity term.
      L_heat = R/mol_w * 23625.0_dp * log(10.0_dp)
    case('Na2S')
      ! Morley base-10 inverse-temperature Na2S fit with metallicity term.
      L_heat = R/mol_w * 13889.0_dp * log(10.0_dp)
    case('ZnS')
      ! Barin/FastChem base-10 Zn over ZnS fit with metallicity term.
      L_heat = R/mol_w * 15803.0_dp * log(10.0_dp)
    case('KCl')
      ! GGChem/NIST polynomial KCl fit in ln(p_vap).
      L_heat = R/mol_w * (2.69250e4_dp - 2.04903e-3_dp*T**2 &
        & - 2.0_dp*2.83957e-7_dp*T**3 + 3.0_dp*1.82974e-10_dp*T**4)
    case('NaCl')
      ! GGChem/NIST polynomial NaCl fit in ln(p_vap).
      L_heat = R/mol_w * (2.79146e4_dp - 3.11287e-3_dp*T**2 &
        & + 2.0_dp*5.30965e-7_dp*T**3 - 3.0_dp*2.59584e-12_dp*T**4)
    case('NH4Cl')
      ! JANAF/FastChem base-10 HCl over NH4Cl fit with pressure and metallicity terms.
      L_heat = R/mol_w * 9173.0_dp * log(10.0_dp)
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
      ! Fray & Schmitt polynomial NH3 fit, derived from d(ln p_vap)/dT.
      L_heat = R/mol_w * (3537.0_dp + 2.0_dp*3.310e4_dp/T &
        & - 3.0_dp*1.742e6_dp/T**2 + 4.0_dp*2.995e7_dp/T**3)
    case('CH4')
      ! Fray & Schmitt polynomial CH4 fit in inverse powers of T.
      L_heat = R/mol_w * (1.110e3_dp + 2.0_dp*4.341e3_dp/T &
        & - 3.0_dp*1.035e5_dp/T**2 + 4.0_dp*7.910e5_dp/T**3)
    case('NH4SH')
      ! Lewis (1969) equilibrium Kp = exp(34.137 - 10834/T).
      L_heat = R/mol_w * 10834.0_dp
    case('H2S')
      ! Fray & Schmitt inverse-temperature H2S fit.
      L_heat = R/mol_w * 2.707e3_dp
    case('S2')
      ! Zahnle piecewise inverse-temperature S2 fit.
      if (T < 413.0_dp) then
        L_heat = R/mol_w * 18500.0_dp
      else
        L_heat = R/mol_w * 14000.0_dp
      end if
    case('S8')
      ! Zahnle piecewise inverse-temperature S8 fit.
      if (T < 413.0_dp) then
        L_heat = R/mol_w * 11800.0_dp
      else
        L_heat = R/mol_w * 7510.0_dp
      end if
    case('CO')
      ! Fray & Schmitt piecewise CO fit in inverse powers of T.
      if (T < 61.55_dp) then
        L_heat = R/mol_w * (7.213e2_dp + 2.0_dp*1.074e4_dp/T &
          & - 3.0_dp*2.341e5_dp/T**2 + 4.0_dp*2.392e6_dp/T**3 &
          & - 5.0_dp*9.478e6_dp/T**4)
      else
        L_heat = R/mol_w * (7.482e2_dp + 2.0_dp*5.843e3_dp/T &
          & - 3.0_dp*3.939e4_dp/T**2)
      end if
    case('CO2')
      ! Fray & Schmitt piecewise CO2 fit in inverse powers of T.
      if (T < 194.7_dp) then
        L_heat = R/mol_w * (2.571e3_dp + 2.0_dp*7.781e4_dp/T &
          & - 3.0_dp*4.325e6_dp/T**2 + 4.0_dp*1.207e8_dp/T**3 &
          & - 5.0_dp*1.350e9_dp/T**4)
      else
        L_heat = R/mol_w * (4.154e3_dp - 2.0_dp*1.041e5_dp/T)
      end if
    case('H2SO4')
      ! GGChem/NIST polynomial H2SO4 fit in ln(p_vap).
      L_heat = R/mol_w * (1.01294e4_dp - 8.34848e-3_dp*T**2)
    case('O2')
      ! Blakley beta-O2 polynomial fit in ln(p_vap).
      L_heat = R/mol_w * (1166.2_dp - 0.75587_dp*T + 0.14188_dp*T**2 &
        & - 2.0_dp*1.8665e-3_dp*T**3 + 3.0_dp*7.582e-6_dp*T**4)
    case default
      print*, 'Latent heat: species not found: ', trim(sp)
      print*, 'STOP'
      stop
    end select

  end function latent_heat_sp

  !! Dummy subroutine required for dopri5
  subroutine solout(nr,xold,x,y,n,con,icomp,nd,rpar,ipar,irtrn)
    implicit none
    integer, intent(in) :: nr, n, nd, irtrn, ipar(*)
    real(dp), intent(in) ::  Y(*),CON(*),ICOMP(*),RPAR(*), xold, x
  end subroutine solout

end module mini_cloud_sat_rel_mod
