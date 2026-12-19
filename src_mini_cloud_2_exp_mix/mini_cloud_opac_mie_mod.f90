module mini_cloud_opac_mie_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use lxmie_mod, only : lxmie
  implicit none

  integer, parameter :: dp = REAL64

  real(dp), parameter :: pi = 4.0_dp*atan(1.0_dp) ! value of pi
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp ! g mol-1 (note, has to be cgs g mol-1 !!!)

  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3

  type nk_table

    character(len=20) :: name
    character(len=100) :: fname

    real(dp), allocatable, dimension(:) :: n, k

  end type nk_table

  character(len=*), parameter :: p_2_nk = 'nk_tables/'

  type(nk_table), allocatable, dimension(:)  :: nk
  !$omp threadprivate (nk)

  logical :: first_call = .True.
  !$omp threadprivate (first_call)

  !! Maximum size parameter for LX-MIE
  real(dp), parameter :: x_mie_max = 1000.0_dp

  !! Size distribution options
  integer, parameter, public :: dist_mono = 1, dist_exp = 2, dist_gamma = 3, dist_lognormal = 4

  !! Number of sizes and log weight cut-off for the size distributions
  integer, parameter :: n_size = 61
  real(dp), parameter :: c_cut = 12.5_dp

  !! Limits of the gamma and lognormal widths
  real(dp), parameter :: nu_min = 0.01_dp, nu_max = 100.0_dp
  real(dp), parameter :: lnsig2_min = log(1.01_dp)**2, lnsig2_max = log(27.0_dp)**2

  public :: opac_mie
  private :: locate, linear_log_interp, m2e, e2m, &
    & read_nk_tables, read_and_interp_nk_table, &
    & size_dist, size_grid, mie_size

contains

  subroutine opac_mie(n_dust, sp, T_in, mu_in, P_in, q_0, q_1, rho_d, n_wl, wl, k_ext, alb, gg, &
    & idist_in, q_2, single_in)
    implicit none

    integer, intent(in) :: n_dust, n_wl
    character(len=20), dimension(n_dust), intent(in) :: sp
    real(dp), intent(in) :: T_in, mu_in, P_in
    real(dp), intent(in) :: q_0
    real(dp), dimension(n_wl), intent(in) :: wl
    real(dp), dimension(n_dust), intent(in) :: q_1, rho_d

    real(dp), dimension(n_wl), intent(out) :: k_ext, alb, gg

    !! Size distribution (monodisperse if not present), single_in = use the effective radius only
    integer, intent(in), optional :: idist_in
    real(dp), intent(in), optional :: q_2
    logical, intent(in), optional :: single_in

    integer :: l, n, i, idist, n_r
    logical :: single
    real(dp) :: NZ_M2, k_i, sum_ext, sum_sca, sum_g
    real(dp), dimension(n_size) :: r_i, w_i
    real(dp) :: rho, nd_atm, r_c, m_c, N_c, rho_c_t, rho_d_m, m_seed, V_tot
    real(dp) :: x, q_ext, q_sca, g
    real(dp), dimension(n_dust) :: V_mix, rho_c
    complex(dp) :: e_eff, e_eff0
    complex(dp) :: N_eff
    complex(dp), dimension(n_dust) :: N_inc, e_inc

    !! Read nk-table for each species
    if (first_call .eqv. .True.) then
      call read_nk_tables(n_dust, sp, n_wl, wl)
      first_call = .False.
    end if

    !! Number density of the atmosphere
    nd_atm = (P_in * 10.0_dp)/(kb * T_in)

    !! If little number density of dust, set cloud opacity to zero
    if (q_0*nd_atm < 1e-10_dp) then
      k_ext(:) = 0.0_dp
      alb(:) = 0.0_dp
      gg(:) = 0.0_dp
      return
    end if

    rho = (P_in * 10.0_dp * mu_in * amu)/(kb * T_in)

    !! Seed particle mass (use first rho_d)
    m_seed = V_seed * rho_d(1)

    !! Number density of clouds
    N_c = q_0 * nd_atm

    !! Mass density of cloud species
    rho_c(:) = q_1(:) * rho

    !! Total condensed mass density
    rho_c_t = sum(rho_c(:))

    !! Mean particle mass
    m_c = max(rho_c_t/N_c,m_seed)

    !! Bulk material volume mixing ratio
    V_tot = sum(rho_c(:)/rho_d(:)) ! Total condensed volume
    V_mix(:) = (rho_c(:)/rho_d(:))/V_tot ! Condensed volume mixing ratio

    !! Mean bulk density
    rho_d_m = rho_c_t/V_tot

    !! Mass weighted mean particle size
    r_c = max(((3.0_dp*m_c)/(4.0_dp*pi*rho_d_m))**(1.0_dp/3.0_dp), r_seed)

    !! Sizes for the chosen distribution
    idist = dist_mono
    if (present(idist_in)) idist = idist_in
    single = .False.
    if (present(single_in)) single = single_in

    if (idist == dist_mono) then
      n_r = 1
      r_i(1) = r_c
      w_i(1) = 1.0_dp
    else
      NZ_M2 = 1.0_dp
      if (idist == dist_gamma .or. idist == dist_lognormal) then
        if (.not. present(q_2)) error stop 'opac_mie: q_2 is needed for this size distribution'
        NZ_M2 = (q_2*rho/N_c)/m_c**2
      end if
      n_r = n_size
      call size_dist(idist, m_c, m_seed, NZ_M2, rho_d_m, r_i, w_i)

      !! Effective radius, <r^3>/<r^2>
      if (single .eqv. .True.) then
        n_r = 1
        r_i(1) = 1.0_dp/sum(w_i(:)/r_i(:))
        w_i(1) = 1.0_dp
      end if
    end if

    do l = 1, n_wl

      !! Refractive index - use effective medium theory (EMT) for mixtures
      !! Use Landau-Lifshitz-Looyenga (LLL) method
      e_eff0 = cmplx(0.0_dp,0.0_dp,dp)
      do n = 1, n_dust
        N_inc(n) = cmplx(nk(n)%n(l),nk(n)%k(l),dp)
        e_inc(n) = m2e(N_inc(n))
        e_eff0 = e_eff0 + V_mix(n)*e_inc(n)**(1.0_dp/3.0_dp)
      end do
      e_eff = e_eff0**3
      N_eff = e2m(e_eff)

      !! Integrate over the particle sizes
      sum_ext = 0.0_dp
      sum_sca = 0.0_dp
      sum_g = 0.0_dp
      do i = 1, n_r
        x = (2.0_dp * pi * r_i(i)) / (wl(l) * 1e-4_dp)
        call mie_size(x, N_eff, q_ext, q_sca, g)

        k_i = w_i(i) * 3.0_dp/(4.0_dp*rho_d_m*r_i(i))
        sum_ext = sum_ext + k_i*q_ext
        sum_sca = sum_sca + k_i*q_sca
        sum_g = sum_g + k_i*q_sca*g
      end do

      !! Calculate the opacity, albedo and mean cosine angle (asymmetry factor)
      k_ext(l) = (sum_ext * m_c * N_c)/rho
      alb(l) = min(sum_sca/sum_ext, 1.0_dp - 1.0e-6_dp)
      gg(l) = max(sum_g/max(sum_sca, 1.0e-300_dp), 0.0_dp)

      if (.not. ieee_is_finite(k_ext(l))) k_ext(l) = 0.0_dp
      if (.not. ieee_is_finite(alb(l))) alb(l) = 0.0_dp
      if (.not. ieee_is_finite(gg(l))) gg(l) = 0.0_dp

    end do

  end subroutine opac_mie

  !! Sizes and mass weights of the size distribution
  subroutine size_dist(idist, m_c, m_seed, NZ_M2, rho_d, r, w)
    implicit none

    integer, intent(in) :: idist
    real(dp), intent(in) :: m_c, m_seed, NZ_M2, rho_d
    real(dp), dimension(n_size), intent(out) :: r, w

    integer :: i
    real(dp) :: nu, lam, a, lnsig, lnsig2, lnm_med, y_lo, y_hi
    real(dp), dimension(n_size) :: y

    !! Range covers the cross section and Rayleigh scattering weights
    select case(idist)
    case(dist_exp, dist_gamma)

      nu = 1.0_dp
      if (idist == dist_gamma) nu = min(max(1.0_dp/max(NZ_M2 - 1.0_dp, 1.0e-10_dp), nu_min), nu_max)
      lam = m_c/nu

      a = nu + 2.0_dp/3.0_dp
      y_lo = log(a) - (sqrt(2.0_dp*c_cut/a) + c_cut/a)
      if (idist == dist_gamma) y_lo = max(y_lo, log(m_seed/lam))
      a = nu + 2.0_dp
      y_hi = log(a + c_cut + sqrt(2.0_dp*c_cut*a))

      call size_grid(y_lo, y_hi, y)
      w(:) = (nu + 1.0_dp)*y(:) - exp(y(:))
      y(:) = y(:) + log(lam)

    case(dist_lognormal)

      lnsig2 = min(max(log(max(NZ_M2, 1.0_dp)), lnsig2_min), lnsig2_max)
      lnsig = sqrt(lnsig2)
      lnm_med = log(m_c) - 0.5_dp*lnsig2

      y_lo = lnm_med + 2.0_dp/3.0_dp*lnsig2 - sqrt(2.0_dp*c_cut)*lnsig
      y_hi = lnm_med + 2.0_dp*lnsig2 + sqrt(2.0_dp*c_cut)*lnsig

      call size_grid(y_lo, y_hi, y)
      w(:) = y(:) - (y(:) - lnm_med)**2/(2.0_dp*lnsig2)

    case default
      print*, 'opac_mie: size distribution not valid: ', idist
      error stop 'opac_mie: size distribution not valid'
    end select

    !! Trapezoid rule, normalised to the condensed mass
    w(:) = exp(w(:) - maxval(w))
    w(1) = 0.5_dp*w(1)
    w(n_size) = 0.5_dp*w(n_size)
    w(:) = w(:)/sum(w)

    do i = 1, n_size
      r(i) = exp((y(i) + log(3.0_dp/(4.0_dp*pi*rho_d)))/3.0_dp)
    end do

  end subroutine size_dist

  !! Uniform grid between y_lo and y_hi
  pure subroutine size_grid(y_lo, y_hi, y)
    implicit none

    real(dp), intent(in) :: y_lo, y_hi
    real(dp), dimension(n_size), intent(out) :: y

    integer :: i

    do i = 1, n_size
      y(i) = y_lo + (y_hi - y_lo)*real(i-1,dp)/real(n_size-1,dp)
    end do

  end subroutine size_grid

  !! Extinction and scattering efficiency, asymmetry factor of one particle size
  subroutine mie_size(x, ri, q_ext, q_sca, g)
    implicit none

    real(dp), intent(in) :: x
    complex(dp), intent(in) :: ri
    real(dp), intent(out) :: q_ext, q_sca, g

    real(dp) :: q_abs

    if (x < 0.01_dp) then
      !! Use Rayleigh approximation
      call rayleigh(x, ri, q_abs, q_sca, q_ext, g)
    else
      !! Call LX-MIE with negative k value
      !! Size parameter is limited to x_mie_max
      call lxmie(cmplx(real(ri,dp),-aimag(ri),dp), min(x, x_mie_max), q_ext, q_sca, q_abs, g)
    end if

  end subroutine mie_size

  !! Rayleigh scattering regime x << 1, |mx| << 1
  !! i.e. small particles with minimal field changes
  subroutine rayleigh(x, ri, q_abs, q_sca, q_ext, g)
    implicit none

    real(dp), intent(in) :: x
    complex(dp), intent(in) :: ri

    real(dp), intent(out) :: q_abs, q_sca, q_ext, g

    complex(dp) :: alp

    alp = (ri**2 - 1.0_dp)/(ri**2 + 2.0_dp)

    !! Follow Bohren and Huffman (1983) approximations
    q_sca = 8.0_dp/3.0_dp * x**4 * abs(alp)**2
    q_abs = 4.0_dp * x * &
      & aimag(alp * (1.0_dp + x**2/15.0_dp*alp * ((ri**4+27.0_dp*ri**2+38.0_dp)/(2.0_dp*ri**2+3.0_dp))))

    q_ext = q_abs + q_sca

    g = 0.0_dp

  end subroutine rayleigh

  !! modified anomalous diffraction theory (MADT) valid for x >> 1, |m - 1| << 1
  subroutine read_nk_tables(n_dust, sp, n_wl, wl)
    implicit none

    integer, intent(in) :: n_dust, n_wl
    real(dp), dimension(n_wl), intent(in) :: wl
    character(len=20), dimension(n_dust), intent(in) :: sp

    integer :: n

    allocate(nk(n_dust))

    do n = 1, n_dust

      allocate(nk(n)%n(n_wl))
      allocate(nk(n)%k(n_wl))

      !! Crystalline tables by default, except MgSiO3 (glassy)
      select case(trim(sp(n)))
      case('C')
        nk(n)%name = sp(n)
        nk(n)%fname = 'C[s].dat'
      case('TiC')
        nk(n)%name = sp(n)
        nk(n)%fname = 'TiC[s].dat'
      case('SiC')
        nk(n)%name = sp(n)
        nk(n)%fname = 'SiC[s].dat'
      case('CaTiO3')
        nk(n)%name = sp(n)
        nk(n)%fname = 'CaTiO3[s].dat'
      case('TiO2')
        nk(n)%name = sp(n)
        nk(n)%fname = 'TiO2[s].dat'
      case('VO')
        nk(n)%name = sp(n)
        nk(n)%fname = 'VO[s].dat'
      case('Al2O3')
        nk(n)%name = sp(n)
        nk(n)%fname = 'Al2O3_cryst[s].dat'
      case('Fe')
        nk(n)%name = sp(n)
        nk(n)%fname = 'Fe[s].dat'
      case('FeO')
        nk(n)%name = sp(n)
        nk(n)%fname = 'FeO[s].dat'
      case('Fe2O3')
        nk(n)%name = sp(n)
        nk(n)%fname = 'Fe2O3[s].dat'
      case('FeS')
        nk(n)%name = sp(n)
        nk(n)%fname = 'FeS[s].dat'
      case('Mg2SiO4')
        nk(n)%name = sp(n)
        nk(n)%fname = 'Mg2SiO4[s].dat'
      case('MgSiO3')
        nk(n)%name = sp(n)
        nk(n)%fname = 'MgSiO3[s].dat'
      case('MgO')
        nk(n)%name = sp(n)
        nk(n)%fname = 'MgO[s].dat'
      case('SiO2')
        nk(n)%name = sp(n)
        nk(n)%fname = 'SiO2[s].dat'
      case('SiO')
        nk(n)%name = sp(n)
        nk(n)%fname = 'SiO[s].dat'
      case('Cr')
        nk(n)%name = sp(n)
        nk(n)%fname = 'Cr[s].dat'
      case('MnS')
        nk(n)%name = sp(n)
        nk(n)%fname = 'MnS[s].dat'
      case('Na2S')
        nk(n)%name = sp(n)
        nk(n)%fname = 'Na2S[s].dat'
      case('ZnS')
        nk(n)%name = sp(n)
        nk(n)%fname = 'ZnS[s].dat'
      case('KCl')
        nk(n)%name = sp(n)
        nk(n)%fname = 'KCl[s].dat'
      case('NaCl')
        nk(n)%name = sp(n)
        nk(n)%fname = 'NaCl[s].dat'
      case('S8')
        nk(n)%name = sp(n)
        nk(n)%fname = 'S8[s].dat'
      case('H2O')
        nk(n)%name = sp(n)
        nk(n)%fname = 'H2O[s].dat'
      case('NH3')
        nk(n)%name = sp(n)
        nk(n)%fname = 'NH3[s].dat'
      case('CH4')
        nk(n)%name = sp(n)
        nk(n)%fname = 'CH4[s].dat'
      case('NH4SH')
        nk(n)%name = sp(n)
        nk(n)%fname = 'NH4SH[s].dat'
      case('MgSiO3_amorph')
        nk(n)%name = sp(n)
        nk(n)%fname = 'MgSiO3_amorph[s].dat'
      case('SiO2_amorph')
        nk(n)%name = sp(n)
        nk(n)%fname = 'SiO2_amorph[s].dat'
      case default
        print*, 'read_nk_tables: no nk table for species ', trim(sp(n))
        error stop 'read_nk_tables: species has no nk table case'
      end select

      call read_and_interp_nk_table(n, n_wl, wl)

    end do

  end subroutine read_nk_tables

  subroutine read_and_interp_nk_table(nn, n_wl, wl_in)
    implicit none

    integer, intent(in) :: nn, n_wl
    real(dp), dimension(n_wl), intent(in) :: wl_in

    integer :: u, l, nlines
    logical :: con_flag
    real(dp), allocatable, dimension(:) :: wl, n, k

    integer :: iwl1, iwl2
    real(dp) :: wl1, wl2, n1, n2, k1, k2

    open(newunit=u,file=trim(p_2_nk)//trim(nk(nn)%fname),action='read')
    print*, 'reading nk table @: ', trim(p_2_nk)//trim(nk(nn)%fname)

    ! Read number of lines and conducting flag
    read(u,*) nlines, con_flag

    allocate(wl(nlines),n(nlines),k(nlines))

    ! Read 4 blank lines
    read(u,*) ; read(u,*); read(u,*) ; read(u,*)

    do l = 1, nlines
      read(u,*) wl(l), n(l), k(l)
      n(l) = max(n(l),1e-30_dp)
      k(l) = max(k(l),1e-30_dp)
      !print*, l, wl(l), n(l), k(l)
    end do

    close(u)

    !! Perform 1D log-linear interpolation to get n,k at specific wavelengths
    do l = 1, n_wl

      ! Find wavelength array triplet and check bounds
      call locate(wl(:), nlines, wl_in(l), iwl1)

      iwl2 = iwl1 + 1

      if (iwl1 <= 0) then
        ! Use lowest wavelength n,k values in table
        nk(nn)%n(l) = n(1)
        nk(nn)%k(l) = k(1)
        cycle
      else if (iwl2 > nlines) then
        ! Use greatest wavelength n,k values in table
        nk(nn)%n(l) = n(nlines)
        nk(nn)%k(l) = k(nlines)
        cycle
      end if

      wl1 = wl(iwl1)
      wl2 = wl(iwl2)

      !! Interpolate n values
      n1 = n(iwl1)
      n2 = n(iwl2)
      call linear_log_interp(wl_in(l), wl1 , wl2, n1, n2, nk(nn)%n(l))

      !! Interpolate k values
      k1 = k(iwl1)
      k2 = k(iwl2)
      call linear_log_interp(wl_in(l), wl1 , wl2, k1, k2, nk(nn)%k(l))

    end do

    deallocate(wl, n, k)

  end subroutine read_and_interp_nk_table

  ! ------------- Functions for LLL theory ------------- !!
  complex(dp) function e2m(e)
    implicit none

    complex(dp), intent(in) :: e

    real(dp) :: ereal, eimag, n, k
    real(dp) :: sqrte2

    ereal = real(e,dp)
    eimag = aimag(e)
    sqrte2 = sqrt(ereal*ereal + eimag*eimag)
    n = sqrt(0.5_dp * ( ereal + sqrte2))
    k = sqrt(0.5_dp * (-ereal + sqrte2))
    e2m = cmplx(n,k,dp)

  end function e2m

  complex(dp) function m2e(m)
    implicit none

    complex(dp), intent(in) :: m

    real(dp) :: ereal, eimag, n, k

    n = real(m,dp)
    k = aimag(m)
    ereal = n*n - k*k
    eimag = 2.0_dp * n * k
    m2e = cmplx(ereal,eimag,dp)

  end function m2e

  ! Perform linear interpolation in log10 space
  subroutine linear_log_interp(xval, x1, x2, y1, y2, yval)
    implicit none

    real(dp), intent(in) :: xval, y1, y2, x1, x2

    real(dp), intent(out) :: yval

    real(dp) :: ly1, ly2
    real(dp) :: norm

    ly1 = log10(y1); ly2 = log10(y2)

    norm = 1.0_dp / log10(x2/x1)

    yval = 10.0_dp**((ly1 * log10(x2/xval) + ly2 * log10(xval/x1)) * norm)

  end subroutine linear_log_interp

  subroutine locate(arr, n, var, idx)
    implicit none

    integer, intent(in) :: n
    integer, intent(out) :: idx
    real(dp), dimension(n), intent(in) :: arr
    real(dp),intent(in) ::  var
    integer :: jl, jm, ju

    ! Search an array using bi-section (numerical methods)
    ! Then return array index that is lower than var in arr

    jl = 0
    ju = n+1
    do while (ju-jl > 1)
      jm = (ju+jl)/2
      if ((arr(n) > arr(1)).eqv.(var > arr(jm))) then
        jl=jm
      else
        ju=jm
      end if
    end do

    idx = jl

  end subroutine locate

end module mini_cloud_opac_mie_mod
