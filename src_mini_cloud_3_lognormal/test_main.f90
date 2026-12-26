program test_mini_cloud_3
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  use mini_cloud_3_lognormal_mod, only : mini_cloud_3_lognormal, rho_d, mol_w_sp, reproject_q2, q2_floor
  use mini_cloud_vf_mod, only : mini_cloud_vf
  use mini_cloud_opac_mie_mod, only : opac_mie, dist_lognormal
  use vert_diff_exp_mod, only : vert_diff_exp
  use vert_diff_exp_mod, only : vert_diff_exp
  use vert_adv_exp_mod, only : vert_adv_exp
  use vert_adv_csl_mass_mod, only : vert_adv_csl_mass
  use vert_diff_imp_mod, only : vert_diff_imp
  use cli_progress
  implicit none

  integer, parameter :: dp = REAL64
  integer, parameter :: ADVECT_EXPLICIT = 1, ADVECT_CSL_MASS = 2
  !! Settling scheme, ADVECT_CSL_MASS or ADVECT_EXPLICIT
  integer, parameter :: advection_scheme = ADVECT_CSL_MASS

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp ! erg K^-1 - Boltzmann's constant
  real(dp), parameter :: amu = 1.66053906892e-24_dp ! g - Atomic mass unit
  real(dp), parameter :: R = 8.31446261815324e7_dp
  real(dp), parameter :: r_seed = 1e-7_dp
  real(dp), parameter :: V_seed = 4.0_dp/3.0_dp * pi * r_seed**3

  integer :: example, n_it
  real(dp) :: t_step, time

  integer :: nlay, nlev, i, n, u
  character(len=20) :: sp
  character(len=20), allocatable, dimension(:) :: sp_bg
  real(dp), allocatable, dimension(:) :: Tl, pl, mu, Kzz, pe, nd_atm, rho
  real(dp), allocatable, dimension(:) :: q_0, q_1, q_2, q_v, r_c, m_c, q0, r_c_old, del
  real(dp), allocatable, dimension(:,:) :: VMR, q, vf_q
  real(dp) :: grav

  integer :: n_wl
  real(dp), allocatable, dimension(:) :: wl_e, wl
  real(dp), allocatable, dimension(:,:) :: k_ext, ssa, g

  integer :: nlines, io, idx, idx1
  real(dp) :: p_bot, p_top
  real(dp), allocatable, dimension(:) :: T_f, p_f
  real(dp) :: m_seed

  !! Size distribution for the opacity, single = use the effective radius only
  integer, parameter :: opac_dist = dist_lognormal
  logical, parameter :: opac_single = .False.

  !! Gas mass per H atom at Solar [amu] (Amarsi & Grevesse 2026)
  real(dp), parameter :: W_H = 1.371_dp

  logical :: end

  call progress_begin()

  !! time step
  t_step = 100.0_dp

  !! Number of iterations
  n_it = 100000

  !! Start time
  time = 6840.0_dp

  !! example select
  example = 2

  select case (example)

    case(1)

      !! In this example, we timestep a call to mini-cloud while slowly increasing the temperature
      nlay = 1

      n_wl = 11
      allocate(wl_e(n_wl+1), wl(n_wl), k_ext(nlay,n_wl), ssa(nlay,n_wl), g(nlay,n_wl))

      !! Wavelengths to calculate opacity
      wl_e = (/0.260_dp, 0.420_dp, 0.610_dp, 0.850_dp, 1.320_dp, 2.020_dp,2.500_dp,3.500_dp,4.400_dp,8.70_dp,20.00_dp,324.68_dp /)
      wl(:) = (wl_e(2:n_wl+1) +  wl_e(1:n_wl))/ 2.0_dp

      !! Allocate all variables, set constant values
      allocate(Tl(nlay), pl(nlay), mu(nlay), nd_atm(nlay), rho(nlay))

      !! Pressure in pa
      pl(1) = 1e5_dp

      !! Assume constant H2, He and H background VMR @ approx solar
      allocate(VMR(nlay,3),sp_bg(3))
      sp_bg = (/'H2','He','H '/)
      VMR(1,1) = 0.85_dp
      VMR(1,2) = 0.15_dp
      VMR(1,3) = 1e-6_dp

      !! Assume constant background gas mean molecular weight [g mol-1] @ approx solar
      mu(1) = 2.33_dp

      !! Assume constant gravity [m s-2]
      grav = 10.0_dp

      !! Assumed condensate species
      sp = 'KCl'
      rho_d = 1.99_dp
      mol_w_sp = 74.551_dp

      allocate(q_v(nlay), q_0(nlay), q_1(nlay), q_2(nlay))
      allocate(r_c(nlay), m_c(nlay), vf_q(nlay,3))

      !! Initial conditions
      q_v(1) = 1.17e-7_dp  ! ~K abundance ratio at Solar (per H atom)
      q_0(1) = 1.0e-37_dp    ! ~Zero clouds at start
      q_1(1) = 1.0e-37_dp
      q_2(1) = 1.0e-37_dp

      !! Change vapur VMR to mass density ratio
      q_v(1) = q_v(1) * mol_w_sp/W_H

      m_seed = V_seed * rho_d

      do n = 1, n_it

        !! Start sinusoid temperature variation [K]
        Tl(1) = 1600.0_dp + 1000.0_dp * sin(2.0_dp * 3.14_dp * 0.01_dp *  time)

        !! Number density [cm-3] of layer
        nd_atm(1) = (pl(1)*10.0_dp)/(kb*Tl(1))

        !! Mass density of layer
        rho(1) = (pl(1)*10.0_dp*mu(1)*amu)/(kb * Tl(1)) ! Mass density [g cm-3]

        !! Call mini-cloud and perform integrations for a single layer
        call mini_cloud_3_lognormal(1, Tl(1), pl(1), grav, mu(1), VMR(1,:), t_step, sp, sp_bg, q_v(1), q_0(1), q_1(1), q_2(1))

        !! Calculate settling velocity for this layer
        call mini_cloud_vf(Tl(1), pl(1), grav, mu(1), VMR(1,:), rho_d, sp_bg, q_0(1), q_1(1), q_2(1), vf_q(1,:))

        !! Calculate the opacity at the weavelength grid
        call opac_mie(1, sp, Tl(1), mu(1), pl(1), q_0(1), q_1(1), rho_d, n_wl, wl(:), k_ext(1,:), ssa(1,:), g(1,:), &
          & opac_dist, q_2(1), opac_single)

        !! increment time
        time = time + t_step

        !! Print to screen current progress
        print*, n, time, pl(1) * 1e-5_dp, 'bar ', Tl(1), 'K ', mu(1), 'g mol-1 ',  trim(sp)

        !! Mean mass of particle [g]
        m_c(1) = (q_1(1)*rho(1))/(q_0(1)*nd_atm(1))

        !! Mass weighted mean radius of particle [um]
        r_c(1) = ((3.0_dp*m_c(1))/(4.0_dp*pi*rho_d))**(1.0_dp/3.0_dp) * 1e4_dp

        print*, 'q', n, q_v(1), q_0(1), q_1(1), q_2(1), vf_q(1,:)
        print*, 'r', n, m_c(1), r_c(1), rho_d
        print*, 'o', n, k_ext(1,1), ssa(1,1), g(1,1), k_ext(1,n_wl), ssa(1,n_wl), g(1,n_wl)

        !! mini-cloud test output
        call output(n, time, nlay)

      end do

    case(2)

      !! In this example we perform a 1D test of mini_cloud with diffusion and settling included

      nlay = 192
      nlev = nlay + 1

      n_wl = 11
      allocate(wl_e(n_wl+1), wl(n_wl), k_ext(nlay,n_wl), ssa(nlay,n_wl), g(nlay,n_wl))

      !! Wavelengths to calculate opacity
      wl_e = (/0.260_dp, 0.420_dp, 0.610_dp, 0.850_dp, 1.320_dp, 2.020_dp,2.500_dp,3.500_dp,4.400_dp,8.70_dp,20.00_dp,324.68_dp /)
      wl(:) = (wl_e(2:n_wl+1) +  wl_e(1:n_wl))/ 2.0_dp

      !! Allocate all variables, set constant values
      allocate(Tl(nlay), pl(nlay), pe(nlev), mu(nlay), Kzz(nlay), nd_atm(nlay), rho(nlay))

      !! Find pressure level grid - logspaced between p_top and p_bot
      p_top = 3e-3_dp * 1e5_dp
      p_bot = 300.0_dp * 1e5_dp

      p_top = log10(p_top)
      p_bot = log10(p_bot)
      do i = 1, nlev
        pe(i) = 10.0_dp**((p_bot-p_top) * real(i-1,dp) / real(nlev-1,dp) + p_top)
      end do
      do i = 1, nlay
      pl(i) = (pe(i+1) - pe(i)) / log(pe(i+1)/pe(i))
      end do
      p_top = 10.0_dp**p_top
      p_bot = 10.0_dp**p_bot

      !! Read T-p file and interpolate T
      open(newunit=u,file='Y_400K_paper/Gao_2018_400_425.txt',action='read')
      ! Read header
      read(u,*) ; read(u,*)
    ! Find number of lines in file
      nlines = 0
      do
        read(u,*,iostat=io)
        if (io /= 0) then
            exit
        end if
        nlines = nlines + 1
      end do
      ! Allocate values for T-p profile
      allocate(T_f(nlines),p_f(nlines))
      ! Rewind file
      rewind(u)
      ! Read header again
      read(u,*); read(u,*)
      do i = 1, nlines
        read(u,*) T_f(i), p_f(i)
      end do
      p_f(:) = p_f(:)*1e5_dp ! Convert to pa
      close(u)
      ! Interpolate to pressure grid
      do i = 1, nlay
        call locate(p_f(:), nlines, pl(i), idx)
        if (idx < 1) then
          Tl(i) = T_f(1)
        else if (idx >= nlines) then
          Tl(i) = T_f(nlines)
        else
          idx1 = idx + 1
          call linear_interp(pl(i), p_f(idx), p_f(idx1), T_f(idx), T_f(idx1), Tl(i))
        end if
      end do

      close(u)

      !! Assume constant Kzz [cm2 s-1]
      Kzz(:) = 1e8_dp

      !! Print T-p-Kzz profile
      print*, 'i, pl [bar], T[k], Kzz [cm2 s-1]'
      do i = 1, nlay
        print*, i, pl(i)/1e5_dp, Tl(i), Kzz(i)
      end do

      !! Assume constant background gas mean molecular weight [g mol-1] @ approx solar
      mu(:) = 2.33_dp

      !! Assume constant gravity [m s-2]
      grav = (10.0_dp**(4.25_dp))/100.0_dp

      !! Number density [cm-3] of layer
      nd_atm(:) = (pl(:)*10.0_dp)/(kb*Tl(:))

      !! Mass density of layer
      rho(:) = (pl(:)*10.0_dp*mu(:)*amu)/(kb * Tl(:)) ! Mass density [g cm-3]

      !! Assume constant H2, He and H background VMR @ approx solar
      allocate(VMR(nlay,2),sp_bg(2))
      sp_bg = (/'H2','He'/)
      VMR(:,1) = 0.85_dp
      VMR(:,2) = 0.15_dp

      !! Assumed condensate species
      sp = 'KCl'
      rho_d = 1.99_dp
      mol_w_sp = 74.5513_dp

      allocate(q_v(nlay), q_0(nlay), q_1(nlay), q_2(nlay), q0(4), q(nlay,4))
      allocate(r_c(nlay), m_c(nlay), vf_q(nlay,3), r_c_old(nlay), del(nlay))

      q_v(:) = 1e-37_dp
      q_0(:) = 1e-37_dp
      q_1(:) = 1e-37_dp
      q_2(:) = 1e-37_dp

      q0(1) = 1.17e-7_dp * mol_w_sp/W_H
      q0(2) = 1e-37_dp
      q0(3) = 1e-37_dp
      q0(4) = q2_floor   ! q_2 lower boundary

      m_seed = V_seed * rho_d

      !! Lower boundary of the zeroth moment as N/rho
      q0(2) = q0(2)*nd_atm(nlay)/rho(nlay)

      time = 0.0_dp
      n = 0

      r_c_old(:) = r_seed * 1e4_dp

      do n = 1, n_it

        !$omp parallel do default(shared), private(i), schedule(dynamic)
        do i = 1, nlay
          !! Calculate settling velocity for this layer
          call mini_cloud_vf(Tl(i), pl(i), grav, mu(i), VMR(i,:), rho_d, sp_bg, q_0(i), q_1(i), q_2(i), vf_q(i,:))
        end do
        !$omp end parallel do

        q(:,1) = q_v(:)
        q(:,2) = q_0(:)*nd_atm(:)/rho(:)   ! N/rho, conserved in transport when mu varies
        q(:,3) = q_1(:)
        q(:,4) = q_2(:)

        if (advection_scheme == ADVECT_CSL_MASS) then
          call vert_adv_csl_mass(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf_q(:,:), 3, q(:,2:4))
        else
          call vert_adv_exp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf_q(:,:), 3, q(:,2:4))
        end if

        call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz, 4, q(:,:), q0(:))

        q_v(:) = q(:,1)
        q_0(:) = max(q(:,2)*rho(:)/nd_atm(:),1e-37_dp)
        q_1(:) = q(:,3)
        q_2(:) = q(:,4)
        !! Keep q_2 within the sigma_m bounds after transport
        do i = 1, nlay
          call reproject_q2(q_0(i), q_1(i), q_2(i), nd_atm(i), rho(i))
        end do

        !$omp parallel do default(shared), private(i), schedule(dynamic)
        do i = 1, nlay
          !! Call mini-cloud and perform integrations for a single layer
          call mini_cloud_3_lognormal(i, Tl(i), pl(i), grav, mu(i), VMR(i,:), t_step, sp, sp_bg, q_v(i), q_0(i), q_1(i), q_2(i))
        end do
        !$omp end parallel do

        q(:,1) = q_v(:)
        q(:,2) = q_0(:)*nd_atm(:)/rho(:)   ! N/rho, conserved in transport when mu varies
        q(:,3) = q_1(:)
        q(:,4) = q_2(:)

        call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz, 4, q(:,:), q0(:))

        q_v(:) = q(:,1)
        q_0(:) = max(q(:,2)*rho(:)/nd_atm(:),1e-37_dp)
        q_1(:) = q(:,3)
        q_2(:) = q(:,4)
        !! Keep q_2 within the sigma_m bounds after transport
        do i = 1, nlay
          call reproject_q2(q_0(i), q_1(i), q_2(i), nd_atm(i), rho(i))
        end do

        !$omp parallel do default(shared), private(i), schedule(dynamic)
        do i = 1, nlay
          !! Re-calculate settling velocity for this layer
          call mini_cloud_vf(Tl(i), pl(i), grav, mu(i), VMR(i,:), rho_d, sp_bg, q_0(i), q_1(i), q_2(i), vf_q(i,:))
        end do
        !$omp end parallel do

        q(:,1) = q_v(:)
        q(:,2) = q_0(:)*nd_atm(:)/rho(:)   ! N/rho, conserved in transport when mu varies
        q(:,3) = q_1(:)
        q(:,4) = q_2(:)

        if (advection_scheme == ADVECT_CSL_MASS) then
          call vert_adv_csl_mass(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf_q(:,:), 3, q(:,2:4))
        else
          call vert_adv_exp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf_q(:,:), 3, q(:,2:4))
        end if

        q_v(:) = q(:,1)
        q_0(:) = q(:,2)*rho(:)/nd_atm(:)
        q_1(:) = q(:,3)
        q_2(:) = q(:,4)
        !! Keep q_2 within the sigma_m bounds after transport
        do i = 1, nlay
          call reproject_q2(q_0(i), q_1(i), q_2(i), nd_atm(i), rho(i))
        end do

        !! Mean mass of particle [g]
        m_c(:) = max((q_1(:)*rho)/max(q_0(:)*nd_atm,1.0e-300_dp),m_seed)

        !! Mass weighted mean radius of particle [um]
        r_c(:) = max(((3.0_dp*m_c(:))/(4.0_dp*pi*rho_d))**(1.0_dp/3.0_dp),r_seed) * 1e4_dp

        end = .True.

        do i = 1, nlay
          del(i) = abs(r_c_old(i) - r_c(i))/r_c_old(i)
          if ((del(i) > 1e-4_dp) .or.  (del(i)/t_step > 1e-4_dp)) then
            end = .False.
            exit
          end if
        end do
        r_c_old(:) = r_c(:)

        !! increment time
        time = time + t_step

        !print*, n, time, maxval(del(:)/t_step)

        if ((end .eqv. .True.) .and. (n > int(1e7_dp))) then
          print*, 'exit: ', n, n_it, end
          print*, del(:)
          print*, del(:)/t_step
          exit
        end if

        if (mod(n,1) == 0) then
          call progress_update(n, n_it, time, maxval(del(:)/t_step), width=100)
        end if

      end do

      print*, del(:)
      print*, del(:)/t_step

      do i = 1, nlay
        print*, i, pl(i)/1e5_dp, Tl(i), Kzz(i), q_v(i), q_0(i), q_1(i), q_2(i), r_c(i), vf_q(i,:), q_0(i)*nd_atm(i)
      end do

      !! Find the opacity of the final state
      do i = 1, nlay
        call opac_mie(1, sp, Tl(i), mu(i), pl(i), q_0(i), q_1(i), rho_d, n_wl, wl, k_ext(i,:), ssa(i,:), g(i,:), &
          & opac_dist, q_2(i), opac_single)
      end do

      !! mini-cloud test output
      call output(n, time, nlay)

    case default
      print*, 'Invalid test case example: ', example
      stop
    end select

  call progress_end()

contains

  subroutine output(t, time, nlay)
    implicit none
    integer, intent(in) :: t, nlay
    double precision, intent(in) :: time
    integer, save :: u1, u2
    logical, save :: first_call = .True.

    if (first_call .eqv. .True.) then
      open(newunit=u1,file='results_3_lognormal/tracers.txt',action='readwrite')
      open(newunit=u2,file='results_3_lognormal/opac.txt',action='readwrite')
      write(u2,*) wl(:)
      first_call = .False.
    end if

    do i = 1, nlay
      write(u1,*) t, time, Tl(i), pl(i), grav, mu(i), VMR(i,:), q_v(i), q_0(i), q_1(i), q_2(i), vf_q(i,:)
      write(u2,*) t, time, k_ext(i,:), ssa(i,:), g(i,:)
    end do

  end subroutine output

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

  subroutine linear_interp(xval, x1, x2, y1, y2, yval)
    implicit none

    real(kind=dp), intent(in) :: xval, y1, y2, x1, x2
    real(kind=dp), intent(out) :: yval
    real(kind=dp) :: norm

    if (x1 >= x2) then
      print*, 'Error in linear_interp: x1 >= x2 - STOPPING', x1, x2
      stop
    end if

    norm = 1.0_dp / (x2 - x1)

    yval = (y1 * (x2 - xval) + y2 * (xval - x1)) * norm

  end subroutine linear_interp

end program test_mini_cloud_3
