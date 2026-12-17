program test_mini_cloud_sat_rel
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  use mini_cloud_sat_rel_mod, only : mini_cloud_sat_rel, mini_cloud_sat_rel_mult
  use mini_cloud_vf_sat_rel_mod, only : mini_cloud_vf_sat_rel
  use mini_cloud_opac_mie_sat_rel_mod, only : init_opac_mie_sat_rel, opac_mie_sat_rel
  use vert_diff_imp_mod, only : vert_diff_imp
  use vert_adv_imp_mod, only : vert_adv_imp
  use vert_adv_csl_mass_mod, only : vert_adv_csl_mass
  ! use vert_adv_exp_mod, only : vert_adv_exp  ! explicit advection scheme, kept in-repo as an alternative
  use cli_progress
  implicit none

  integer, parameter :: dp = REAL64
  integer, parameter :: ADVECT_IMPLICIT = 1, ADVECT_CSL_MASS = 2
  ! Select ADVECT_IMPLICIT here to retain the previous transport scheme.
  integer, parameter :: advection_scheme = ADVECT_CSL_MASS

  real(dp), parameter :: kb = 1.380649e-16_dp ! erg K^-1 - Boltzmann's constant
  real(dp), parameter :: amu = 1.66053906892e-24_dp ! g - Atomic mass unit

  integer :: example, n_it
  real(dp) :: t_step, time

  integer :: nlay, nlev, i, j, n, u, nsp
  !! Vapours: number, index of the key vapour, name and undepleted mass mixing ratio
  integer :: nvap
  integer, allocatable, dimension(:) :: iv
  character(len=20), allocatable, dimension(:) :: sp_v
  real(dp), allocatable, dimension(:) :: q_v0
  character(len=20), allocatable, dimension(:) :: sp
  character(len=20), allocatable, dimension(:) :: sp_bg
  real(dp), allocatable, dimension(:) :: Tl, pl, mu, pe, nd_atm, rho, Kzz
  real(dp), allocatable, dimension(:) :: q0, del
  real(dp), allocatable, dimension(:,:) :: VMR, q, vf, q_1, q_v, q_1_old
  real(dp) :: grav

  integer :: n_wl
  real(dp), allocatable, dimension(:) :: wl_e, wl
  real(dp), allocatable, dimension(:,:) :: k_ext, ssa, g

  integer :: nlines, io, idx, idx1
  real(dp) :: p_bot, p_top
  real(dp), allocatable, dimension(:) :: T_f, p_f

  real(dp) :: tau_cond, sigma, met
  real(dp), allocatable, dimension(:) :: mol_w_sp, mol_w_v, r_c, rho_d

  integer :: dist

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
  example = 3

  !! Selection of size distribution 1 = lognormal, 2 = gamma
  dist = 1

  select case (example)

    case(1)

    case(2)

      !! In this example we perform a 1D test of mini_cloud with diffusion and settling included

      nlay = 192
      nlev = nlay + 1
      nsp = 1
      nvap = nsp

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
      allocate(sp(nsp), rho_d(nsp), mol_w_sp(nsp), mol_w_v(nsp), r_c(nsp))
      sp(1) = 'KCl'
      rho_d(1) = 1.99_dp
      mol_w_sp(1) = 74.5513_dp
      mol_w_v(1) = 74.5513_dp

      !! Metalicity (log10) of the atmosphere
      met = 0.0_dp

      ! Characteristic particle size (cm)
      r_c(1) = 10.0_dp * 1e-4_dp

      ! geometric standard deviation
      sigma = 2.0_dp

      ! condensation timescale
      tau_cond = 10.0_dp

      !! Each condensate has its own key vapour
      allocate(iv(nsp))
      iv(:) = (/(j, j = 1, nsp)/)

      allocate(q_v(nlay,nvap), q_1(nlay,nsp), q0(nvap+nsp), q(nlay,nvap+nsp))
      allocate(vf(nlay,nsp), q_1_old(nlay,nsp), del(nlay))

      q_v(:,:) = 1e-37_dp
      q_1(:,:) = 1e-37_dp

      q0(:) = 1e-37_dp
      q0(1) = 1.17e-7_dp * mol_w_v(1)/W_H

      call init_opac_mie_sat_rel(nsp, sp, n_wl, wl, r_c, sigma, dist)

      time = 0.0_dp
      n = 0
      q_1_old(:,:) = 1e-37_dp

      do n = 1, n_it

        !$omp parallel do default(shared), private(i), schedule(dynamic)
        do i = 1, nlay
          !! Calculate settling velocity for this layer
          call mini_cloud_vf_sat_rel(Tl(i), pl(i), grav, mu(i), VMR(i,:), rho_d(1), sp_bg, r_c(1), sigma, vf(i,1), dist)
        end do
        !$omp end parallel do

        q(:,1:nvap) = q_v(:,:)
        q(:,nvap+1:nvap+nsp) = q_1(:,:)

        if (advection_scheme == ADVECT_CSL_MASS) then
          call vert_adv_csl_mass(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        else
          call vert_adv_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        end if

        call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz(:), nvap+nsp, q(:,:), q0(:))

        q_v(:,:) = q(:,1:nvap)
        q_1(:,:) = q(:,nvap+1:nvap+nsp)

        !$omp parallel do default(shared), private(i,j), schedule(dynamic)
        do i = 1, nlay
          !! Call mini-cloud and perform integrations for a single layer
          do j = 1, nsp
            call mini_cloud_sat_rel(i, t_step, mol_w_sp(j), mol_w_v(j), sp(j), rho_d(j), Tl(i), pl(i), rho(i), &
              & met, tau_cond, q_v(i,j), q_1(i,j))
          end do
        end do
        !$omp end parallel do

        q(:,1:nvap) = q_v(:,:)
        q(:,nvap+1:nvap+nsp) = q_1(:,:)

        call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz(:), nvap+nsp, q(:,:), q0(:))

        q_v(:,:) = q(:,1:nvap)
        q_1(:,:) = q(:,nvap+1:nvap+nsp)

        !$omp parallel do default(shared), private(i), schedule(dynamic)
        do i = 1, nlay
          !! Calculate settling velocity for this layer
          call mini_cloud_vf_sat_rel(Tl(i), pl(i), grav, mu(i), VMR(i,:), rho_d(1), sp_bg, r_c(1), sigma, vf(i,1), dist)
        end do
        !$omp end parallel do

        q(:,1:nvap) = q_v(:,:)
        q(:,nvap+1:nvap+nsp) = q_1(:,:)

        if (advection_scheme == ADVECT_CSL_MASS) then
          call vert_adv_csl_mass(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        else
          call vert_adv_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        end if

        q_v(:,:) = max(q(:,1:nvap), 1e-37_dp)
        q_1(:,:) = max(q(:,nvap+1:nvap+nsp), 1e-37_dp)

        !$omp parallel do default(shared), private(i), schedule(dynamic)
        do i = 1, nlay
          !! Calculate the opacity at the wavelength grid
          call opac_mie_sat_rel(1, sp(1:1), Tl(i), mu(i), pl(i), q_1(i,1), r_c(1), rho_d(1), sigma, n_wl, wl, &
            & k_ext(i,:), ssa(i,:), g(i,:), dist)
        end do
        !$omp end parallel do

        end = .True.

        do i = 1, nlay
          del(i) = maxval(abs(q_1_old(i,:) - q_1(i,:))/max(q_1_old(i,:), 1e-300_dp))
          if ((del(i) > 1e-4_dp) .or.  (del(i)/t_step > 1e-4_dp)) then
            end = .False.
            exit
          end if
        end do
        q_1_old(:,:) = q_1(:,:)

        !! increment time
        time = time + t_step

        call progress_update(n, n_it, time, maxval(del(:)/t_step), width=100)

        if ((end .eqv. .True.) .and. (n > int(1e5_dp))) then
          print*, 'exit: ', n, n_it, end
          exit
        end if

      end do

      print*, del(:)
      print*, del(:)/t_step

      do i = 1, nlay
        print*, i, pl(i)/1e5_dp, Tl(i), Kzz(i), q_v(i,:), q_1(i,:), r_c(:), vf(i,:)
      end do

      !! mini-cloud test output
      call output(n, time, nlay)

    case(3,4)

      !! L-T transition dwarf setup from the gamma-mix case.

      !! Example 4 adds CaTiO3 and MgSiO3, with shared Ti and Mg vapour, and follows SiO and Ca
      nsp = 4
      nvap = 4
      if (example == 4) then
        nsp = 6
        nvap = 6
      end if
      nlay = 192
      nlev = nlay + 1

      n_wl = 11
      allocate(wl_e(n_wl+1), wl(n_wl), k_ext(nlay,n_wl), ssa(nlay,n_wl), g(nlay,n_wl))

      wl_e = (/0.260_dp, 0.420_dp, 0.610_dp, 0.850_dp, 1.320_dp, 2.020_dp,2.500_dp,3.500_dp,4.400_dp,8.70_dp,20.00_dp,324.68_dp /)
      wl(:) = (wl_e(2:n_wl+1) +  wl_e(1:n_wl))/ 2.0_dp

      allocate(Tl(nlay), pl(nlay), pe(nlev), mu(nlay), Kzz(nlay), nd_atm(nlay), rho(nlay))

      p_top = 1e-4_dp * 1e5_dp
      p_bot = 1000.0_dp * 1e5_dp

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

      mu(:) = 2.33_dp
      met = 0.0_dp
      grav = (10.0_dp**(4.5_dp))/100.0_dp

      do i = 1, nlay
        Tl(i) = 3.0_dp/4.0_dp * 1300.0_dp**4 * &
          & (2.0_dp/3.0_dp + (1.0e-2_dp * (pl(i) * 10.0_dp))/(grav*100.0_dp))
        Tl(i) = Tl(i)**(1.0_dp/4.0_dp)
      end do

      Kzz(:) = 1e8_dp

      print*, 'i, pl [bar], T[k], Kzz [cm2 s-1]'
      do i = 1, nlay
        print*, i, pl(i)/1e5_dp, Tl(i), Kzz(i)
      end do

      nd_atm(:) = (pl(:)*10.0_dp)/(kb*Tl(:))
      rho(:) = (pl(:)*10.0_dp*mu(:)*amu)/(kb * Tl(:))

      allocate(VMR(nlay,2),sp_bg(2))
      sp_bg = (/'H2','He'/)
      VMR(:,1) = 0.85_dp
      VMR(:,2) = 0.15_dp

      allocate(sp(nsp), rho_d(nsp), mol_w_sp(nsp), mol_w_v(nvap), iv(nsp), r_c(nsp))
      sp(1:4) = (/'TiO2   ', 'Al2O3  ', 'Fe     ', 'Mg2SiO4'/)
      rho_d(1:4) = (/4.23_dp, 3.986_dp, 7.874_dp, 3.21_dp/)
      mol_w_sp(1:4) = (/79.8658_dp, 101.961_dp, 55.8450_dp, 140.693_dp/)
      mol_w_v(1:4) = (/79.8658_dp, 26.98153860_dp, 55.8450_dp, 24.305_dp/)   ! key vapour: TiO2, Al, Fe, Mg
      if (example == 4) then
        sp(5:6) = (/'CaTiO3', 'MgSiO3'/)
        rho_d(5:6) = (/3.98_dp, 3.19_dp/)
        mol_w_sp(5:6) = (/135.943_dp, 100.389_dp/)
      end if

      !! Vapours in q_v, and the key vapour of each condensate
      iv(1:4) = (/1, 2, 3, 4/)
      if (example == 4) then
        iv(5:6) = (/1, 4/)
        allocate(sp_v(nvap), q_v0(nvap))
        sp_v = (/'TiO2', 'Al  ', 'Fe  ', 'Mg  ', 'SiO ', 'Ca  '/)
        mol_w_v(5:6) = (/44.085_dp, 40.078_dp/)
      end if

      ! Characteristic particle size (cm)
      r_c(:) = 1.0_dp * 1e-4_dp

      ! geometric standard deviation
      sigma = 2.0_dp

      ! condensation timescale
      tau_cond = 10.0_dp

      allocate(q_v(nlay,nvap), q_1(nlay,nsp), q0(nvap+nsp), q(nlay,nvap+nsp))
      allocate(vf(nlay,nsp), q_1_old(nlay,nsp), del(nlay))

      q_v(:,:) = 1e-37_dp
      q_1(:,:) = 1e-37_dp

      q0(:) = 1e-37_dp
      q0(1) = 9.33e-8_dp * mol_w_v(1)/W_H
      q0(2) = 2.69e-6_dp * mol_w_v(2)/W_H
      q0(3) = 2.88e-5_dp * mol_w_v(3)/W_H
      q0(4) = 3.63e-5_dp * mol_w_v(4)/W_H
      if (example == 4) then
        q0(5) = 3.55e-5_dp * mol_w_v(5)/W_H
        q0(6) = 2.00e-6_dp * mol_w_v(6)/W_H
        q_v0(:) = q0(1:nvap)
      end if

      call init_opac_mie_sat_rel(nsp, sp, n_wl, wl, r_c, sigma, dist)

      time = 0.0_dp
      n = 0
      q_1_old(:,:) = 1e-37_dp

      do n = 1, n_it

        !$omp parallel do default(shared), private(i,j), schedule(dynamic)
        do i = 1, nlay
          do j = 1, nsp
            call mini_cloud_vf_sat_rel(Tl(i), pl(i), grav, mu(i), VMR(i,:), rho_d(j), sp_bg, r_c(j), sigma, vf(i,j), dist)
          end do
        end do
        !$omp end parallel do

        q(:,1:nvap) = q_v(:,:)
        q(:,nvap+1:nvap+nsp) = q_1(:,:)

        if (advection_scheme == ADVECT_CSL_MASS) then
          call vert_adv_csl_mass(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        else
          call vert_adv_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        end if
        call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz(:), nvap+nsp, q(:,:), q0(:))

        q_v(:,:) = q(:,1:nvap)
        q_1(:,:) = q(:,nvap+1:nvap+nsp)

        !$omp parallel do default(shared), private(i,j), schedule(dynamic)
        do i = 1, nlay
          if (example == 4) then
            call mini_cloud_sat_rel_mult(i, t_step, nsp, mol_w_sp(:), sp(:), sp_v(:), q_v0(:), Tl(i), pl(i), rho(i), &
              & met, tau_cond, q_v(i,:), q_1(i,:))
          else
            do j = 1, nsp
              call mini_cloud_sat_rel(i, t_step, mol_w_sp(j), mol_w_v(j), sp(j), rho_d(j), Tl(i), pl(i), rho(i), &
                & met, tau_cond, q_v(i,j), q_1(i,j))
            end do
          end if
        end do
        !$omp end parallel do

        q(:,1:nvap) = q_v(:,:)
        q(:,nvap+1:nvap+nsp) = q_1(:,:)

        call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz(:), nvap+nsp, q(:,:), q0(:))

        q_v(:,:) = q(:,1:nvap)
        q_1(:,:) = q(:,nvap+1:nvap+nsp)

        !$omp parallel do default(shared), private(i,j), schedule(dynamic)
        do i = 1, nlay
          do j = 1, nsp
            call mini_cloud_vf_sat_rel(Tl(i), pl(i), grav, mu(i), VMR(i,:), rho_d(j), sp_bg, r_c(j), sigma, vf(i,j), dist)
          end do
        end do
        !$omp end parallel do

        q(:,1:nvap) = q_v(:,:)
        q(:,nvap+1:nvap+nsp) = q_1(:,:)

        if (advection_scheme == ADVECT_CSL_MASS) then
          call vert_adv_csl_mass(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        else
          call vert_adv_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, &
                            vf(:,:), nsp, q(:,nvap+1:nvap+nsp))
        end if

        q_v(:,:) = max(q(:,1:nvap), 1e-37_dp)
        q_1(:,:) = max(q(:,nvap+1:nvap+nsp), 1e-37_dp)

        !$omp parallel do default(shared), private(i), schedule(dynamic)
        do i = 1, nlay
          !! opac_mie_sat_rel combines all nsp condensate species internally.
          call opac_mie_sat_rel(nsp, sp, Tl(i), mu(i), pl(i), q_1(i,:), r_c, rho_d, sigma, n_wl, wl, &
            & k_ext(i,:), ssa(i,:), g(i,:), dist)
        end do
        !$omp end parallel do

        end = .True.
        do i = 1, nlay
          del(i) = maxval(abs(q_1_old(i,:) - q_1(i,:))/max(q_1_old(i,:), 1e-300_dp))
          if ((del(i) > 1e-4_dp) .or.  (del(i)/t_step > 1e-4_dp)) then
            end = .False.
            exit
          end if
        end do
        q_1_old(:,:) = q_1(:,:)

        time = time + t_step

        call progress_update(n, n_it, time, maxval(del(:)/t_step), width=100)

        if ((end .eqv. .True.) .and. (n > int(1e5_dp))) then
          print*, 'exit: ', n, n_it, end
          exit
        end if

      end do

      print*, del(:)
      print*, del(:)/t_step

      do i = 1, nlay
        print*, i, pl(i)/1e5_dp, Tl(i), Kzz(i), q_v(i,:), q_1(i,:), r_c(:), vf(i,:)
      end do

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
      open(newunit=u1,file='results_sat_rel/tracers.txt',action='readwrite')
      write(u1,*) nsp
      write(u1,*) sp(:)
      write(u1,*) rho_d(:)
      write(u1,*) mol_w_v(:)
      write(u1,*) r_c(:)
      write(u1,*) sigma, dist
      open(newunit=u2,file='results_sat_rel/opac.txt',action='readwrite')
      write(u2,*) wl(:)
      first_call = .False.
    end if

    do i = 1, nlay
      write(u1,*) t, time, Tl(i), pl(i), grav, mu(i), VMR(i,:), q_v(i,iv(:)), q_1(i,:), vf(i,:)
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

end program test_mini_cloud_sat_rel
