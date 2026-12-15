# mini_cloud

mini_cloud is a selection of time-dependent cloud microphysical models, primarily using the mass moment method, for cloud formation in exoplanet and brown dwarf atmospheres.

The code is under active development, expect frequent bug fixes, improvements and updates.

## Schemes

| Directory | Size distribution | Moments | Condensates | Status |
|---|---|---|---|---|
| `src_mini_cloud_2_mono_mix` | monodisperse | 2 | mixed grains | recommended, stable version used for coupling to dynamics |
| `src_mini_cloud_sat_rel` | prescribed (log-normal or gamma) | 1 | several, independent | simple and fast saturation relaxation |
| `src_mini_cloud_2_mono` | monodisperse | 2 | single species | research/development |
| `src_mini_cloud_2_exp` | exponential | 2 | single species | research/development |
| `src_mini_cloud_2_exp_mix` | exponential | 2 | mixed grains | research/development |
| `src_mini_cloud_3_gamma` | gamma | 3 | single species | research/development |
| `src_mini_cloud_3_gamma_mix` | gamma | 3 | mixed grains | research/development |
| `src_mini_cloud_3_lognormal` | log-normal | 3 | single species | research/development |
| `src_mini_cloud_3_lognormal_mix` | log-normal | 3 | mixed grains | research/development |
| `src_mini_cloud_ori` | | | | legacy original mini-cloud |

See [COMPARISON.md](COMPARISON.md) for the processes, assumptions and limits of each scheme, and how to choose one.

## Requirements

- gfortran with OpenMP, and make
- Python 3 with numpy, matplotlib, seaborn and scipy for the plotting scripts

## Running the test cases

Each source directory is self-contained, with its own makefile and test program (`test_main.f90`). From the repository root:

```
cd src_mini_cloud_2_mono_mix
make
cd ..
./mini_cloud_2_mono_mix
```

Run from the repository root, as the input data and output directories are relative to it. Set `OMP_NUM_THREADS` to choose the number of threads.

Output is written to the matching `results_*` directory. The results in the repository are from these test cases:

- single species schemes: KCl in a 400 K Y dwarf, log g = 4.25 (`tracers.txt`, `tracers_425.txt`) and log g = 3.25 (`tracers_325.txt`, run with a 1000 s time step)
- `_mix` schemes and sat_rel: TiO2, Al2O3, Fe and Mg2SiO4 in an L-T transition dwarf

The plotting scripts are the same in every results directory:

- `plot_results.py`: mixing ratios, number density, particle size, settling velocity, and where available composition and distribution width
- `plot_results_opac.py`: extinction opacity, single scattering albedo and asymmetry parameter
- `plot_paper.py`: particle size and number density in one figure
- `plot_dist.py`: size distribution in each layer (gamma and log-normal schemes)

## Coupling to a host model

The schemes work on one layer at a time. The host model transports the tracers and calls the microphysics for each layer and time step. For `src_mini_cloud_2_mono_mix`, with `nsp` species:

```fortran
use mini_cloud_2_mono_mix_mod, only : mini_cloud_2_mono_mix
use mini_cloud_vf_mod, only : mini_cloud_vf

! Settling velocity
call mini_cloud_vf(T, p, grav, mu, VMR, rho_d, sp_bg, nsp, q_0, q_1, vf)

! Microphysics over one time step
call mini_cloud_2_mono_mix(ilay, T, p, grav, mu, met, cp, VMR, t_step, sp, sp_bg, &
  & nsp, q_v, q_0, q_1, dTdt)
```

| Variable | Meaning | Units |
|---|---|---|
| `T`, `p`, `grav` | temperature, pressure, gravity | K, Pa, m s-2 |
| `mu`, `cp` | mean molecular weight, heat capacity of the gas | g mol-1, J kg-1 K-1 |
| `met` | metallicity [M/H] | log10 solar |
| `VMR(:)`, `sp_bg(:)` | volume mixing ratio and name of each background gas | |
| `t_step` | time step | s |
| `sp(nsp)`, `rho_d(nsp)` | name and bulk density of each condensate | -, g cm-3 |
| `q_v(nsp)` | vapour mass mixing ratio of the key species | g g-1 |
| `q_0` | particle number density / gas number density | |
| `q_1(nsp)` | condensed mass mixing ratio | g g-1 |
| `vf` | settling velocity, positive downward | cm s-1 |
| `dTdt` | latent heating rate, to be added by the host model | K s-1 |
| `ilay` | layer index, only used in messages | |

- All reals are double precision. `sp` and `sp_bg` are `character(len=20)`.
- Species 1 provides the nucleation seeds, so it must be one that can nucleate: TiO2, SiO, C, KCl or NaCl.
- `q_v` is the mass of the key vapour species (e.g. Al for Al2O3, Mg for Mg2SiO4), not of the condensate.
- Keep tracers positive after transport, the test cases use a minimum of 1e-30.
- The calls can be made inside an OpenMP loop over layers. Compile all files with the same OpenMP flag.
- The test cases split each step into half steps of settling and diffusion on either side of the microphysics, see example 3 in `test_main.f90`.
- The opacity module reads `nk_tables/` relative to the run directory.

The other schemes have similar calls:

- single species schemes: no `met`, `cp`, `nsp` and `dTdt`
- three-moment schemes: an extra tracer `q_2`, the second mass moment density / gas mass density
- exponential, gamma and log-normal schemes: a separate settling velocity for each moment

The saturation relaxation scheme is called for each species:

```fortran
call mini_cloud_sat_rel(ilay, t_step, mol_w_sp, mol_w_v, sp, rho_d, T, p, rho, met, tau_cond, q_v, q_c)
```

with `mol_w_sp` and `mol_w_v` the molecular weights of the condensate and of the key vapour species [g mol-1], `rho` the gas density [g cm-3], `tau_cond` the relaxation timescale [s] and `q_c` the condensed mass mixing ratio. `mol_w_v` is a new argument, so older host models need to add it.

## Citation

If you use mini_cloud, please cite the paper for the scheme used:

| Scheme | Paper |
|---|---|
| Original mini-cloud (`src_mini_cloud_ori`) | [Lee (2023)](https://doi.org/10.1093/mnras/stad2037), MNRAS, 524, 2918 |
| Two-moment monodisperse (`2_mono`, `2_mono_mix`) | [Lee & Ohno (2025a)](https://doi.org/10.1051/0004-6361/202452922), A&A, 695, A111 |
| Two-moment exponential (`2_exp`, `2_exp_mix`) | [Lee (2025)](https://doi.org/10.1051/0004-6361/202554511), A&A, 698, A220 |
| Three-moment gamma (`3_gamma`, `3_gamma_mix`) | [Lee & Ohno (2025b)](https://doi.org/10.1051/0004-6361/202556451), A&A, 704, A319 |

```bibtex
@article{Lee2023,
  author  = {{Lee}, Elspeth K. H.},
  title   = {{Modelling dynamically driven global cloud formation microphysics in the HAT-P-1b atmosphere}},
  journal = {Monthly Notices of the Royal Astronomical Society},
  year    = {2023},
  month   = jul,
  volume  = {524},
  number  = {2},
  pages   = {2918--2933},
  doi     = {10.1093/mnras/stad2037}
}

@article{LeeOhno2025a,
  author  = {{Lee}, Elspeth K. H. and {Ohno}, Kazumasa},
  title   = {{Three-dimensional dynamical evolution of cloud particle microphysics in sub-stellar atmospheres. I. Description and exploring Y-dwarf atmospheric variability}},
  journal = {Astronomy \& Astrophysics},
  year    = {2025},
  month   = mar,
  volume  = {695},
  pages   = {A111},
  doi     = {10.1051/0004-6361/202452922}
}

@article{Lee2025,
  author  = {{Lee}, Elspeth K. H.},
  title   = {{Beyond monoculture: Polydisperse moment methods for sub-stellar atmosphere cloud microphysics. I. Examining properties of the exponential distribution}},
  journal = {Astronomy \& Astrophysics},
  year    = {2025},
  month   = jun,
  volume  = {698},
  pages   = {A220},
  doi     = {10.1051/0004-6361/202554511}
}

@article{LeeOhno2025b,
  author  = {{Lee}, Elspeth K. H. and {Ohno}, Kazumasa},
  title   = {{Beyond monoculture: Polydisperse moment methods for sub-stellar atmosphere cloud microphysics. II. A three-moment gamma distribution formulation for GCM applications}},
  journal = {Astronomy \& Astrophysics},
  year    = {2025},
  month   = dec,
  volume  = {704},
  pages   = {A319},
  doi     = {10.1051/0004-6361/202556451}
}
```
