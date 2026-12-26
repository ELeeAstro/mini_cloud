# mini_cloud

mini_cloud is a selection of time-dependent cloud microphysical models, primarily using the mass moment method, for cloud formation in exoplanet and brown dwarf atmospheres.

The code is under active development, expect frequent bug fixes, improvements and updates.

## Schemes

| Directory | Size distribution | Moments | Condensates | Status |
|---|---|---|---|---|
| `src_mini_cloud_2_mono_mix` | monodisperse | 2 | mixed grains | recommended, stable version used for coupling to dynamics |
| `src_mini_cloud_sat_rel` | prescribed (log-normal or gamma) | 1 | several, can share vapours | simple and fast saturation relaxation |
| `src_mini_cloud_2_mono` | monodisperse | 2 | single species | research/development |
| `src_mini_cloud_2_exp` | exponential | 2 | single species | research/development |
| `src_mini_cloud_2_exp_mix` | exponential | 2 | mixed grains | research/development |
| `src_mini_cloud_3_gamma` | gamma | 3 | single species | research/development |
| `src_mini_cloud_3_gamma_mix` | gamma | 3 | mixed grains | research/development |
| `src_mini_cloud_3_lognormal` | log-normal | 3 | single species | research/development |
| `src_mini_cloud_3_lognormal_mix` | log-normal | 3 | mixed grains | research/development |
| `src_mini_cloud_ori` | | | | legacy original mini-cloud |

Choosing a scheme:

- fast, or particle size known from elsewhere: `sat_rel`
- coupling to dynamics with several species: `2_mono_mix`
- one species that evaporates to the same molecule (e.g. KCl): a single species scheme gives the same answer as its `_mix` version
- width of the size distribution needed: `3_gamma` or `3_lognormal`, running both shows how much the assumed shape matters

Al2O3, the silicates and other condensates that form from several gases need a `_mix` scheme or `sat_rel`.

[AGENTS.md](AGENTS.md) is a guide for LLM coding agents, with the theory, numerics, coding style and known problems in one place.

## Microphysics

The moment schemes include:

| Process | Treatment |
|---|---|
| Nucleation | TiO2 and SiO: non-classical, from the free energies of small clusters (Sindel et al. 2022; SiO clusters from Bromley et al. 2016 and the PhD thesis of Lecoq-Molinos). C, KCl and NaCl: modified classical theory (Gail et al. 2014; Lee et al. 2015a) |
| Condensation and evaporation | diffusive and free molecular growth joined with Fuchs & Sutugin (1971). With several vapours the scarcest one limits the rate. Kelvin effect to second order, averaged over the size distribution |
| Seed evaporation | once the mantle has evaporated and S < 1 |
| Coagulation | Brownian, interpolated between the continuum and free molecular limits (Moran 2022) |
| Coalescence | gravitational, collision efficiency of Vallee et al. (2018) |
| Settling | Stokes drag with a slip correction (Jung et al. 2012) and a Reynolds number correction |
| Latent heat | from the vapour pressure curves, returned as a heating rate by the `_mix` schemes |
| Opacity | Mie theory (LX-MIE, Kitzmann & Heng 2018), LLL mixing rule for mixed grains |

- Surface tensions are needed for nucleation and the Kelvin effect, most are for the liquid. In the `_mix` schemes a species without one has no Kelvin effect (with a warning), but species 1 must have one. The single species schemes stop without one.
- SiO hardly nucleates with the cluster data, so SiO seeds give almost no cloud.
- The sticking coefficient is 1 for every species.
- The known limits of each process are listed in [AGENTS.md](AGENTS.md).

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

Run from the repository root, as the input data and output directories are relative to it. Set `OMP_NUM_THREADS` to choose the number of threads. `make debug` builds with bounds checks and floating point traps. The test case is chosen with `example` in `test_main.f90`.

Output is written to the matching `results_*` directory, replacing the saved results. The results in the repository are from these test cases:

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
| `q_v(nsp)` | mass mixing ratio of the key vapour of each species | g g-1 |
| `q_0` | particle number density / gas number density | |
| `q_1(nsp)` | condensed mass mixing ratio | g g-1 |
| `vf` | settling velocity, positive downward | cm s-1 |
| `dTdt` | latent heating rate, to be added by the host model | K s-1 |
| `ilay` | layer index, only used in messages | |

- All reals are double precision. `sp` and `sp_bg` are `character(len=20)`.
- Species 1 provides the nucleation seeds, so it must be one that can nucleate: TiO2, SiO, C, KCl or NaCl.
- `q_v` is the mass of the key vapour species (e.g. Al for Al2O3, Mg for Mg2SiO4), not of the condensate.
- Transport `q_0` as N/rho = `q_0*nd_atm/rho`, with `nd_atm` and `rho` the gas number and mass density, and convert back afterwards. `q_0` itself is not conserved if `mu` varies. Convert its boundary value too. The other tracers are already per gas mass.
- Keep tracers positive after transport, the test cases use a minimum of 1e-37 (within single precision).
- The calls can be made inside an OpenMP loop over layers. Compile all files with the same OpenMP flag.
- The test cases split each step into half steps of settling and diffusion on either side of the microphysics, see example 3 in `test_main.f90`.
- For single precision output, apply the 1e-37 minimum again before writing, as transport can leave smaller values. Convert to double precision before multiplying tracers.

### Condensates that share vapours

By default each species has its own key vapour. If species form from the same elements, e.g. Mg2SiO4 and MgSiO3, give the list of vapours so that each element is only counted once:

```fortran
! q_v(nvap), sp_v(nvap) and q_v0(nvap) are in the same order
sp_v = (/'TiO2', 'Al  ', 'Fe  ', 'Mg  ', 'SiO ', 'Ca  '/)

call mini_cloud_2_mono_mix(ilay, T, p, grav, mu, met, cp, VMR, t_step, sp, sp_bg, &
  & nsp, q_v, q_0, q_1, dTdt, sp_v, q_v0)
```

| Variable | Meaning | Units |
|---|---|---|
| `q_v(nvap)` | mass mixing ratio of each vapour | g g-1 |
| `sp_v(nvap)` | name of each vapour, `character(len=20)` | |
| `q_v0(nvap)` | undepleted mass mixing ratio of each vapour, e.g. the lower boundary | g g-1 |

The vapours each species needs, with their integer units per formula unit, are set in `cloud_sp` (`vapour_sp` in `sat_rel`). The first is the key vapour:

| Species | Vapours |
|---|---|
| CaTiO3 | 1 TiO2, 1 Ca |
| Mg2SiO4 | 2 Mg, 1 SiO |
| MgSiO3 | 1 Mg, 1 SiO |
| Al2O3, Na2S | 2 Al, 2 Na |
| FeS | 1 Fe, 1 H2S |
| FeO, MgO, MgS, SiO2, MnS, ZnS | 1 Fe, 1 Mg, 1 Mg, 1 SiO, 1 Mn, 1 Zn |
| NH4Cl | 1 HCl, 1 NH3 |
| NH4SH | 1 H2S, 1 NH3 |
| H2SO4 | 1 SO3 |
| others | the same molecule as the condensate |

- The key vapour of each species must be in `sp_v`. Other vapours that are not in `sp_v` are assumed to be undepleted. H2O, and H2S for the sulphides other than FeS, are always assumed to be undepleted.
- Growth uses all the vapours of a species and the scarcest one limits the rate. S is reduced as the second vapour is depleted, e.g. S(Mg2SiO4) by (SiO/SiO_0)^(1/2).
- Growing species share the collisions of a vapour, weighted by 1 - 1/S. Far above saturation the shares are equal, as in the growth rates of Helling et al. (2008) and Woitke et al. (2020), but no collision is counted twice.
- All the Ti gas is treated as TiO2, so CaTiO3 uses TiO2 (79.866 g mol-1) as the key vapour, not Ca as in older versions.
- Mg2SiO4 condenses first and MgSiO3 has the lower vapour pressure below about 1600 K (1 bar, solar), so MgSiO3 can form next to Mg2SiO4 if both are included.
- There is less S than Fe at solar abundances (0.4 S per Fe), so include H2S in `sp_v` when using FeS. Solid Fe does not react with H2S to make FeS, FeS only grows from Fe vapour.
- FeO is much less stable than Fe in hydrogen-rich gas, and MgO less stable than Mg2SiO4, so they should not form next to them.
- Example 4 of the `_mix` schemes and `sat_rel` is the L-T case with CaTiO3, MgSiO3, SiO and Ca added. `tracers.txt` has the key vapour of each species, so shared vapours are repeated. Do not sum these columns.

### Vapour pressures

In the `_mix` schemes and `sat_rel` the vapour pressure is that of the key vapour over the condensate, e.g. SiO over SiO2[s]. The curves and latent heats are in `p_vap_sp` and `l_heat_sp` (`latent_heat_sp` in `sat_rel`):

| Species | Source |
|---|---|
| TiO2, CaTiO3, VO, Al2O3, Fe, FeS, FeO, Mg2SiO4, MgSiO3, MgO, SiO2, MnS, MgS, ZnS | fits to [FastChem 4](https://github.com/NewStrangeWorlds/FastChem) (Kitzmann et al. 2024, MNRAS, 527, 7263) with the abundances of Amarsi & Grevesse (2026). TiO2 and VO are the fit of the molecule times the total gas / molecule ratio, ZnS uses the solid data of Barin (1995) |
| NH4Cl, NH4SH | equilibrium constants (JANAF and Lewis 1969), with all N as NH3 |
| others | vapour pressure of the molecule or atom, references in the source |

- The fits are for hydrogen-rich gas with solar C/O (0.59) and depend on `met`. They were made for [M/H] = -2 to +2.
- At solar the condensation temperatures are within about 35 K of FastChem for 1e-3 to 100 bar. TiO2 and Al2O3 can be 70-80 K too low at [M/H] = +2.
- The vapour pressure over NH4Cl and NH4SH is at most 1e5 bar, to keep the solver stable in hot layers.
- If NH4Cl and KCl are used together, use Cl - K as the HCl supply, as KCl takes up to 57% of the Cl at solar.
- The single species schemes keep the vapour pressure of the molecule.

### Other schemes

The other schemes have similar calls:

- single species schemes: no `met`, `cp`, `nsp` and `dTdt`. Set the module variables `rho_d` and `mol_w_sp` before the first call
- three-moment schemes: an extra tracer `q_2`, the second mass moment density / gas mass density [g]. Call `reproject_q2` after transport to keep it consistent with `q_0` and `q_1`
- exponential, gamma and log-normal schemes: a separate settling velocity for each moment

The opacity of a layer is calculated with

```fortran
use mini_cloud_opac_mie_mod, only : opac_mie

call opac_mie(nsp, sp, T, mu, p, q_0, q_1, rho_d, n_wl, wl, k_ext, alb, gg)
```

with `wl(n_wl)` the wavelengths [um], `k_ext` the extinction opacity [cm2 per g of gas], `alb` the single scattering albedo (at most 1 - 1e-6) and `gg` the asymmetry factor. This uses one particle size. All schemes except `2_mono` have optional arguments at the end:

- `idist_in`: integrate over a size distribution, `dist_exp`, `dist_gamma` or `dist_lognormal`
- `q_2`: needed for the gamma and log-normal distributions
- `single_in`: `.True.` to use only the effective radius of the distribution

The n,k tables are read from `nk_tables/`, relative to the run directory, on the first call. Keep the species and wavelengths the same within a run.

The saturation relaxation scheme is called for each species:

```fortran
call mini_cloud_sat_rel(ilay, t_step, mol_w_sp, mol_w_v, sp, rho_d, T, p, rho, met, tau_cond, q_v, q_c)
```

with `mol_w_sp` and `mol_w_v` the molecular weights of the condensate and of the key vapour species [g mol-1], `rho` the gas density [g cm-3], `tau_cond` the relaxation timescale [s] and `q_c` the condensed mass mixing ratio. `mol_w_v` is a new argument, so older host models need to add it.

NH4SH forms from two vapours, NH3 and H2S, and has its own routine:

```fortran
call mini_cloud_sat_rel_nh4sh(t_step, T, p, mu, tau_cond, mol_w_nh3, mol_w_h2s, mol_w_nh4sh, q_nh3, q_h2s, q_nh4sh)
```

Both use the exact solution over the time step.

For species that share vapours, all species are integrated in one call with `q_v`, `sp_v` and `q_v0` as above:

```fortran
call mini_cloud_sat_rel_mult(ilay, t_step, nsp, mol_w_sp, sp, sp_v, q_v0, T, p, rho, met, tau_cond, q_v, q_c)
```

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
