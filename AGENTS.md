# AGENTS.md: guide to mini_cloud for LLMs

> It's clear modern science is changing in operation, therefore this md file has been generated to help LLM's operate and alter this code with human guidance. I (Elsie) asked claude to write this md file to help agents with correct operation and expectations

Read this before running or changing the code. [README.md](README.md) covers building, choosing a scheme, coupling and citations. Where a document and the source disagree, the source is right: say so and fix the document.

## 1. What the code does

mini_cloud evolves clouds in exoplanet and brown dwarf atmospheres with the mass moment method. It follows a few moments of the particle mass distribution instead of size bins, so it is cheap enough for a GCM.

Each microphysics call is a box model: one layer, one time step, constant T and p. The host model (or `test_main.f90`) does the settling, mixing and heating.

| Directory | Use |
|---|---|
| `src_mini_cloud_2_mono_mix` | stable version, used for coupling to dynamics |
| `src_mini_cloud_2_mono`, `_2_exp`, `_3_gamma`, `_3_lognormal` | one species, research |
| `src_mini_cloud_2_exp_mix`, `_3_gamma_mix`, `_3_lognormal_mix` | mixed grains, research |
| `src_mini_cloud_sat_rel` | saturation relaxation, prescribed particle size |
| `src_mini_cloud_ori` | legacy code, do not change |
| `src_DMC` | unfinished, does not compile |
| `results_*` | saved output and plotting scripts of each scheme |
| `*_paper` | T-p profiles and material from the papers, input to the test cases |
| `tools` | latent heat from the vapour pressure fits |
| `nk_tables`, `data` | optical constants and other input data |

"The 8 schemes" means the four single and four `_mix` schemes, not sat_rel.

Files in each scheme directory:

| File | Content |
|---|---|
| `mini_cloud_<scheme>_mod.f90` | main routine, `RHS_mom`, all rates, species data |
| `mini_cloud_vf_mod.f90` or `mini_cloud_vf_num_mod.f90` | settling velocity for transport |
| `mini_cloud_opac_mie_mod.f90`, `lxmie_mod.f90` | Mie opacity |
| `vert_adv_*_mod.f90`, `vert_diff_*_mod.f90` | settling and diffusion for the test cases |
| `gamma_mod.f90` | incomplete gamma function (gamma schemes) |
| `dlsode.f` | stiff ODE solver, do not change |
| `test_main.f90` | test cases, chosen with `example` |

## 2. Build and run

```
cd src_mini_cloud_2_mono_mix
make            # or: make debug
cd ..
OMP_NUM_THREADS=8 ./mini_cloud_2_mono_mix
```

- Run from the repository root. The programs read `nk_tables/` and `*_paper/` and write to `results_*/` relative to it.
- **A run overwrites the saved results in `results_*/`.** For tests, copy the repository to a temporary folder and run there.
- `make debug` adds bounds checks and floating point traps. Run `make clean` before changing back to the default build.
- The default cases take 100000 steps, about 0.5-2 minutes each on 12 cores. Lower `n_it` for a quick check.
- Run one case at a time when timing.
- `print*` is buffered: check for `incomplete integration` messages and NaN in the output after each run.

| Example | Case |
|---|---|
| 1 (single schemes) | one layer with changing temperature |
| 2 | Y dwarf column: KCl (single, sat_rel), KCl + ZnS (`_mix`) |
| 3 (`_mix`, sat_rel) | L-T transition column: TiO2, Al2O3, Fe, Mg2SiO4 |
| 4 (`_mix`, sat_rel) | as 3, with CaTiO3 and MgSiO3, shared Ti and Mg vapour, and SiO and Ca vapour |

The saved `tracers_325.txt` files are example 2 with the `Gao_2018_400_325` profile, log g = 3.25 and `t_step` = 1000 s, edited by hand in `test_main.f90`.

## 3. Variables and units

cgs inside the modules, SI at the interface for T, p, gravity and cp.

| Tracer | Definition | Units |
|---|---|---|
| `q_v` | mass of vapour / mass of gas, one per vapour | g g-1 |
| `q_0` | N / n_gas | - |
| `q_1` | condensed mass / mass of gas | g g-1 |
| `q_2` | Z / gas mass density (three-moment schemes) | g |

With N the particle number density [cm-3], rho_c the condensed mass density [g cm-3] and Z the second mass moment density [g2 cm-3]:

```
N = q_0*nd_atm    rho_c = q_1*rho    Z = q_2*rho
m_c = rho_c/N                        mean particle mass, at least m_seed
r_c = (3*m_c/(4*pi*rho_d))^(1/3)     radius of a particle of mass m_c
```

| Name | Meaning |
|---|---|
| `nd_atm`, `rho`, `mu` | gas number density, mass density, molecular weight |
| `eta`, `mfp`, `Kn` | viscosity, mean free path, Knudsen number (`eta_a`, `mfp_a` in `_mix`) |
| `rho_d`, `rho_d_m` | bulk density of a species, of the mixed grain |
| `sat`, `p_vap` | supersaturation ratio, saturation vapour pressure [dyne cm-2] |
| `r_seed`, `m_seed` | seed particle, 1 nm radius |
| `mol_w_sp`, `mol_w_v` | molecular weight of the condensate, of the key vapour |
| `nvap`, `sp_v`, `q_v0` | number, names and undepleted mass mixing ratios of the vapours in `q_v` |
| `cld%n_v`, `cld%vap`, `cld%iv` | number, names and index in `q_v` of the vapours of a condensate, key vapour first |
| `cld%nu`, `cld%v2c` | integer vapour units per formula unit, vapour mass per condensed mass, for each vapour |
| `k_ext`, `alb`, `gg` | extinction opacity [cm2 per g of gas], single scattering albedo, asymmetry factor |

Tracer order in `y`:

| Scheme | `y` |
|---|---|
| two-moment | `q_0, q_1(:), q_v(:)` |
| three-moment | `q_0, q_1(:), q_2, q_v(:)` |
| test programs, array `q` | `q_v(:), q_0, q_1(:), q_2` |

**The order in `y` and in the test programs is different.** Check it before using an index. In `_mix`, `q_1` has `nsp` values and `q_v` has `nvap`.

## 4. Theory

### Size distributions (in particle mass)

| Scheme | Distribution | Width, N Z/rho_c^2 |
|---|---|---|
| mono | all particles have mass m_c | 1 |
| exp | f(m) ~ exp(-m/m_c) | 2, fixed |
| gamma | f(m) ~ m^(nu-1) exp(-m/lam), cut off below m_seed in the rates | 1 + 1/nu, nu = 0.01-100 |
| lognormal | lognormal in m with width sigma_m | exp(ln^2 sigma_m), sigma_m = 1.01-27 |

Do not mix these with distributions in radius from other codes. For the lognormal, sigma_r = sigma_m^(1/3).

### Moment equations

```
dN/dt     = J_nuc + J_evap + (K_coag + K_coal)*N^2
drho_c/dt = m_seed*J_nuc + (rho_c/N)*J_evap + N*<dm/dt>
dZ/dt     = m_seed^2*J_nuc + (Z/N)*J_evap + 2*rho_c*<dm/dt>_m + (K2_coag + K2_coal)*rho_c^2
drho_v/dt = -v2c*drho_c/dt
```

J_evap, K_coag and K_coal are negative. `<>` is a number weighted mean, `<>_m` a mass weighted mean. Collisions do not change rho_c.

### Rates

| Process | Formula | Routine |
|---|---|---|
| Condensation | dm/dt = 4 pi r D (m0/nu) n_v (1 - u) beta(x) for the scarcest vapour, u = 1/S for one vapour, beta from Fuchs & Sutugin (1971), x = diffusive / kinetic rate | `calc_cond`, `fuchs_sutugin` |
| Several vapours | u is the surface to gas density ratio of the scarcest vapour, from S = 1 at the particle surface | `surf_ratio` |
| Shared vapour | collisions times (1 - 1/S_j)/sum(1 - 1/S) over the growing condensates that use the vapour | `vapour_share`, `dqdt_mult` |
| Evaporation | same, times the volume fraction in `_mix`, and reduced as the mantle runs out | `RHS_mom` |
| Nucleation | modified classical theory (Gail et al. 2014, Lee et al. 2015a), N_f = 0 for TiO2 and 5 otherwise. SiO: Gail et al. (2013) | `calc_hom_nuc` |
| Seed evaporation | 0.1 s once the mantle is gone and S < 1 | `calc_seed_evap` |
| Coagulation | Brownian, Moran (2022) interpolation between continuum and free molecular | `calc_coag` |
| Coalescence | dN/dt = -2 pi r_c^2 dv E N^2 (mono), E from Vallee et al. (2018) with the critical Stokes number of Slinn (1983), E = 1 for Kn > 2 | `calc_coal`, `coal_eff` |
| Settling | Stokes x slip factor (Jung et al. 2012) x Reynolds correction | `RHS_mom`, `mini_cloud_vf` |
| Opacity | LX-MIE (Kitzmann & Heng 2018), LLL mixing rule, integrated over the distribution | `opac_mie` |

Details that are easy to break:

- **Free molecular coagulation** uses sqrt(1/m1 + 1/m2) ~ m1^-1/2 + m2^-1/2 + (sqrt(2) - 2)(m1 m2)^-1/4. It is exact for equal masses, so the mono limit is right.
- **Speed difference**, dv: 0.5 v_f in mono, from the width of the distribution in the others (`dv_width`). There is one efficiency per moment, at the collision weighted Knudsen number (`Kn_coll`).
- **Settling for transport** is a numerical average over the distribution, with one velocity per moment. `RHS_mom` uses a cheaper analytic average. They are not meant to be identical.
- **Gamma moments**: `mom(j)` = <(m/m_c)^(j/6)> for j = -4 to 18, with the cut-off at m_seed.
- **Lognormal moments** are powers of `e72 = exp(lnsig2/72)`.

### Vapour and stoichiometry

- The key vapour is the species that limits growth, e.g. Mg for Mg2SiO4 and Al for Al2O3. `q_v` is its mass, not the mass of the condensate.
- `v2c = nu*mol_w_v/mol_w_sp`. Total key vapour, `q_v + sum(v2c*q_1)` over its condensates, is conserved by the microphysics.
- S = (p_key/p_vap) * prod((q_v/q_v0)^(nu/nu_key)) over the other vapours. The vapour pressure fits assume that these are undepleted.
- The vapours of each condensate are set in `cloud_sp`, and in `vapour_sp` for sat_rel. Keep them the same. A vapour must have the same `mol_w_v` in every condensate.
- `sp_v` and `q_v0` are optional. Without them each condensate has only its own key vapour, and two condensates with the same key vapour stop the run.
- Vapours not in `sp_v` are taken as undepleted, except the key vapour, which must be there.
- CaTiO3 has TiO2 as the key vapour. `q_v` of TiO2 is all the Ti gas, and the vapour pressures of TiO2 and CaTiO3 include the total Ti / TiO2 gas ratio. VO is treated in the same way.
- `_mix`: species 1 makes the seeds and is the only one that nucleates (TiO2, SiO, C, KCl or NaCl). All species share one particle population.
- Single schemes: the host sets the module variables `rho_d` and `mol_w_sp` before the first call. They are shared between threads.
- Single schemes assume the solid evaporates to the same molecule. For Al2O3 or the silicates use `_mix`.
- Lower boundary, from abundances per H atom (Amarsi & Grevesse 2026): `q0 = eps*mol_w_v/W_H`, with `W_H` = 1.371 amu of gas per H atom at solar. Do not use abundances per H atom as volume mixing ratios.

### Vapour pressures

- In `_mix` and sat_rel `p_vap` is the key vapour over the condensate, e.g. SiO over SiO2[s], so S = p_key/p_vap. Do not use the pressure of the molecule (e.g. SiO2 gas over SiO2[s]) if the key vapour is something else.
- Most are fits to FastChem 4 (Kitzmann et al. 2024) with Amarsi & Grevesse (2026) abundances, see the table in `README.md`. SiO[s] condensation and MnH gas were left out.
- `_mix` and sat_rel have the same curves, except NH4SH, where sat_rel has its own routine. The single schemes keep the molecule curves.
- KCl stays the KCl molecule. Na2S removes the Na below the KCl cloud, so the Cl is HCl and most K is KCl or K2Cl2. Gas only FastChem runs with Na give a KCl condensation temperature that is 30-50 K too low.

## 5. Numerics

| Item | Setting |
|---|---|
| Solver | DLSODE, `mf = 22` (stiff, internal finite difference Jacobian). sat_rel: dopri5 |
| Relative tolerance | 1e-3 |
| Absolute tolerance | 1e-30. `q_1`: 1e-12 of `q_1 + q_v` if larger |
| Tracer floor | `tracer_floor` and `q2_floor` = 1e-37, so values fit in single precision |
| No settling below | `q_1` = 2e-37, N = 1e-20 cm-3 or rho_c = 1e-47 g cm-3 |
| No opacity below | N = 1e-10 cm-3 |
| Mie limits | size parameter 1000, single scattering albedo 0.99 (not in sat_rel) |
| Failed steps | restart from the last good state, up to 3 times, then a message |
| Test case splitting | half settling, half diffusion, microphysics, half diffusion, half settling |
| Settling | `vert_adv_csl_mass`, conservative semi-Lagrangian |
| Diffusion | `vert_diff_imp`, Crank-Nicolson, zero flux at the top, fixed `q0` at the bottom |

Rules:

1. **Never change `y` inside `RHS_mom`.** It is the trial state of the solver. Work on the floored copy `y_eval`.
2. **Keep the rates smooth.** A switch or a hard limit in `RHS_mom` makes the Jacobian poor and the solver slow. Use `smootherstep` or a taper.
3. **Do not lower the absolute tolerance to the floor.** It gives the same clouds but makes `3_lognormal_mix` about 2 times slower.
4. **Conserve mass.** Before the floor is applied, negative condensate is taken back from the vapour. Keep this after the solver loop.
5. **Keep `q_2` consistent with `q_0` and `q_1`.** Call `reproject_q2` after anything that changes one of them, including transport.
6. **Thread safety.** Module variables that change per layer must be `threadprivate`. `xsetf` is called once, in a critical section. Compile every file with the same OpenMP flag.
7. The share uses 1 - 1/S, so it goes to zero smoothly when a condensate reaches saturation. The choice matters: with S - 1 the peak N is about 30% higher in the L-T column (2_exp_mix).
8. `opac_mie` reads the n,k tables on the first call only. Keep the species and wavelengths the same within a run.
9. For single precision output, apply the 1e-37 minimum before writing, and convert back to double before multiplying tracers.

## 6. Coding style

Follow the code that is already there.

- Fortran 2008, free form, two space indent, `implicit none`, `real(dp)` and `_dp` on every constant.
- Short comments that label the next step, with units and the reference where useful:

```fortran
!! Mean mass of particle
m_c = max(rho_c_t/N_c, cld(1)%m_seed)

!! Kn' (Woitke & Helling 2003)
Knd = Kn/Kn_crit
```

- Do not put explanations, derivations, test results, dates, item numbers or the history of a change in the source.
- Keep commented-out alternative fits (`p_vap`, surface tension) with their references. They are options, not dead code.
- British spelling. No one-off helper routines or extra layers of abstraction.
- **Each directory stands alone.** There is no shared module. If a file or routine appears in several directories, make the same change in all of them and keep the copies identical.
- Same names in all schemes. Compare with the neighbouring scheme before adding a name.
- Every physical constant and fit needs a source. Do not add values from memory: ask, or give the reference.

Identical files, check with `md5`:

| File | Same in |
|---|---|
| `cli_progress`, `lxmie`, `vert_adv_csl_mass`, `vert_adv_exp`, `vert_diff_imp` | all 9 |
| `dlsode.f` | all 8 |
| `gamma_mod` | `3_gamma`, `3_gamma_mix` |
| `common.py`, `plot_paper.py` in `results_*` | all 9 |
| `mini_cloud_opac_mie_mod` | the four `_mix`; `2_exp`, `3_gamma` and `3_lognormal` |

## 7. How to change the code

1. Say what you plan to change and why, with the equation. **Physics changes need approval from the user first.**
2. Try it in a copy, starting with one scheme.
3. Make the same change in every scheme it applies to.
4. Test (below) and report what changed in numbers, including what got worse.
5. Update `README.md` and this file if an interface, process or limit changed.
6. Commit only when asked. Do not push unless asked. Keep code and saved results in separate commits.

To add a species, add it in each place: properties (`cloud_sp`), its vapours (`n_v`, `vap`, `nu`, `mol_w_v`), also in `vapour_sp` of sat_rel, `p_vap_sp`, `l_heat_sp`, surface tension if it nucleates, the n,k table, and sat_rel if needed. The curves are also in `results_*/common.py` (saturation lines in the plots) and `tools/latent_heat_from_pvap.py`.

### Tests

| Check | Expect |
|---|---|
| `make debug`, all examples, about 500 steps | no traps |
| Default test cases | no `incomplete integration`, no NaN |
| Change meant to have no effect | byte-identical output. If not, compare both with `-ffp-contract=off` |
| Single against `_mix`, KCl only | N within about 1e-6, with the same test setup |
| `q_v + sum(v2c*q_1)` over a microphysics call | conserved to about 1e-10 of the deep value over 20000 steps |

**Do not judge a change by the lowest few cloud layers.** The evaporation front at the cloud base has more than one solution for a time step of 100 s, and rounding can choose between them. N can change there by a factor of 2-3, or more, with no change in the physics. Compare the layers above and the column condensate, and report the base separately.

## 8. Known limits and open problems

Tell the user if their question depends on one of these.

| Where | Problem |
|---|---|
| Cloud base | depends on time step and rounding (above) |
| `3_gamma_mix` | reaches its width limit (nu = 0.01) in part of the L-T column |
| gamma | nu is found without the cut-off at m_seed, mean mass is 1.4-2.5 times off for very broad distributions |
| lognormal, exp | lognormal has no cut-off at m_seed, exp has no loss of N by partial evaporation |
| All 8 | no Kelvin effect, compact spheres only |
| FeS | grows only from Fe vapour. The reaction of H2S with solid Fe, which makes FeS below about 650 K at solar, is not included |
| TiO2, CaTiO3, VO, Al2O3, FeO, FeS, MgO, MgS, SiO2, Mg2SiO4, MgSiO3 | vapour pressures are fits to FastChem with solar C/O (0.59), they are too low for C/O near 1 |
| TiO2 and KCl | all Ti is treated as TiO2 gas in the nucleation and growth rates, and all K as KCl gas, there is no gas phase chemistry |
| NH4Cl, NH4SH | vapour pressures assume that all N is NH3, less NH3 from mixing makes them condense about 10 K lower per factor of 10 |
| NH4Cl with KCl | KCl takes up to 57% of the Cl at solar, which is not removed from the HCl vapour. Use Cl - K for the HCl supply (`q0`, `q_v0`) when both are included |
| Cr | no Cr2O3, which condenses before Cr from about 10x solar |
| Na2S | assumes that the silicates and Al2O3 have settled out, in equilibrium the Na goes into albite first |
| TiC, SiC | vapour pressures are far too low for oxygen-rich gas, where C is in CO or CH4 |
| TiC | has its own Ti vapour, not shared with TiO2 and CaTiO3 |
| Fe2O3, SiS | no vapour pressure, the `_mix` schemes stop |

The treatment of K and Ti gas is an accepted approximation. The others are not decided: do not fix them as part of another change.

## 9. Working with the user

- The user is the scientist and makes the physics decisions. Give a recommendation with the reason and the size of the effect.
- Separate what was measured in a run, what was derived, and what is a guess.
- Do not invent references, constants or test results. If a run failed or was not done, say so.
- Keep answers short and in plain language, with units.
