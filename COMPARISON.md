# Comparison of the cloud schemes

Symbols: N = particle number density, ρ_c = condensed mass density, Z = second mass moment density, m_c = ρ_c/N, r_c = radius of a particle of mass m_c, m_seed = mass of a 1 nm seed.

## 1. Which scheme does what

| | sat_rel | 2_mono | 2_exp | 3_gamma | 3_lognormal |
|---|---|---|---|---|---|
| Approach | relaxation to saturation | microphysics | microphysics | microphysics | microphysics |
| Tracers, single species | q_v, q_c | q_v, q_0, q_1 | q_v, q_0, q_1 | q_v, q_0, q_1, q_2 | q_v, q_0, q_1, q_2 |
| Tracers, `_mix` (n species) | 2n, species independent | 2n+1 | 2n+1 | 2n+2 | 2n+2 |
| Size distribution | prescribed lognormal or gamma in radius | all particles the same size | exponential in mass | gamma in mass | lognormal in mass |
| Mean size | prescribed | predicted | predicted | predicted | predicted |
| Width | prescribed | none | fixed (N Z/ρ_c² = 2) | predicted, ν 0.01-100 | predicted, σ_m 1.01-27 |
| Nucleation, coagulation, coalescence | no | yes | yes | yes | yes |
| Settling velocities | 1 (mass weighted) | 1 | 2 (N, ρ_c) | 3 (N, ρ_c, Z) | 3 (N, ρ_c, Z) |
| Solver | dopri5 | DLSODE | DLSODE | DLSODE | DLSODE |

`q_0` = N/n_atm, `q_1` = ρ_c/ρ, `q_2` = Z/ρ. The `_mix` schemes have one particle population of internally mixed grains, with q_v and q_1 for each species.

## 2. Processes in the 8 microphysical schemes

The same formulas are used in all 8 unless stated. mono evaluates them at r_c; the others average them over their distribution.

| Process | Treatment | Differences |
|---|---|---|
| Nucleation | modified classical theory, 1 nm seeds; N_f = 0 for TiO2, 5 otherwise; SiO uses the Gail et al. (2013) fit | `_mix`: only species 1 nucleates |
| Condensation / evaporation | diffusive to kinetic, Fuchs-Sutugin, sticking 1 | `_mix`: 1/nu_key per impact, evaporation weighted by volume fraction |
| Evaporation limit | tapered as the mantle runs out, scale 1e-3 m_seed | `_mix`: other species tapered on their own mass |
| Seed evaporation | 0.1 s, only for m_c near m_seed, ramped over 1% subsaturation | none |
| Coagulation | Brownian, Moran (2022) interpolation | mono: exact for equal sizes; others use the corrected free-molecular kernel |
| Coalescence | differential settling, 0.5 v_f, smoothed efficiency across Kn 0.5-2 | second moment has its own rate in gamma and lognormal |
| Settling in the rates | Stokes + slip (Jung et al. 2012) + Reynolds correction, analytic averages | one effective size for slip and Reynolds number |
| Settling for transport | same law, integrated over the distribution | exp, gamma: 20-point Gauss-Legendre; lognormal: 12-point Gauss-Hermite |
| Lower size limit | mean mass ≥ m_seed | gamma is cut off at m_seed; exp and lognormal are not |
| Latent heat | `_mix` returns dT/dt | single schemes: none |
| Opacity | Mie (LX-MIE) at r_c, Rayleigh for x < 0.01 | `_mix`: LLL effective medium |

sat_rel: q_v (key vapour mass) relaxes to saturation in `tau_cond`. Condensed mass follows from the same stoichiometry as `_mix`. Evaporation is limited by the available condensate. Settling and opacity are averaged over the prescribed distribution.

## 3. Assumptions and where they fail

| Scheme | Assumption | Consequence |
|---|---|---|
| all 8 | 1 nm seeds, no Kelvin effect | growth of particles below ~10 nm is too fast (S > 1.14 needed at 10 nm for KCl at 700 K, S > 3.6 at 1 nm) |
| all 8 | compact spheres | no aggregates |
| all 8 | opacity from one size | the width does not affect the opacity |
| all 8 | p, T constant within a step | the host must apply dT/dt |
| all 8 | cloud base is sensitive to the time step at Δt = 100 s | values in the few base layers depend on step size and rounding |
| all single | the condensate evaporates to the same molecule (KCl, NaCl, TiO2, Fe, H2O...) | wrong growth rate for Al2O3, MgSiO3, Mg2SiO4, Na2S..., and wrong condensed mass (no stoichiometry factor): use `_mix` |
| all `_mix` | well-mixed grains of the same composition at all sizes | no core-mantle structure, no separate populations |
| 2_mono | no width | no coalescence between different sizes except through the 0.5 v_f estimate |
| 2_exp | fixed width | no loss of N by partial evaporation |
| 3_gamma | ν from moments that ignore the cut-off at m_seed | mean mass wrong by 1.4-2.5x at width 19; negligible at width ≤ 5 |
| 3_lognormal | no cut-off at m_seed | sub-seed tail adds coagulation when m_c is near m_seed |
| 3_gamma, 3_lognormal | the shape is fixed | coagulation-only box: N off by up to -39% (gamma), +69% (lognormal) |
| sat_rel | size and width are inputs | no feedback of the cloud on its own size; opacity and settling are only as good as the inputs |
| sat_rel | one timescale | no supersaturation needed to form cloud |

## 4. Numerical limits

| Quantity | 8 schemes | sat_rel |
|---|---|---|
| Relative / absolute tolerance | 1e-3 / 1e-30 (looser for q_1: 1e-12 relative to total) | 1e-3 / 1e-30 |
| Solver steps, restarts | 1e6, 3 | dopri5 default, prints an error only |
| Tracer floor | 1e-30 (q_2: 1e-200) | 1e-30 |
| Settling set to zero | q_1 ≤ 2e-30, N ≤ 1e-20 cm⁻³ or ρ_c ≤ 1e-40 g cm⁻³ | never (minimum 1e-30 cm/s) |
| Radius, lower limit | 1 nm | 1 nm |
| Radius, upper limit | none | none |
| Opacity set to zero | N < 1e-10 cm⁻³ | q_c < 1e-10 |
| Size parameter limit | 1000 | none |
| Single scattering albedo limit | 0.99 | none |
| Surface tension, lower limit | 10 erg cm⁻² | not used |

Species:

- Vapour pressure: the same 35 species and formulas everywhere, except NH4SH. The 8 schemes use one vapour pressure; sat_rel uses the NH3 + H2S equilibrium (`mini_cloud_sat_rel_nh4sh`).
- Metallicity is an input in `_mix` and sat_rel. It is fixed at solar in the single schemes.
- Single schemes also need a surface tension. Missing for CO, CO2, FeS, H2SO4, O2, VO, MgSiO3_amorph and SiO2_amorph.
- `_mix`: species 1 must be C, TiO2, SiO, KCl or NaCl. Fe2O3, MgS and SiS stop (no vapour pressure).
- n,k tables: 29 species in the 8 schemes, 16 in sat_rel. Not in sat_rel: TiC, SiC, VO, Fe2O3, FeS, MgO, SiO2, SiO, Cr, S8, CH4, NH4SH, MgSiO3_amorph, SiO2_amorph. Only in sat_rel: Soot_Lavvas.

## 5. Remaining differences between the codes

These do not affect the test cases, except the sat_rel opacity limits:

| Where | Difference |
|---|---|
| sat_rel opacity | no albedo or size parameter limit, fewer n,k species |
| NH4SH | one vapour pressure in the 8 schemes, NH3 + H2S equilibrium in sat_rel |
| `vert_diff_exp` | 4 versions (implicit diffusion is the default) |
| sat_rel Reynolds correction | ρ_d instead of ρ_d - ρ |
| 3_lognormal | unused arguments in `calc_cond` and `calc_hom_nuc` |
| gamma, lognormal settling modules | ν and σ limits typed again |
| 3_gamma_mix | unreachable MgS surface tension |

## 6. Single against mix

Pure KCl, Y dwarf (400 K, log g = 4.25), 60000 steps of 100 s. Largest relative difference over the 136-137 cloudy layers:

| | N | q_c | r_c |
|---|---|---|---|
| mono | 9e-7 | 1.4e-5 | 5e-6 |
| exp | 9e-7 | 1.4e-5 | 5e-6 |
| gamma | 1.8e-6 | 1.1e-5 | 3e-6 |
| lognormal | 7e-7 | 1.2e-5 | 4e-6 |

A box test with TiO2 and SiO agrees to 1e-8 in N. The single and mix versions are therefore the same model for one congruent species. The lognormal cloud base can still settle in a different state (factor 3 in N over a few layers) after a rounding-level change.

## 7. Same code in all directories

- All 9: `cli_progress`, `lxmie`, `vert_adv_csl_mass`, `vert_adv_exp`, `vert_diff_imp`, physical constants, latent heat formulas (where present; NH4SH differs).
- All 8: coalescence efficiency, Fuchs-Sutugin factor, seed and evaporation switches, n,k table list, surface tension values, solver settings.
- gamma and gamma_mix: `gamma_mod`, truncated moments.

## 8. Choosing a scheme

- Fast, or size known from elsewhere: sat_rel.
- Coupling to dynamics, several species: 2_mono_mix.
- One congruent species: a single scheme gives the same answer as its mix version.
- Width of the distribution needed: 3_gamma(_mix) or 3_lognormal(_mix). Running both shows how much the assumed shape matters.
