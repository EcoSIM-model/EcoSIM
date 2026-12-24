# EcoSIM

A biogeochemical modeling library spins off the ecosys model.

## Natural annual establishment

Natural annuals (annual growth habit and non-evergreen phenology in the current
crop convention) can continue mobilizing seed C/N/P beyond the leafout-clock
window. Perennial reserve mobilization and crop behavior retain their existing
rules. Transfers remain limited by the available reserves and physiological rates.

False-break removal requires the configured number of consecutive complete warm,
dry days (ten by default) after
germination, with no live canopy and seed-zone water potential at or below the
existing axis-elongation limit. A stationary reserve or an expired leafout clock
does not imply seedling death. The separate starvation-demand test remains active.
Both natural-annual failure paths use one litter/reset routine and restore every
missing seed element to its initial target, retaining any excess. Additions are
prescribed external seed inputs, not withdrawals from a finite seedbank, and are
recorded in C/N/P accounting and carbon NBP. Managed termination is not overridden.
Recovery uses the current day's terminating-disturbance policy and surviving
species/population flags. Harvest dates left by natural senescence do not block
it. A recovered cohort keeps the species active, records its internal start date,
and discards expired cohort harvest dates while retaining future management.
Root reinitialization during this reset retains the hour's completed uptake,
nitrogen fixation and exchange fluxes until timestep accounting is finished.

The daily dry-hour accumulator is saved in checkpoints. Legacy checkpoints reset
the old annual false-break evidence because it used a different criterion.
Focused checks: `tests/check_annual_establishment.py`,
`tests/check_false_break_seedbank_default.py`, and `tests/check_seedling_failure.py`.

## Litter boundary-film exchange

The default litter air-side film uses Aiken et al. (1997), Eq. 9:
`rb = 307 * sqrt(d / U10)` in s/m, converted to native h/m. `d` is an
effective residue-element diameter/width in metres, distinct from litter-layer
thickness. Supply it in the soil-grid file selected by `grid_file_in`, one value for
each topographic unit's litter type:

```cdl
double litter_element_dimension(ntopou) ;
    litter_element_dimension:units = "m" ;
// Data section, example for one unit:
litter_element_dimension = 0.005 ;
```

Values must be finite and positive, with no fill/missing entries or packed
scale/offset storage. Each unit's value is assigned to all cells in its
`NH1:NH2, NV1:NV2` bounds. This is a column property and is not a namelist option.
An absent variable retains a provisional 5-mm fallback for older soil files.
Choose a representative size for each unit's litter type; no universal value is
inferred from the plant species or the existing plant/manure classification.
The aggregated litter pool uses this prescribed effective size and does not
dynamically track a mixture of residue-element sizes.
`U10` is estimated 10 mm above the actual flat-litter layer with a neutral log
profile and canopy-top-anchored exponential attenuation beneath exposed live or
standing-dead vegetation. Canopy-free conditions use a ground log profile. This
profile is an EcoSIM approximation, separate from Aiken's empirical film law.
A 0.01-m/s local-wind floor regularizes the forced-convection law in calm air;
it is not a natural-convection model.

The existing bounded stability correction still applies to the combined local
turbulent-plus-film resistance. Gas transport uses that same correction and
applies species diffusivity scaling only to the film component. Internal litter
evaporation resistance, water/ice supply limits, litter-soil transport and the
energy-balance solution retain their existing formulations. The above-canopy
atmospheric segment is included once for the selected air endpoint. This is an
adaptation of the film term, not Aiken's complete residue-sublayer air network.
Setup output records the resolved element-size range over active cells. New
checkpoints identify the film formulation, soil-grid parameter source and
calm-wind floor. The size is reread from the selected soil grid at initialization,
including restart runs; the film work array is rebuilt rather than restored.
Reader validation: `tests/check_litter_element_dimension_grid.py --fc <compiler>
--nf-config <build>/bin/nf-config` exercises fallback, spatial values and invalid
NetCDF metadata/data using the production reader.

Reference: [Aiken et al., *Agronomy Journal* 89:404–415 (1997)](https://www.ars.usda.gov/ARSUserFiles/30100000/1990-1999documents/334%201997%20Aiken%20Agron%20J.pdf).

## Selecting an air resistance scheme in a driver

`AirResistanceSchemeMod` defines the abstract `AirResistanceScheme`, a default
`EcoSIMAirResistanceScheme`, scalar `AirResistanceInput` arguments and paired
`AirResistances%heat` / `%vapor` results. The family supplies neutral transport,
stability-dependent scalar exchange, litter wind/film, species conversion and a
separate vapor-only material term. Grid adapters select the air endpoint and add
the atmospheric segment once. Soil/litter/snow energy coefficients and their
accepted heat corrections use the heat path; evaporation uses the vapor path
plus material resistance. Canopy-air heat and vapor feedback use their respective
paths in both the native and ATS drivers. Existing `RAero*` surface diagnostics
continue to describe the **vapor air-side** path, excluding material resistance.

An application may extend the abstract type for a complete closure family, or
extend `EcoSIMAirResistanceScheme` to override selected laws. Install a configured
object **before initializing EcoSIM**:

```fortran
use AirResistanceSchemeMod, only: SetAirResistanceScheme
! my_scheme is an object of an application-defined extension type.
call SetAirResistanceScheme(my_scheme)
! Initialize and advance EcoSIM using the normal driver API.
```

Selection owns a polymorphic configuration copy and is process-wide. A scheme
must be immutable during a run, with no dependence on mutable external pointers.
Selection locks on first use or identity query. Between independent runs, call
`ResetAirResistanceScheme()` explicitly before installing another object; it
restores the default. The existing standalone driver needs no selection call.
The standalone `&ecosim` namelist uses `air_resistance_scheme='scalar_consistent'`
(heat/vapor separation by one physical rule, below) when the entry is omitted.
It also supports `'default'` (preserve the application object, otherwise use
EcoSIM), `'ecosim'` (explicit legacy selection) and `'andreas_snow'` (the Earth
snow alternative below). Applications that install a scheme through
`SetAirResistanceScheme`, such as ATS coupling, keep their own default.

Checkpoints written by the EcoSIM closure, including all checkpoints from before
this default changed, continue only with `air_resistance_scheme='ecosim'`; the
model stops with a scheme mismatch otherwise.

`exchange` returns both scalar paths. With `correct_stability=.false.`, its
`neutral` input is an already accepted vapor anchor: preserve that vapor value
exactly and reconstruct the corresponding heat path. This supports existing
iteration damping and feedback without applying stability twice. Native lengths
are m, temperatures K and resistances h/m; reference wind is m/h, while the
near-litter wind/film interface explicitly uses m/s. The default retains the
current Richardson bounds, bulk canopy `.92` conversion, Aiken film and snow
`RZ`; this refactor adds no outer stability iteration or sources/sinks.

Every custom type must override `signature()` with an identity covering its
equations **and configured parameters** (maximum 128 characters). Checkpoints
record this identity and reject a different selection before restoring caches.
Older checkpoints without this attribute are accepted only by the EcoSIM closure.
`drivers/tools/AirResistanceSchemeTest.F90` demonstrates an alternate closure,
independent heat/vapor paths, installation and checkpoint checks using synthetic
values; it is not a physically calibrated scheme.

This interface permits a future Mars resistance implementation to own different
gas/transport properties and laws. No Mars scheme is supplied here. Atmospheric
density/heat capacity, forcing, gravity used by other processes, saturation,
phase thermodynamics, porous constitutive laws and biology still require a
separate planetary adaptation; selecting a resistance object alone does not
make the complete EcoSIM model suitable for Mars.

## Alternative Earth snow resistance

Select `air_resistance_scheme='andreas_snow'` for
`AndreasSnowResistanceScheme`. Soil, litter and canopy laws retain their current
implementations. Snow heat and vapor use independent scalar roughness lengths:
`ln(z0s/z0m)=b0+b1*ln(R*)+b2*ln(R*)**2`, `R*=u_star*z0m/nu`, with the
heat/humidity coefficient sets in Andreas (2002), Eq. 4.1/Table 2. The prescribed
snow momentum roughness is **1 mm**, an uncalibrated modeling prior. Air viscosity
uses Sutherland's law and the column's pressure/temperature. Reynolds numbers
above 1000 use the table's upper limit. A 0.01 m/s wind floor regularizes calm
forced convection; natural convection and blowing snow are not represented.

For open snow the neutral scalar paths are complete log-profile paths:
`r_s=ln(z/z0m)*ln(z/z0s)/(kappa**2*U)`, with `kappa=0.4`. These are evaluated in
s/m and converted to native h/m. No separate molecular film or second
atmospheric resistance is appended. Scalar roughness may exceed momentum
roughness in smooth flow; the implementation preserves that behavior.

Under exposed vegetation, a blending node is placed at the smaller of 0.1 m
above snow and half the available height to the canopy-air sink. The snow log
path reaches that node using the existing attenuated wind estimate; only the
remaining fraction of the prescribed CM turbulent path above it is added.
This sheltered-canopy adaptation is an explicit model approximation, not an
Andreas validation beneath vegetation. When the canopy-air sink is within
20 snow roughness lengths of the snow surface, the local air-side law falls
back to EcoSIM's original path. Snow's material availability resistance remains
zero in that case. Unit tests exercise the fallback and atmospheric assembly.

The existing bounded Richardson law and iteration schedule remain in use;
the alternative is **Andreas scalar roughness with EcoSIM stability**, not a
complete Monin–Obukhov/Andreas stability implementation. The vapor iteration
anchor is retained and heat follows its neutral scalar-path ratio. Frozen
resistance derivatives follow the existing energy solver convention. There
is no new outer stability iteration.

Snow's extra water-availability resistance is **zero**, following the freely
evaporating snow treatment in JULES; the current liquid/ice donor limits,
latent heat, vapor enthalpy and energy corrections remain active. The model's
existing saturation-vapor calculation and snow phase partition are retained.
Other gases retain the existing H2O-referenced air-path convention; independent
trace-gas scalar roughness is not supplied by this heat/water-vapor closure.

Optional history fields `RAeroSnowHeat_col` and `RSnowEvap_col` report heat
air-side and vapor-only availability resistance in s/m. Existing `RAeroSnow_col`
reports vapor air-side resistance. They are timestep-end samples, missing when
inactive; zero `RSnowEvap_col` is valid. Optional `CanopyExposed_col` samples the
flag that selects the canopy-air or reference-air endpoint (1 when live, stem or
standing-dead canopy protrudes above snow); its time mean is the exposed fraction.
Add the optional fields to `hist_fincl*`.
Strict checkpoint identity checks remain: old/default checkpoints cannot be
silently migrated to this alternative. Use fresh initialization or a checkpoint
generated by the same scheme; branch cache migration is a separate capability.

References: [Andreas (2002)](https://www.coaps.fsu.edu/pub/bourassa/hilat/2008_06/andreas_scalr_xefer_revgeo_2002_i1525-7541-3-4-417.pdf),
[Best et al. (2011), Sect. 2.3](https://gmd.copernicus.org/articles/4/677/2011/gmd-4-677-2011.pdf),
[Sutherland viscosity parameters](https://doc.comsol.com/6.3/doc/com.comsol.help.cfd/cfd_ug_fluidflow_high_mach.08.43.html).

# Pull requests (for contributors & collaborators)

Before submitting your PR:
- make sure smoke-run-test and restart-run-test are passed (via coding agent).
- Search for existing PRs to prevent duplicating efforts
- Rebase your change with main branch & Test your changes:
-Create separate PRs for each feature or fix:
 - Avoid combining unrelated changes in a single PR
 - For intricate features, consider opening a feature request first to discuss and align expectations

 - Consider allowing write access to your branch for faster reviews, as reviewers can push commits directly
- If you are a new contributor
  - Limit your open PRs to 1
  - Do not submit trivial fixes (e.g. typos, formatting changes)
- submit the PR to next, avoid main

## Scalar-consistent heat/vapor resistance

`air_resistance_scheme='scalar_consistent'` (the standalone default) selects
`ScalarConsistentResistanceScheme`. It keeps EcoSIM's neutral geometry, wind
profiles, Aiken film magnitude, material terms and iteration bounds, and applies
one rule to every surface:

```text
r_air,H = r_turb + r_int,H      r_air,q = r_turb + r_int,q
r_int,H = r_int,q * (D_v/alpha)**(2/3)      (forced film)
```

The turbulent segment is shared by heat and vapor and is the only segment that
receives the bounded bulk Richardson correction. The molecular ratio is applied
only to an identified film:

- Litter: the residue-element film is the vapor film (the existing species
  gas law already scales this film by `(D_v/D_s)**(2/3)`); the heat film is
  about 10% larger. The bulk Richardson multiplier no longer acts on the film.
  Buoyancy reaches the film through two physical pathways instead: without
  exposed canopy, the near-litter wind follows a Businger–Dyer/Paulson
  stability-adjusted profile, with zeta obtained by inverting the bulk
  Richardson number on the same shifted log profile (equal scalar and momentum
  roughness; unstable Ri beyond the profile's reachable minimum saturates at
  that free-convection limit); and
  element natural convection (Churchill and Chu, 1975, horizontal cylinder,
  virtual-temperature buoyancy) is combined with the Aiken forced film as
  `Sh**3 = Sh_f**3 + Sh_n**3`. With this mixed film, heat and every species
  (CO2 included) get their own film from the same state:
  `Sh_f,x = Sh_f,v*(Sc_x/Sc_v)**(1/3)`, `Sh_n,x` from Churchill-Chu at
  `Ra_x = Gr*Sc_x` (heat: `Sc_x = Pr`), `Sh_x**3 = Sh_f,x**3 + Sh_n,x**3` and
  `r_int,x = r_int,q*(D_v/D_x)*Sh_v/Sh_x`. This recovers `(D_v/D_x)**(2/3)` in
  forced flow and approaches `D_v/D_x` in the diffusive limit (calm air, small
  elements: about 1.6% more heat film and 5% more CO2 film than the forced
  conversion; the fixed CO2 factor 1.34 is not applied). The forced conversion
  and the inherited species law remain only for the neutral Aiken film. Beneath
  exposed canopy the near-litter wind stays
  on the neutral attenuated profile; the stability dependence of in-canopy
  attenuation is not represented. Litter surface vapor for buoyancy uses the
  matric potential at the start of the substep.
- Snow: the interfacial sublayer of the Andreas (1987; 2002, Eq. 4.1/Table 2)
  scalar roughness, `r_sub,s = ln(z0m/z_s)/(k u*)`, is added without stability
  correction to EcoSIM's turbulent snow path. `u*`, `z0m = 1 mm` and the
  log-layer node (open snow: reference height and wind; beneath exposed canopy:
  a blending height of at most 0.1 m with the attenuated wind) come from the
  `andreas_snow` closure. Because `z_h < z_q`, the snow heat path exceeds the
  vapor path. In smooth flow (calm, `R* < ~1.8`) `z_s > z0m` and the sublayer is
  negative. On open snow the node is the reference height, so the sublayer
  corrects the whole surface-to-reference path: the local segment (floored at
  `RAM` as in EcoSIM), the atmospheric segment and the signed sublayer form one
  complete path, bounded and floored at `RAM` once, and the atmospheric segment
  is not appended again. Beneath canopy the sublayer stays in the local path,
  which the `RAM` minimum bounds. Where the canopy-air
  sink is almost buried, no log layer is imposed and the EcoSIM path is kept.
  The Andreas complete-path geometry and its zero snow surface resistance are
  not adopted; the `RZ` term and species paths (equal to vapor) are unchanged.
- Soil and atmosphere: no film is identified, so heat equals vapor.
- Canopy: the bulk canopy path is a momentum log-profile path with no identified
  leaf boundary layer, so heat, vapor and CO2 share it. The default's bulk
  `.92` heat and `1.34` CO2 factors are not applied.

`D_v` follows Massman (1998) and `alpha` follows Monteith and Unsworth (2013),
both scaled as `(T/273.15)**1.81 * (101325/P)`, so the film ratio is about 1.10
and nearly independent of temperature and pressure. Iteration bounds and the
`RAM` minimum act on the vapor total; heat keeps the same turbulent segment.
Bare-soil scalar roughness and a separate leaf boundary layer are not
represented.
`drivers/tools/ScalarConsistentResistanceTest.F90` checks the properties
against tabulated values and the decomposition invariants.

For attribution runs, `'scalar_consistent_stability'`,
`'scalar_consistent_heat_film'`, `'scalar_consistent_canopy'` and
`'scalar_consistent_snow'` each add exactly one of the four components (film not
stability-corrected; litter heat film; canopy heat/CO2 sharing the vapor path;
Andreas snow sublayer) to the EcoSIM family. With all four components off the
type reproduces EcoSIM; each variant has its own restart signature. The snow
sublayer was added in v3 of the family; configurations without it keep their v2
signatures, so v2 checkpoints of `'scalar_consistent'` itself are rejected. v4
replaced the gradient-Ri conversion of the near-litter stability wind by the
bulk-Ri inversion; every configuration that uses the stability wind carries
`bulkri` in its signature, so v3 checkpoints are rejected by v4. v5 assembles
the open-snow path as one complete path, so snow-sublayer configurations reject
v4 checkpoints. v6 rebuilds the litter heat and species films from their own
mixed-convection numbers; configurations with the mixed film carry `natfilm`
in their signature and reject earlier checkpoints.

## Download

git clone --recursive git@github.com:jinyun1tang/EcoSIM.git

## Building

Use the script in the root directory to build the code:

sh build_EcoSIM.sh

or run it as a bash script:

./build_EcoSIM.sh

This should do everything including building and linking all the required tpls, and configuring, building and linking EcoSIM itself.

The executable will be found in ./build/bin/ecosim.f90.x

This has been tested with gcc on multiple systems, but not intel compilers. See the .github/workflow/ecosim-ci.yml file for examples. You will need cmake to use the build_EcoSIM.sh script.  

## Additional options

The build_EcoSIM.sh script lets you set some opttional parameters:

debug=0
mpi=0
shared=0
verbose=0
sanitize=0
regression_test=0

precision="double"
prefix=""
systype=""

#Leave empty to just use the environment variable compiler
CC=""
CXX=""
FC=""

You can also set options via the command line, for example:

./build_EcoSIM.sh CC=/path/to/cc CXX=/path/to/cxx FC=/path/to/fortran --debug --regression_test

Run

./build_EcoSIM.sh --help 

for a full list of optional arguments

## using docker on mac 
1. make sure docker is installed on your machine, please see https://www.docker.com, and ask for help from whatever chatbot you have access to.

2. to turn on rocky-linux docker container, run

./run_docker.sh --fresh --rocky

where --fresh means the first time run docker, otherwise, use 

./run_docker.sh --rocky

One can also try ubuntu container. However, it seems buggy on my apple machine.

## Repository layout

- `f90src/` — Fortran source of the EcoSIM model (process modules, drivers, I/O, data types)
- `calibration_tool/` — agent-based calibration framework for EcoSIM; wraps parameter perturbation, simulation, and target extraction into a reset/step environment. See `calibration_tool/usage.html`
- `examples/` — example model inputs and ready-to-run case directories (e.g. `examples/run_dir/biocrust`), each with namelist and case-specific forcing
- `input_data/` — shared model input datasets, including PFT parameter NetCDF files, atmospheric GHG forcing, and climate inputs referenced by multiple cases
- `ecosim-agent/` — Python preprocessing and analysis bridge (git submodule): climate/soil/management data preparation, PFT parameter editing, output target extraction; canonical skills live under `ecosim-agent/.agents/skills/`
- `ecosim_knowledge/` — HTML notes documenting model science: process formulations such as canopy water potential, transpiration feedbacks, leaf respiration, and microbial complex kinetics
- `tests/` and `regression-tests/` — unit and regression test resources




