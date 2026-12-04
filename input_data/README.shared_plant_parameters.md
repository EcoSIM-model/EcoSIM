# Shared plant scalar and vector parameters

The plant trait NetCDF selected by `pft_file_in` contains independent scalar and vector
parameters shared by all PFTs. Scalars have **no dimensions**, unlike
`GROUPX(npfts)`. Shared vectors use a dedicated `shared_<name>` dimension. `InitVegPars` calls `ReadSharedPlantParameters` during
initialization, before plant-trait/cohort initialization. The reader restores
all legacy scalar/vector defaults on each call, loads available file overrides, and
then recomputes dependent quantities. Restart branches reread their selected
file; these controls are not checkpoint state.

`ReadSharedPlantParScalar` is a generic interface with real and integer
implementations. It accepts signed values and zero, real scalars and signed
NetCDF integer scalars. Scalar reads reject arrays. Strings, nonfinite values and missing/fill data
are rejected for both scalar and vector reads. Integer model parameters additionally require exact integral
values within the model integer range; fractional values are never silently
truncated. Parameter-specific constraints are separate from this generic read:
the two phenology clock normalizations must be positive, and `FSTK` must not
give a zero denominator for `FRTX`.

## Independent scalar inputs

All 73 independent module scalars formerly initialized in `InitVegPars`, plus
the two phenology normalizations, are now supported (75 fields). The EcoSIM
and shared USNe_3sites NetCDF/CDL copies explicitly contain the legacy values.
Omitting any field preserves its legacy default, so older files remain usable.
Values supplied in the file are logged as `Shared plant parameter NAME = ...`.
The input preflight applies the same shape/type/finite/integer checks.

| Field | Legacy default | Model type | Units |
| --- | ---: | --- | --- |
| `GrothStageNorm4VegetaPheno` | 2 | real | 1 |
| `GrothStageNorm4ReprodPheno` | 0.66700000000000004 | real | 1 |
| `VMXC` | 0.014999999999999999 | real | h-1 |
| `RSpecLiterFall` | 0.0028839999999999998 | real | h-1 |
| `Hours4PhyslMature` | 168 | real | h |
| `Hours4FullSenes` | 240 | real | h |
| `XFRX` | 0.025000000000000001 | real | gC |
| `XFRY` | 0.0025000000000000001 | real | h-1 |
| `FSNK` | 0.050000000000000003 | real | 1 |
| `FXFS` | 1 | real | h-1 |
| `FMYC` | 0.10000000000000001 | real | h-1 |
| `CNKI4Physiol` | 0.10000000000000001 | real | g N, g-1 C |
| `CPKI4Physiol` | 0.01 | real | g P g-1 C |
| `RmSpecPlant` | 0.01 | real | g C g-1 N h-1 |
| `TurgPSIMin4OrganExtens` | 0.10000000000000001 | real | 0.05-0.1 MPa |
| `RCMN` | 15.6 | real | s m-1 |
| `RTDPX` | 0 | real | m |
| `Root2ndTipLen4uptk` | 0.002 | real | m |
| `EMODR` | 5 | real | MPa |
| `QNTM` | 0.45000000000000001 | real | umol e- umol-1 PAR |
| `CURV` | 0.69999999999999996 | real | 1 |
| `ELEC3` | 4.5 | real | umol e- umol CO2 |
| `ELEC4` | 3 | real | umol e- umol CO2 |
| `CO2KI` | 1000 | real | uM |
| `FCMassCO2BundleSheath_node` | 0.02 | real | 1 |
| `COMP4` | 0.5 | real | uM |
| `FWCLeaf` | 6 | real | unspecified |
| `ZPLFM` | 0.33000000000000002 | real | 1 |
| `ZPGRM` | 0.75 | real | 1 |
| `resp_downreg` | 0.10000000000000001 | real | 1 |
| `k_ligmax` | 0.0050000000000000001 | real | h-1 |
| `Yld_lignif` | 0.62 | real | gC lig/gC |
| `CNKI_rubisco` | 0.01 | real | unspecified |
| `CPKI_rubisco` | 0.001 | real | unspecified |
| `RSMY_stomaCO2` | 0.0027799999999999999 | real | unspecified |
| `C4KI_pepcarboxy` | 5000000 | real | unspecified |
| `Hours4ConiferSpringDeharden` | 276.89999999999998 | real | unspecified |
| `RootElonZoneLenz` | 0.029999999999999999 | real | m |
| `kDCytoC` | 0.0082500000000000004 | real | h-1 |
| `BlkDensFineRoots` | 0.050000000000000003 | real | gC m-3 |
| `BlkDActCoarseRoots` | 0.20000000000000001 | real | gC m-3 |
| `BlkDLigCoarseRoots` | 0.23999999999999999 | real | gC m-3 |
| `FSTK` | 0.050000000000000003 | real | 1 |
| `ZSTX` | 0.001 | real | m |
| `L0_phol` | 2 | real | m |
| `SETC` | 0.01 | real | g g-1 |
| `SETN` | 0.001 | real | g g-1 |
| `SETP` | 0.0001 | real | g g-1 |
| `SLA2` | -0.33000000000000002 | real | 1 |
| `SSL2` | -0.5 | real | 1 |
| `SNL2` | -0.67000000000000004 | real | 1 |
| `CNMX` | 0.20000000000000001 | real | 1 |
| `CPMX` | 0.02 | real | 1 |
| `CNMN` | 0.050000000000000003 | real | 1 |
| `CPMN` | 0.0050000000000000001 | real | 1 |
| `EN2F` | 0.20000000000000001 | real | g N g-1 C |
| `VMXO` | 0.125 | real | g g-1 h-1 |
| `SPNDLK` | 0.01 | real | gC |
| `SPNDL` | 0.00050000000000000001 | real | h-1 |
| `CCNGR` | 0.25 | real | 1 |
| `CCNGB` | 0.00059999999999999995 | real | 1 |
| `NodulBiomCAtInfection` | 0.001 | real | gC |
| `CZKM` | 0.0025000000000000001 | real | gN |
| `CPKM` | 0.00025000000000000001 | real | gP |
| `RCCZR` | 0.056000000000000001 | real | 1 |
| `RCCYR` | 0.16700000000000001 | real | 1 |
| `RCCXR` | 0.83299999999999996 | real | 1 |
| `RCCQR` | 0.83299999999999996 | real | 1 |
| `RCCZN` | 0.16700000000000001 | real | 1 |
| `RCCYN` | 0.83299999999999996 | real | 1 |
| `RCCXN` | 0.83299999999999996 | real | 1 |
| `RCCQN` | 0.83299999999999996 | real | 1 |
| `HoursReq4LiterfalAftMature` | 960 | integer | h |
| `Days2CallFalseBreak` | 10 | integer | day |
| `Hours4FullRootSenes` | 480 | real | h |

## Derived quantities

These eleven quantities are recomputed after the independent inputs have loaded.
They remain formulas, rather than independent overrides, to preserve their
algebraic relationships. Fixed structural IDs and other remaining compile-time constants stay in code.

| Derived quantity | Formula |
| --- | --- |
| `FX2RT` (vector) | `1 - FX2SH` |
| `CURV2` | `2.0*CURV` |
| `CURV4` | `4.0*CURV` |
| `FCMassHCO3BundleSheath_node` | `1.0-FCMassCO2BundleSheath_node` |
| `FWCBundlSheath` | `0.2*FWCLeaf` |
| `FWCMesophyll` | `0.8*FWCLeaf` |
| `ZPLFD` | `1.0-ZPLFM` |
| `ZPGRD` | `1.0-ZPGRM` |
| `k_ligMM` | `0.1*VMXC` |
| `FRTX` | `1.0/(1.0-(1.0-FSTK)**2)` |
| `Aphol_ref` | `(2.*dmax-AMIN1(ZSTX,FSTK*dmax))*AMIN1(ZSTX,FSTK*dmax)` |

## Shared vectors

`ReadSharedPlantParVector` supports real and integer vectors. Its caller
supplies the actual model lower index, so a file's first element maps to index0
for zero-based model arrays and index1 for one-based model arrays. Each field
must be rank1, have the exact model length and use its own `shared_<name>`
dimension. A PFT axis is rejected even if its length happens to match. Optional
`fortran_lower_bound` metadata must match the model index; when absent, storage
order is interpreted as ascending model-index order. Integer targets reject
fractional values and overflow. Missing variables restore the full default
vector on every initialization.

Both NetCDF/CDL copies contain all23 independent vectors below, including the
two canopy snow tables. Together with75 scalars, this gives98 file-driven
shared parameters. `FX2RT` remains derived from the loaded `FX2SH`.

| Vector | Model indices | Legacy values in file order |
| --- | --- | --- |
| `FracHour4LeafoffRemob` | 0…5 | 0.75, 0.5, 0.5, 0.5, 0.5, 0.5 |
| `PART2LEAF_MIN` | 0…1 | 0.02, 0.05 |
| `PART2PETOL_MIN` | 0…1 | 0.0067, 0.0167 |
| `kDCytof` | 1…2 | 0.027, 0.00825 |
| `RCytoK` | 1…2 | 0.0001, 1e-05 |
| `RCCZ` | 0…3 | 0.167, 0.167, 0.167, 0.056 |
| `RCCY` | 0…3 | 0.333, 0.333, 0.167, 0.333 |
| `RCCX` | 0…3 | 0.417, 0.833, 0.833, 0.833 |
| `RCCQ` | 0…3 | 0.417, 0.833, 0.833, 0.833 |
| `RTSK` | 0…3 | 0.25, 1, 2, 4 |
| `FXRN` | 1…6 | 0.25, 0.125, 0.0625, 0.225, 0.075, 0.025 |
| `RateK4ShootSeaStoreNonstEXfer` | 0…3 | 0.01, 0.01, 1e-05, 5e-05 |
| `RateK4RootSeaStorNonstEXfer` | 0…3 | 0.01, 0.01, 1e-05, 5e-05 |
| `RateK4RootPhenolSenes` | 0…5 | 0.0002, 2e-05, 2e-05, 2e-05, 2e-05, 2e-05 |
| `FX2SH` | 0…1 | 0.5, 0.75 |
| `FRSV` | 0…3 | 0.025, 0.025, 0.001, 0.001 |
| `FXFY` | 0…1 | 0.025, 0.005 |
| `FXFZ` | 0…1 | 0.25, 0.05 |
| `Hours4SenesAftMature` | 0…3 | 360, 1440, 720, 720 |
| `HourReq2InitSStor4LeafOut` | 0…1 | 68.96, 276.9 |
| `GVMX` | 0…1 | 0.01, 0.0025 |
| `CanopySnowCapacityPerArea` | 0…4 | 0.0001, 0.0002, 0.0003, 0.002, 0.007 |
| `CanopySnowAreaCoeff` | 0…4 | 30, 20, 70, 40, 100 |

For example:

```cdl
dimensions:
    shared_RCCZ = 4 ;
variables:
    double RCCZ(shared_RCCZ) ;
        RCCZ:parameter_scope = "shared" ;
        RCCZ:fortran_lower_bound = 0 ;
data:
    RCCZ = 0.167, 0.167, 0.167, 0.056 ;
```

```python
editor.SharedPlantParamModify({"RCCZ": [0.167, 0.167, 0.167, 0.056]})
editor.SharedPlantParamModify({"RTSK": 1.1}, iscale=True)
```

A vector replacement requires the complete matching shape; a scalar scaling
factor can multiply the whole vector. The editor validates all requested
shapes and values before writing and stores vectors as ordered JSONL lists.
PFT copying and comparison skip these shared vectors.

## Editing shared values

Use the parameter editor's shared API for existing scalar or vector fields:

```python
editor.SharedPlantParamModify({"SLA2": -0.4, "RTDPX": 0.0,
                              "Days2CallFalseBreak": 7})
editor.SharedPlantParamModify({"GrothStageNorm4VegetaPheno": 1.5})
```

`SharedPlantParamModify` accepts signed numeric values, validates the entire
batch before writing, enforces integer storage bounds, and records
`scope: shared` in its JSONL log. Use `PlantParamModify` for PFT-indexed traits;
it rejects shared scalars to prevent an intended single-PFT edit from changing
all PFTs. PFT copying and comparison skip shared scalar/vector fields. Keep paired CDL
values synchronized when editing NetCDF inputs.

A scalar's CDL declaration has no PFT axis, for example:

```cdl
variables:
    double SLA2 ;
        SLA2:units = "1" ;
        SLA2:parameter_scope = "shared" ;
data:
    SLA2 = -0.33 ;
```

Changing a shared value affects every applicable PFT. The duration parameters
do not change `GROUPX`, `XTLI`, or the pre-floral induction rule. However,
earlier elongation can change the final leaf-node cap in indeterminate plants,
because that cap is set from current node count at elongation. The production
reader does not freeze leaf caps from any private sensitivity experiment.

Implementation: `f90src/Modelpars/PlantBGCPars.F90`. Register additional
independent scalars/vectors in `ReadSharedPlantParameters` with explicit defaults and
calls to `ReadSharedPlantParScalar` or `ReadSharedPlantParVector`. Add parameter-specific constraints there
when needed; the generic scalar reader must remain sign-independent.
