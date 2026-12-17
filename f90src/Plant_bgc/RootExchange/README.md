# Conservative root water exchange

`RootWaterExchange` is an optional CMake library for soil solvers and coupling
experiments. It has no dependency on the alternative Richards solver. Production
WATSUB and ATS drivers retain their existing calls and water updates.

## Canopy handoff

Call `PlantHydraulicsWithRoots` from `PlantHydraulicMod` **instead of**, not after,
the ordinary hourly plant hydraulic call. Its optional `snapshots` output has
horizontal bounds `(NVN:NVS,NHW:NHE)`. Each `RootHydraulicSnapshot` owns:

- `flux(root_type,layer,PFT)`: accepted rates into soil, in m3/cell/h. Uptake is
  negative and release is positive.
- `conductance(root_type,layer,PFT)`: inverse accepted soil-plus-root resistance,
  in m3/cell/h/MPa. Nonzero accepted pathways are retained, including mycorrhizae.
- `share(root_type,layer,PFT)`: root-carbon fractions of shared layer water/space.
- `minimum(layer)`: protected air-dry liquid water, in m3/cell.
- `consistent`: layer exchange agrees with the canopy water balance.

`RootWaterUptake` in `UptakesMod` can also return this optional snapshot directly.
The existing `PlantHydraulicModel` signature is preserved. Neither interface
changes production behavior when no snapshot is requested. Snapshot arrays are
caller-owned working data; this patch adds no history or restart fields.

## Minimal consumer

```fortran
use RootHydraulicDataMod, only: RootHydraulicSnapshot
use RootWaterExchangeMod, only: SemiImplicitRootExchange,RootTrial,StartRootBudget
use RootExchangeStatusMod, only: RootExchangeOK

type(SemiImplicitRootExchange) :: roots
type(RootTrial) :: candidate
! snapshot comes from the accepted canopy solve on this same fixed mesh.
call StartRootBudget(roots%budget,snapshot,pressure_reference,osmotic,status)
if (status /= RootExchangeOK) return

! water_initial and water_full are fixed beginning-of-step inventories [m3].
call roots%evaluate(pressure_trial+osmotic,water_initial,water_full,dt,first, &
                    candidate,root_source,status)
! Check status and all coupled residuals before committing.
! Retry or discard: do not commit. Repeat evaluate with the same budget.
! Accept once:
call roots%commit(candidate,dt)
```

The code above is an interface sketch: the owning driver must supply all arrays
and guard commit behind successful joint acceptance. `first` is the 1-based
location of this column in a packed domain vector; local evaluation arrays still
begin at layer 1. Pressure and osmotic potential are in MPa, `dt` is in hours,
and `root_source` is an already integrated signed volume in m3/cell. Do not
multiply it by `dt` again or include roots in another source term.

The snapshot begins at EcoSIM's NU and ends at NK. The packed soil column may
extend deeper; those cells receive zero root transfer. Keep the grid fixed for
the saved hour. Use the same budget object through all substeps, and initialize
a fresh budget with each new accepted hourly canopy solve. Never run the canopy
solve a second time merely to obtain its snapshot.

`RootWaterExchange` is the abstract base type. `NoRootExchange` supplies zero
root water, `PrescribedRootExchange` preserves the accepted layer allocation,
and `SemiImplicitRootExchange` permits conservative pressure redistribution.
All implement the same evaluate/commit interface. Link the CMake target
`RootWaterExchange`; its public include paths expose the four module files.

## Frozen and constrained derivatives

The local unconstrained rate has frozen slope `dq/dp = -G`, where `q` is signed
into soil. This neglects pressure-dependent resistance and differentiation of
the canopy iteration. The saved coefficient is not a complete canopy Jacobian.

For each PFT, uptake and release have separate gross budgets. With sign `s=-1`
for uptake and `s=+1` for release, the allocation computes

```text
w_i = dt * G_i
x_i = clip(dt * abs(q_i) + w_i * (lambda - s * delta_psi_i), 0, limit_i)
sum(x_i) = dt * sum(abs(q_i))
Q_i = s * x_i
```

`delta_psi` is relative to the hourly pressure-plus-osmosis reference. Fixed
heights cancel. Root shares bound uptake by beginning-of-step liquid above the
minimum and release by unfilled space. Inactive pathways remain inactive;
accepted directions cannot reverse. The final substep uses the remaining gross
budgets, correcting accumulated roundoff.

For a fixed active set the integrated signed derivative is `dQ/dp=-B`, with
`B=diag(w)-w*w^T/sum(w)`. Free weights are aggregated by layer, separately for
each PFT/direction. Binding pathways have zero weight. With fewer than two free
layers, the layer derivative is zero. For a soil residual that subtracts root
sources, the root contribution to its Jacobian is **+B**.

`RootPressureProduct(candidate,y,x)` adds `B*x` to the caller's packed vector
`y`; without `x` it adds the diagonal of B. The caller initializes `y` as needed
and supplies vectors covering `first:first+nlayer-1`. The routine handles an
empty trial as zero. This matrix-free operation preserves total exchange and
has a common-pressure null mode; it supplies no absolute pressure datum.

## Acceptance, failure and scope

`evaluate` never changes the budget. `commit` is an acceptance operation, not a
validator: call it exactly once for the final successful candidate. It updates
`budget%last`, `budget%applied` and `budget%elapsed`. The canopy already accounts
for the hourly totals; committing the soil allocation must not update canopy
storage a second time. Check and synchronize all columns and surface processes
before committing any root budgets.

Return codes are `RootExchangeOK=0`, `RootExchangeInvalid=1`, and
`RootExchangeInfeasible=5`. An inconsistent snapshot, invalid dimensions or an
exhausted hour is invalid. A target that cannot fit the water/space bounds is
infeasible. The caller owns timestep retry and canopy rollback/recalculation;
this library never silently reduces canopy demand.

This patch provides water allocation and its derivative. It does not activate
new production physics, change surface timesteps, or reconcile root donor heat
and layer-specific chemical uptake. Those consumers must use accepted layer
transfers when integrated. Small substeps do not restore physiological feedback
omitted by freezing conductance through the hour.

## Validation

`RootWaterExchangeTest.x` checks central finite-difference derivatives, gross
uptake/release conservation, shared water/space limits, PFT competition, common
pressure shifts, infeasible allocations, unequal accepted steps, discarded
trials, exhausted budgets, unrooted layers and single-free-layer derivatives.
`RootUptakeSplitTest.x` exercises the optional snapshot through the plant API.

```sh
ctest --test-dir build/<configuration> -R 'root_water_(exchange|chemical)' --output-on-failure
```

The kernel tests require no retention curve or soil flow solver. Legacy-output
comparison and a separate ATS build/coupling validation are distinct from these
allocation checks; a successful standalone build is not proof of coupled ATS
runtime behavior or scientific accuracy of the frozen-conductance approximation.
