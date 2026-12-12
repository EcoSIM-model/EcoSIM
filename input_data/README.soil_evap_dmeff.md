# Soil evaporation moisture heterogeneity

The optional soil-grid NetCDF variable `soil_evap_dmeff(ntopou)` supplies a
dimensionless, nonnegative amplitude for each topographic unit. The reader
assigns it to `DMeff_col(NY,NX)` for every cell within that unit's
`NH1:NH2, NV1:NV2` bounds. It is a column parameter, not a soil-layer profile.

Example CDL declaration and data for one topographic unit:

```cdl
double soil_evap_dmeff(ntopou) ;
    soil_evap_dmeff:units = "1" ;
    soil_evap_dmeff:long_name = "Soil evaporation effective-moisture heterogeneity amplitude" ;
// In the data section:
soil_evap_dmeff = 0.5 ;
```

The standalone model reads this parameter only from the soil grid; it is no
longer a namelist option. When the grid variable is absent, it retains the
default zero. Values must be finite and
nonnegative, without missing/fill entries or packed scale/offset storage.
Values are normally below one, but the existing treatment permits larger
experimental amplitudes and bounds the resulting moisture factor at zero.
`ReadSoilEvapDMeff` reads raw numeric values without inspecting attributes;
the case preflight checks declared missing values and unsupported packing.

The namelist reader neither configures nor writes `DMeff_col`. Allocation seeds
safe initial values for standalone and coupled callers. On each grid read,
`readTopoNC` resets the column array to `DMeff_initial` (default zero), then
applies each topographic unit's resolved value. Coupled callers can provide a
programmatic initial value; standalone input comes from the soil grid.
Old namelists specifying this option must move the value to their grid file.

The unchanged resistance-only calculation uses physical liquid saturation
`S = clamp(theta_liquid / porosity, 0, 1)`. For `S > 0.6`, it evaluates
`f = max(0, 1 - DMeff_col*S*(1-S))` and supplies `f*theta_liquid` to soil
resistance. At or below the cutoff, `f=1`. This does not alter water storage,
air-filled porosity, litter resistance, or the liquid/ice mass partition.

`ecosim.setup` records the resolved `DMeff_col` minimum/maximum over active
cells after grid reading, excluding halo padding.
The parameter is reread from the selected
grid at initialization, including restart runs; it is not a prognostic state.
