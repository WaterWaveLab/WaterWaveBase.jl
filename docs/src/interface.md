<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names for solvers

Define a problem, advance its state and identify the data needed to exchange it with another solver. Regime checks and unstructured-grid interchange follow [Holthuijsen2007](@cite) and [Schroeder2000](@cite).

## Problems and results

```@docs
AbstractWaveProblem
AbstractWaveState
AbstractWaveDiagnostics
SolverCapabilities
capabilities
diagnostics
conserved_quantities
NotImplementedError
check_regime
RegimeValidityError
```

## Advance and reverse

```@docs
step!
evolve!
reverse_flow!
time_reversal_check
```

## Schema descriptions

```@docs
INTERCHANGE_SCHEMA_VERSION
HDF5_SCHEMA
MULTIBLOCK_HDF5_SCHEMA
CF_NETCDF_SCHEMA
MESH_EXPORT_SCHEMA
is_supported_mesh_format
VTU_SCHEMA
is_supported_vtu_cell
vtu_cell_code
```
