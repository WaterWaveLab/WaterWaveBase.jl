<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names for fields

Read surface geometry and fluid velocity, then compute volume, energy and momentum. The surface-potential, Dirichlet–Neumann and Hamiltonian conventions follow [Zakharov1968](@cite), [Craig1993](@cite) and [Lannes2013](@cite).

## Representation

```@docs
SurfaceRepresentation
GraphSurface
ParametricSurface
EnvelopeSurface
surface_representation
OverturningSurfaceError
```

## Surface and interior

```@docs
surface_nodes
surface_elevation
surface_potential
normal_velocity
dirichlet_neumann
subsurface_kinematics
subsurface_velocity
```

## Water, energy and momentum

```@docs
volume
excess_volume
kinetic_energy
potential_energy
energy
momentum
```
