<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names for domains

Choose a domain and look up the calls for gravity, density, surface tension and wave speeds. The dispersion relations and regime classifications follow [Whitham1974](@cite), [Dean1991](@cite), [Ursell1953](@cite) and [Lannes2013](@cite).

## Overview

```@docs
WaterWaveBase.WaterWaveBase
```

## Constants and speeds

```@docs
standard_gravity
fresh_water_density
seawater_density
water_surface_tension
linear_dispersion
wavenumber
phase_speed
group_speed
wave_regime
```

## Geometry

```@docs
AbstractWaveDomain
PeriodicBoxDomain
BoundedBasinDomain
CoastalGridDomain
horizontal_dimension
domain
bathymetry
```
