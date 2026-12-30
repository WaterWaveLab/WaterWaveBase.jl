# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WaterWaveBase

Describe a water wave and ask different solvers the same questions. Start
with a domain such as `PeriodicBoxDomain`. Use `linear_dispersion` to find
the frequency of a small wave, `surface_elevation` to locate its crests and
`energy` to follow the Hamiltonian ℋ. A solver supplies the wave and the
methods that read or advance it.

The vertical coordinate `z` points up. Still water lies at `z = 0`, the bed
at `z = −d` and the surface at `z = η`. The still-water depth `d` is positive
in water and may be infinite. The total depth is `H = d + η`. The potential
at the surface is `ψ`. Use consistent units throughout, for example metres,
seconds and kilograms. On a periodic grid of `N` points the Fourier
coefficients are `fft(u)/N`, so the zeroth coefficient is the mean.

# A solver for one standing wave

Take deep water with unit gravity and density and one wavelength of length
`2π`. The linear solution has `η = a cos(x)` and `ψ = b cos(x)`, with
`a′ = b` and `b′ = −a`. One step rotates the number `a + ib` through
`−dt`. After a quarter period all the energy is kinetic. The integral
of the elevation vanishes over a wavelength. The total water volume
is infinite because the depth is infinite.

```jldoctest
using WaterWaveBase
import WaterWaveBase as W
struct Wave end
W.domain(::Wave) = PeriodicBoxDomain(2π, 8)
grid(p::Wave) = (0:7) .* (domain(p).lengths[1] / 8)
W.surface_elevation(p::Wave, s) = real(s[]) .* cos.(grid(p))
W.surface_potential(p::Wave, s) = imag(s[]) .* cos.(grid(p))
W.excess_volume(::Wave, s) = 0.0
W.volume(::Wave, s) = Inf
W.kinetic_energy(::Wave, s) = π * imag(s[])^2 / 2
W.potential_energy(::Wave, s) = π * real(s[])^2 / 2
W.step!(s, ::Wave, dt) = (s[] *= cis(-dt); s)
W.evolve!(s, p::Wave, duration) = step!(s, p, duration)
p, s = Wave(), Ref(0.01 + 0.0im)
initial = energy(p, s)
evolve!(s, p, π/2)
kinetic_energy(p, s) ≈ initial && maximum(abs, surface_elevation(p, s)) < 1e-16

# output
true
```
"""
module WaterWaveBase

export standard_gravity, fresh_water_density, seawater_density, water_surface_tension
export linear_dispersion, wavenumber, phase_speed, group_speed, wave_regime, check_regime

export AbstractWaveDomain, AbstractWaveProblem, AbstractWaveState, AbstractWaveDiagnostics
export PeriodicBoxDomain, BoundedBasinDomain, CoastalGridDomain
export SurfaceRepresentation, GraphSurface, ParametricSurface, EnvelopeSurface
export horizontal_dimension, surface_representation
export SolverCapabilities

export NotImplementedError, OverturningSurfaceError, RegimeValidityError

export domain, bathymetry, surface_nodes, surface_elevation, surface_potential
export normal_velocity, dirichlet_neumann, subsurface_kinematics, subsurface_velocity
export conserved_quantities, volume, excess_volume, kinetic_energy, potential_energy, energy, momentum, diagnostics
export step!, evolve!, reverse_flow!, time_reversal_check, capabilities

export INTERCHANGE_SCHEMA_VERSION
export HDF5_SCHEMA, CF_NETCDF_SCHEMA, MESH_EXPORT_SCHEMA, VTU_SCHEMA, MULTIBLOCK_HDF5_SCHEMA
export is_supported_mesh_format, is_supported_vtu_cell, vtu_cell_code

export AbstractSymmetry, ContinuousSymmetry, DiscreteSymmetry
export Translation1D, Translation2D, PhaseRotation, GalileanBoost
export SpatialReflection, ShiftReflect, TimeReversal
export symmetry_dimension, symmetry_order, is_reversing
export symmetries, apply_symmetry, symmetry_generator

export residual, jacobian_action, adjoint_action, taylor_jet

export binomial_capacity, CheckpointingPlan, CheckpointAction, checkpoint_schedule

export unit_roundoff, accumulator_precision, conditioning_error_bound, required_precision_bits
export spectral_tail_ratio
export PrecisionPolicy, PrecisionVerdict, assess_precision, escalate_precision

export AbstractBreakingCriterion, AbstractBreakingModel
export BarthelemyBannerCriterion, DAlessandroCriterion, KazoleaRicchiutoCriterion
export breaking_model, breaking_criterion, breaking_onset, zone_froude

include("conventions.jl")
include("regime.jl")
include("traits.jl")
include("verbs.jl")
include("symmetries.jl")
include("operators.jl")
include("checkpointing.jl")
include("precision.jl")
include("breaking.jl")
include("interchange.jl")
include("show.jl")

end
