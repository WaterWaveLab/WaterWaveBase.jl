# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    domain(x)

Return the region in which the wave moves. Define this function for
your problem, solver or state. The domain gives the coordinate limits
or lengths and the physical constants.

```jldoctest
using WaterWaveBase
struct Channel end
WaterWaveBase.domain(::Channel) = PeriodicBoxDomain(12, 64)
domain(Channel()).lengths

# output
(12.0,)
```
"""
domain(x) = throw(NotImplementedError(:domain, typeof(x)))

"""
    bathymetry(x)
    bathymetry(x, coords...)

Return the still-water depth `d` in metres over the domain or at the given
coordinates. The bed is at `z = −d`, so depth is positive in water. Define
the forms your solver supports. Here the bed rises one metre in ten.

```jldoctest
using WaterWaveBase
struct Beach end
WaterWaveBase.bathymetry(::Beach, x) = 3 - x/10
bathymetry(Beach(), 20)

# output
1.0
```
"""
bathymetry(x, args...) = throw(NotImplementedError(:bathymetry, typeof(x)))

"""
    surface_nodes(problem, state)
    surface_nodes(state)

Return the physical coordinates of the free surface in metres, with
`z` positive upwards. Define either form in your solver and call the first,
which falls back on the second. In one horizontal dimension return `(x, z)`,
in the order that follows the surface even where it folds back. In two
return three arrays `(x, y, z)` of one shape.

```jldoctest
using WaterWaveBase
struct Crest end
WaterWaveBase.surface_nodes(::Crest, s) = (s.x, s.z)
surface_nodes(Crest(), (x = [0, 2, 1], z = [0, 1, 2]))

# output
([0, 2, 1], [0, 1, 2])
```
"""
surface_nodes(x) = throw(NotImplementedError(:surface_nodes, typeof(x)))
surface_nodes(problem, state) = surface_nodes(state)

"""
    surface_elevation(problem, state)
    surface_elevation(state)

Return the surface elevation `η` in metres, positive above still water. Define
either form in your solver and call the first, which falls back on the second.
On the grid of a rectangle `x` runs along the first axis and `y` along the
second, so that `size(η) == domain(problem).sizes`. Throw
`OverturningSurfaceError()` when several heights occur at one position.
Use `surface_nodes` to see the whole crest.

```jldoctest
using WaterWaveBase
struct Gauge
    η::Float64
end
WaterWaveBase.surface_elevation(s::Gauge) = s.η
surface_elevation(Gauge(-0.2))

# output
-0.2
```
"""
surface_elevation(x) = throw(NotImplementedError(:surface_elevation, typeof(x)))
surface_elevation(problem, state) = surface_elevation(state)

"""
    surface_potential(problem, state)
    surface_potential(state)

Return the velocity potential `ψ` at the free surface in m²/s, the canonical
conjugate variable to surface elevation in [Zakharov (1968)](@cite:Zakharov1968),
p. 190, and [Lannes (2013)](@cite:Lannes2013), pp. 4–5. The gradient of the
full potential in the fluid gives velocity. Its zero is arbitrary. Define
either form if the solver computes a potential and call the first, which falls
back on the second.

```jldoctest
using WaterWaveBase
struct Tank end
WaterWaveBase.surface_potential(::Tank, s) = s.ψ
extrema(surface_potential(Tank(), (ψ = [-1.0, 1.0],)))

# output
(-1.0, 1.0)
```
"""
surface_potential(x) = throw(NotImplementedError(:surface_potential, typeof(x)))
surface_potential(problem, state) = surface_potential(state)

"""
    normal_velocity(problem, state)

Return the component of the surface velocity along the outward unit
normal in m/s, positive out of the water. This applies to graphs and
parametric surfaces, even at an overturning crest. On a graph the
horizontal velocity `u` and upward velocity `w` give
`(w − u⋅∇η) / √(1 + |∇η|²)`. Multiply by `√(1 + |∇η|²)` to obtain
the flux per horizontal area returned by `dirichlet_neumann`.

```jldoctest
using WaterWaveBase
struct Slope end
WaterWaveBase.normal_velocity(::Slope, s) = (s.w - s.u * s.slope) / hypot(1, s.slope)
normal_velocity(Slope(), (u = 2.0, w = 0.25, slope = 0.75))

# output
-1.0
```
"""
normal_velocity(problem, state) = throw(NotImplementedError(:normal_velocity, typeof(problem)))

"""
    dirichlet_neumann(problem, state)

Return the surface flux per unit horizontal area in m/s for a graph.
For horizontal velocity `u` and upward velocity `w`, the kinematic condition
gives `w − u⋅∇η = ∂η/∂t`. This is `normal_velocity` multiplied by
`√(1 + |∇η|²)`. With a fixed bed and homogeneous impermeability conditions
the flux equals `G(η)ψ` for surface potential `ψ`, see
[Craig and Sulem (1993)](@cite:Craig1993), pp. 74–75, Eqs. (2.4)–(2.5), and
[Lannes (2013)](@cite:Lannes2013), pp. 4–5. A moving bed contributes
an additional flux even at zero potential. For a folded surface use
`normal_velocity` at the surface nodes instead.

```jldoctest
using WaterWaveBase
struct Slope end
WaterWaveBase.dirichlet_neumann(::Slope, s) = s.w - s.u * s.slope
dirichlet_neumann(Slope(), (u = 2.0, w = 0.25, slope = 0.75))

# output
-1.25
```
"""
dirichlet_neumann(problem, state) = throw(NotImplementedError(:dirichlet_neumann, typeof(problem)))

"""
    subsurface_kinematics(problem, state, points)

Return velocity in m/s, acceleration in m/s² and dynamic pressure in Pa
at each point `(x, z)` or `(x, y, z)` inside the fluid. The vectors have as
many components as the point. Define this function in your solver.
Vertical components are positive upwards and positive dynamic pressure
means an excess over hydrostatic pressure. Here the current is uniform.

```jldoctest
using WaterWaveBase
struct Current end
WaterWaveBase.subsurface_kinematics(::Current, u, points) =
    [(velocity = (u, 0), acceleration = (0, 0), pressure = 0) for point in points]
only(subsurface_kinematics(Current(), 2, [(0, -1)])).velocity

# output
(2, 0)
```
"""
subsurface_kinematics(problem, state, points) = throw(NotImplementedError(:subsurface_kinematics, typeof(problem)))

"""
    subsurface_velocity(problem, state, points)

Return the fluid velocity at each interior point in the order given.
Define this for your solver. Use m/s along the coordinate axes with the
vertical component positive upwards. Here the current runs to the left.

```jldoctest
using WaterWaveBase
struct Current end
WaterWaveBase.subsurface_velocity(::Current, u, points) = fill((u, 0), length(points))
only(subsurface_velocity(Current(), -2, [(0, -1)]))

# output
(-2, 0)
```
"""
subsurface_velocity(problem, state, points) = throw(NotImplementedError(:subsurface_velocity, typeof(problem)))

"""
    volume(problem, state)

Return the total volume of water, `∫ (d + η) dx` over the horizontal
domain, in m³ or m² per unit width in a vertical section. The depth
`d` is measured below still water. Use `excess_volume` to measure the
signed departure from still water. Here each cell is two metres wide.

```jldoctest
using WaterWaveBase
struct Channel
    d::Float64
end
WaterWaveBase.volume(p::Channel, η) = 2 * sum(p.d .+ η)
volume(Channel(3), [0.25, -0.5])

# output
11.5
```
"""
volume(problem, state) = throw(NotImplementedError(:volume, typeof(problem)))

"""
    excess_volume(problem, state)

Return the signed integral `∫ η dx` over the horizontal domain in m³
or m² per unit width in a vertical section. A depression contributes
negatively. The same definition applies in a basin and on a periodic
grid, even when the total `volume` is infinite. Here each cell is two
metres wide.

```jldoctest
using WaterWaveBase
struct Channel end
WaterWaveBase.excess_volume(::Channel, η) = 2 * sum(η)
excess_volume(Channel(), [0.25, -0.5])

# output
-0.5
```
"""
excess_volume(problem, state) = throw(NotImplementedError(:excess_volume, typeof(problem)))

"""
    kinetic_energy(problem, state)

Return the nonnegative energy of motion in joules, or J/m per unit
width. Define this function for your solver and state any scaling by
density. Here the entire mass moves with one velocity.

```jldoctest
using WaterWaveBase
struct Current
    mass::Float64
end
WaterWaveBase.kinetic_energy(p::Current, u) = p.mass * u^2 / 2
kinetic_energy(Current(4), -2.0)

# output
8.0
```
"""
kinetic_energy(problem, state) = throw(NotImplementedError(:kinetic_energy, typeof(problem)))

"""
    potential_energy(problem, state)

Return gravitational energy and any surface energy in joules, or J/m
per unit width. Define this function and specify the reference level and
any scaling by density. For a graph over a flat bed the gravitational
wave energy relative to still water is nonnegative. Here each sample
represents one square metre of fresh water.

```jldoctest
using WaterWaveBase
struct Tank end
WaterWaveBase.potential_energy(::Tank, η) = 1000 * standard_gravity() * sum(abs2, η) / 2
potential_energy(Tank(), [0.1, -0.1]) ≈ 98.0665

# output
true
```
"""
potential_energy(problem, state) = throw(NotImplementedError(:potential_energy, typeof(problem)))

"""
    energy(problem, state)

Return the Hamiltonian `ℋ`, the sum of kinetic and potential energy in the
whole domain (see [Zakharov (1968)](@cite:Zakharov1968), p. 190, Eq. (1.6),
and [Lannes (2013)](@cite:Lannes2013), p. 5). Call its average over the area
`mean_energy` in your own results. Define those two functions or supply
`energy` directly. The sum uses the solver's energy units (typically J or J/m)
and potential energy zero. Here the two fields are measured in units with
`g = ρ = 1`.

```jldoctest
using WaterWaveBase
struct Mode end
WaterWaveBase.kinetic_energy(::Mode, s) = s.ψ^2 / 2
WaterWaveBase.potential_energy(::Mode, s) = s.η^2 / 2
energy(Mode(), (η = 3, ψ = -4))

# output
12.5
```
"""
@inline energy(problem, state) = kinetic_energy(problem, state) + potential_energy(problem, state)

"""
    momentum(problem, state)

Return horizontal momentum or impulse, positive along each horizontal
axis: a number in kg/s per unit width in one horizontal dimension and the
pair `(P_x, P_y)` in kg m/s in two. For a periodic potential flow over a flat
bed `P_x = ρ ∫ η ψ_x dX`, with the surface potential `ψ` of
[Zakharov (1968)](@cite:Zakharov1968), p. 190, and
[Lannes (2013)](@cite:Lannes2013), pp. 4–5. Define this for solvers with
horizontal translation symmetry and state any scaling by density.

```jldoctest
using WaterWaveBase
struct Current
    mass::Float64
end
WaterWaveBase.momentum(p::Current, u) = p.mass .* u
momentum(Current(2), (-1, 3))

# output
(-2.0, 6.0)
```
"""
momentum(problem, state) = throw(NotImplementedError(:momentum, typeof(problem)))

"""
    diagnostics(problem, state)

Return the solver's measurements at this instant as a named tuple or
an `AbstractWaveDiagnostics` value. Define this function and give the
units of each measurement. Here the crest height is in metres above
still water.

```jldoctest
using WaterWaveBase
struct Tank end
WaterWaveBase.diagnostics(::Tank, η) = (crest = maximum(η), trough = minimum(η))
diagnostics(Tank(), [-0.2, 0.3]).crest

# output
0.3
```
"""
diagnostics(problem, state) = throw(NotImplementedError(:diagnostics, typeof(problem)))

"""
    step!(state, stepper, dt; kwargs...)

Advance `state` in place by one step of `dt` seconds, forward when `dt` is
positive. The `stepper` holds the equation, the method and often the clock.
The library that provides it adds its own help to this one.

An author defines the step for a new type of stepper. Here an exact rotation
advances a mode of angular frequency `ω` in rad/s and returns its amplitude in
the same container.

```jldoctest
using WaterWaveBase
struct Rotation
    ω::Float64
end
WaterWaveBase.step!(s, r::Rotation, dt) = (s[] *= cis(-r.ω * dt); s)
step!(Ref(1.0 + 0.0im), Rotation(2.0), π/4)[] ≈ -im

# output
true
```
"""
step!(state, stepper, dt; kwargs...) = throw(NotImplementedError(:step!, typeof(stepper)))

"""
    evolve!(state, problem, tspan; kwargs...)

Advance the state in place over a time interval in seconds. The library that
provides the problem adds its own help to this one, with the intervals and the
options that it takes and what it returns.

An author defines the function for a new type of problem. Here the phase
decreases by one radian per second and the result is the updated state.

```jldoctest
using WaterWaveBase
struct Mode end
WaterWaveBase.evolve!(s, ::Mode, times) = (s[] *= cis(first(times) - last(times)); s)
evolve!(Ref(1.0 + 0.0im), Mode(), (1, 1 + π))[] ≈ -1

# output
true
```
"""
evolve!(state, problem, tspan; kwargs...) = throw(NotImplementedError(:evolve!, typeof(problem)))

"""
    reverse_flow!(state, problem)

Reverse the motion in place, so that a second run of the same duration
leads back to the reversed start. Define this for a reversible solver. Where
the state holds a velocity in m/s or a potential in m²/s, change its sign
and leave the surface alone. A wave that travels one way only, as in the
Korteweg–de Vries equation of [Korteweg and de Vries (1895)](@cite:Korteweg1895),
p. 428, is mirrored at the first point of its grid, which conjugates its
Fourier coefficients. A complex wave envelope, as in
[Zakharov (1968)](@cite:Zakharov1968), p. 192, and
[Hasimoto and Ono (1972)](@cite:Hasimoto1972), p. 807, is conjugated itself.
The solver specifies the return value, here the updated state.

```jldoctest
using WaterWaveBase
struct Tank end
WaterWaveBase.reverse_flow!(s, ::Tank) = (s.ψ .*= -1; s)
only(reverse_flow!((η = [1], ψ = [-2]), Tank()).ψ)

# output
2
```
"""
reverse_flow!(state, problem) = throw(NotImplementedError(:reverse_flow!, typeof(problem)))

"""
    time_reversal_check(state, problem, duration; kwargs...)

Return the discrepancy after two forward runs of the same positive
duration in seconds, reversing the flow between runs. Reverse again
before comparing velocities. Define the measure and its units in your
solver. Here it is the absolute error in position in metres for a
particle moving at constant velocity.

```jldoctest
using WaterWaveBase
struct Drift end
function WaterWaveBase.time_reversal_check(s, ::Drift, t)
    x = s.x + t * s.u
    return abs((x - t * s.u) - s.x)
end
time_reversal_check((x = 1, u = 2), Drift(), 3)

# output
0
```
"""
time_reversal_check(state, problem, duration; kwargs...) =
    throw(NotImplementedError(:time_reversal_check, typeof(problem)))

"""
    capabilities(x)

Return a `SolverCapabilities` record describing the motions and conservation laws a solver or problem supports.

```jldoctest
using WaterWaveBase
struct Tank end
WaterWaveBase.capabilities(::Tank) = SolverCapabilities(
    horizontal_dimension = 1, domain_type = BoundedBasinDomain, surface = ParametricSurface(), overturning = true)
capabilities(Tank()).overturning

# output
true
```
"""
capabilities(x) = throw(NotImplementedError(:capabilities, typeof(x)))

"""
    conserved_quantities(problem, state)

Return a named tuple of conserved quantities at this instant. Define
this for your solver with numbers or vectors in the problem's units.
Include energy and momentum when `capabilities` says they are conserved.
Return `NamedTuple()` if none are conserved. Here a periodic wave has
signed excess volume in m² per unit width for a spacing of one metre.

```jldoctest
using WaterWaveBase
struct Channel end
WaterWaveBase.conserved_quantities(::Channel, η) = (excess_volume = sum(η),)
conserved_quantities(Channel(), [0.25, -0.25]).excess_volume

# output
0.0
```
"""
conserved_quantities(problem, state) =
    throw(NotImplementedError(:conserved_quantities, typeof(problem)))
