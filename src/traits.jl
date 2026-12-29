# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    AbstractWaveDomain{D, T}

Use this type for the region occupied by a wave. The integer `D` counts
horizontal coordinates in every domain. A vertical section has `D = 1`
and a three-dimensional flow has `D = 2`. The floating-point type `T`
holds the coordinates.

```jldoctest
using WaterWaveBase
PeriodicBoxDomain(4f0, 16) isa AbstractWaveDomain{1, Float32}

# output
true
```
"""
abstract type AbstractWaveDomain{D, T <: AbstractFloat} end

"""
    AbstractWaveProblem{D, T}

Use this type for a solver's equations and fixed data. Match the horizontal dimension
`D` and floating-point type `T` of the domain. Define `domain` for the problem.

```jldoctest
using WaterWaveBase
struct Tank <: AbstractWaveProblem{2, Float64} end
horizontal_dimension(Tank())

# output
2
```
"""
abstract type AbstractWaveProblem{D, T <: AbstractFloat} end

"""
    AbstractWaveState{D, T}

Use this type for the fields at one instant. Match the horizontal dimension `D` and
floating-point type `T` of the problem. Here the state holds one elevation
in metres, positive above still water.

```jldoctest
using WaterWaveBase
struct Gauge <: AbstractWaveState{1, Float64}
    η::Float64
end
Gauge(-0.1).η

# output
-0.1
```
"""
abstract type AbstractWaveState{D, T <: AbstractFloat} end

"""
    AbstractWaveDiagnostics{T}

Use this type for measurements returned by `diagnostics` with floating-point
type `T`. Here the measurement is the highest elevation in metres.

```jldoctest
using WaterWaveBase
struct Crest <: AbstractWaveDiagnostics{Float32}
    height::Float32
end
eltype(Crest)

# output
Float32
```
"""
abstract type AbstractWaveDiagnostics{T <: AbstractFloat} end

"""
    SurfaceRepresentation

Describe how a solver records its surface. A solver can store one elevation
per point, a moving set of nodes or a complex wave envelope. Ask
`surface_representation` which description it uses.

```jldoctest
using WaterWaveBase
GraphSurface() isa SurfaceRepresentation

# output
true
```
"""
abstract type SurfaceRepresentation end

"""
    GraphSurface()

Return the description of a surface with one elevation `z = η` at each
horizontal point, positive above still water. A graph cannot describe an
overturning crest.

```jldoctest
using WaterWaveBase
surface_representation(PeriodicBoxDomain(4, 16)) == GraphSurface()

# output
true
```
"""
struct GraphSurface <: SurfaceRepresentation end

"""
    ParametricSurface()

Return the description of a curve or sheet given by the positions of
its nodes. Several nodes may have the same horizontal position. Use
`surface_nodes` even when the crest folds over.

```jldoctest
using WaterWaveBase
tank = BoundedBasinDomain(((0, 4), (-1, 1)); depth = 1)
surface_representation(tank) == ParametricSurface()

# output
true
```
"""
struct ParametricSurface <: SurfaceRepresentation end

"""
    EnvelopeSurface()

Return the description of a complex amplitude that varies along a wave
train, as in the nonlinear Schrödinger envelope equations of
[Zakharov (1968)](@cite:Zakharov1968), p. 192, and
[Hasimoto and Ono (1972)](@cite:Hasimoto1972), p. 807. The solver specifies
the carrier wave and how to recover elevation from the amplitude and phase.

```jldoctest
using WaterWaveBase
struct Train end
WaterWaveBase.surface_representation(::Train) = EnvelopeSurface()
surface_representation(Train()) isa EnvelopeSurface

# output
true
```
"""
struct EnvelopeSurface <: SurfaceRepresentation end

const WaveObject{D} = Union{AbstractWaveDomain{D}, AbstractWaveProblem{D}, AbstractWaveState{D}}

"""
    horizontal_dimension(x)

Count the horizontal coordinates of a domain, problem or state, or of its
type. A vertical section has one and a three-dimensional flow has two.
A basin also stores limits for the vertical coordinate `z`.

```jldoctest
using WaterWaveBase
box = PeriodicBoxDomain((8, 4), (64, 32))
tank = BoundedBasinDomain(((0, 8), (-2, 1)); depth = 2)
horizontal_dimension(box), horizontal_dimension(typeof(tank))

# output
(2, 1)
```
"""
horizontal_dimension(::Type{<:WaveObject{D}}) where {D} = D
horizontal_dimension(x::WaveObject) = horizontal_dimension(typeof(x))

@inline Base.eltype(::Type{<:AbstractWaveDomain{D, T}}) where {D, T} = T
@inline Base.eltype(::Type{<:AbstractWaveProblem{D, T}}) where {D, T} = T
@inline Base.eltype(::Type{<:AbstractWaveState{D, T}}) where {D, T} = T
@inline Base.eltype(::Type{<:AbstractWaveDiagnostics{T}}) where {T} = T

# Two nearby limits can become equal in the type T, so compare them before and after the conversion.
function increasing(T, bounds)
    limits = map(b -> (T(b[1]), T(b[2])), bounds)
    ordered(b) = isfinite(b[1]) && isfinite(b[2]) && b[1] < b[2]
    all(ordered, bounds) && all(ordered, limits) ||
        throw(ArgumentError("Got bounds = $bounds. Give finite pairs (lower, upper) with lower < upper in $T."))
    return limits
end

bounds_type(bounds) = promote_type(map(b -> promote_type(typeof(b[1]), typeof(b[2])), bounds)...)

function whole_number(name, n, least)
    n isa Bool && throw(ArgumentError(
        lazy"Got $name = $n (Bool). Give a whole number from $least to $(typemax(Int))."))
    least <= n <= typemax(Int) ||
        throw(ArgumentError("Got $name = $n. Give a whole number from $least to $(typemax(Int))."))
    return Int(n)
end

# Choose the precision before evaluating the default gravity.
function fluid(T0, gravity, density, default_density)
    T = promote_type(T0, typeof(something(gravity, 1)), typeof(something(density, 1)))
    return T, @something(gravity, standard_gravity(T)), @something(density, default_density(T))
end

"""
    PeriodicBoxDomain(L, N; depth = nothing, gravity = nothing, density = nothing)
    PeriodicBoxDomain(lengths, sizes; depth = nothing, gravity = nothing, density = nothing)

Return a periodic interval or rectangle starting at zero. Give a positive
length and at least two grid points per direction, omitting the repeated
endpoint. Use tuples for a rectangle. The defaults are infinite depth,
unit gravity and unit density. For SI units give lengths and positive depth
in metres, positive gravity in m/s² and positive density in kg/m³. The fields
are `lengths`, `sizes`, `depth`, `gravity` and `density`.

```jldoctest
using WaterWaveBase
box = PeriodicBoxDomain(20, 64; depth = 2, gravity = standard_gravity(), density = seawater_density())
box.lengths[1] / box.sizes[1]

# output
0.3125
```
"""
struct PeriodicBoxDomain{D, T <: AbstractFloat} <: AbstractWaveDomain{D, T}
    lengths::NTuple{D, T}
    sizes::NTuple{D, Int}
    depth::T
    gravity::T
    density::T

    function PeriodicBoxDomain{D, T}(
        lengths::NTuple{D, Real},
        sizes::NTuple{D, Integer},
        depth::Real,
        gravity::Real,
        density::Real,
    ) where {D, T <: AbstractFloat}
        D in (1, 2) || throw(ArgumentError("Got $D lengths. Give one for an interval or two for a rectangle."))
        return new{D, T}(
            map(L -> positive(T, "a length", L), lengths),
            map(n -> whole_number("a number of points", n, 2), sizes),
            positive_depth(T, depth),
            positive(T, "gravity", gravity),
            positive(T, "density", density),
        )
    end
end

function PeriodicBoxDomain(
    lengths::NTuple{D, Real},
    sizes::NTuple{D, Integer};
    depth::Union{Nothing, Real} = nothing,
    gravity::Union{Nothing, Real} = nothing,
    density::Union{Nothing, Real} = nothing,
) where {D}
    T0 = isempty(lengths) ? Float64 : float(promote_type(map(typeof, lengths)...))
    d = @something depth T0(Inf)
    g = @something gravity one(T0)
    ρ = @something density one(T0)
    T = promote_type(T0, typeof(d), typeof(g), typeof(ρ))
    return PeriodicBoxDomain{D, T}(lengths, sizes, d, g, ρ)
end

function PeriodicBoxDomain(
    lengths::NTuple{D1, Real},
    sizes::NTuple{D2, Integer};
    depth::Union{Nothing, Real} = nothing,
    gravity::Union{Nothing, Real} = nothing,
    density::Union{Nothing, Real} = nothing,
) where {D1, D2}
    throw(ArgumentError(lazy"Got $D1 lengths and $D2 grid sizes. Give the same number of lengths and sizes (one for an interval or two for a rectangle)."))
end

function PeriodicBoxDomain(
    L::Real,
    N::Integer;
    depth::Union{Nothing, Real} = nothing,
    gravity::Union{Nothing, Real} = nothing,
    density::Union{Nothing, Real} = nothing,
)
    return PeriodicBoxDomain((L,), (N,); depth = depth, gravity = gravity, density = density)
end

"""
    BoundedBasinDomain(bounds; depth, gravity = nothing, density = nothing,
                       has_wavemaker = false, has_sponge = false, has_immersed_bodies = false)

Return a wave tank in a vertical plane or in three dimensions. Give an
increasing pair of limits in metres for each horizontal axis followed by
the vertical limits. The bounds have `D + 1` intervals, ordered as `(x, z)`
or `(x, y, z)`, where `D` counts horizontal coordinates only.
The reference depth is positive and finite in metres. Gravity and density
default to standard gravity in m/s² and fresh water density in kg/m³.
Use the switches to mark a wavemaker, an absorbing region or immersed bodies.
The fields bear the names of the arguments.

```jldoctest
using WaterWaveBase
tank = BoundedBasinDomain(((0, 20), (-2, 1)); depth = 2, has_wavemaker = true)
tank.depth, tank.has_wavemaker

# output
(2.0, true)
```
"""
struct BoundedBasinDomain{D, T <: AbstractFloat} <: AbstractWaveDomain{D, T}
    bounds::Tuple{Tuple{T, T}, Vararg{Tuple{T, T}, D}}
    depth::T
    gravity::T
    density::T
    has_wavemaker::Bool
    has_sponge::Bool
    has_immersed_bodies::Bool

    function BoundedBasinDomain{D, T}(
        bounds::NTuple{N, Tuple{Real, Real}},
        depth::Real,
        gravity::Real,
        density::Real,
        has_wavemaker::Bool,
        has_sponge::Bool,
        has_immersed_bodies::Bool,
    ) where {D, T <: AbstractFloat, N}
        D in (1, 2) && N == D + 1 ||
            throw(ArgumentError("Got $N intervals for horizontal dimension $D. Give one or two horizontal intervals followed by the vertical interval."))
        return new{D, T}(
            increasing(T, bounds),
            positive(T, "basin depth", depth),
            positive(T, "gravity", gravity),
            positive(T, "density", density),
            has_wavemaker, has_sponge, has_immersed_bodies,
        )
    end
end

function BoundedBasinDomain(
    bounds::NTuple{N, Tuple{Real, Real}};
    depth::Real,
    gravity::Union{Nothing, Real} = nothing,
    density::Union{Nothing, Real} = nothing,
    has_wavemaker::Bool = false,
    has_sponge::Bool = false,
    has_immersed_bodies::Bool = false,
) where {N}
    N in (2, 3) || throw(ArgumentError("Got $N intervals. Give one or two horizontal intervals followed by the vertical interval."))
    T0 = float(promote_type(typeof(depth), bounds_type(bounds)))
    T, g, ρ = fluid(T0, gravity, density, fresh_water_density)
    return BoundedBasinDomain{N - 1, T}(bounds, depth, g, ρ, has_wavemaker, has_sponge, has_immersed_bodies)
end

"""
    CoastalGridDomain(bounds; coordinates = :cartesian, nested_levels = 1,
                      unstructured = false, gravity = nothing, density = nothing,
                      datum = :still_water)

Return a description of a coastal transect or map. Give one or two pairs
of increasing limits. Cartesian limits are in metres. For `:spherical`
give longitude in degrees, positive east, then latitude in degrees,
positive north, with `−90 ⩽ latitude ⩽ 90`. A single spherical interval
gives longitude. Count the outer grid as level one. Set `unstructured`
for a mesh without regular rows. Heights increase upwards from `:still_water`
or `:mean_sea_level`. Positive gravity and density default to standard
gravity in m/s² and seawater density in kg/m³. The fields bear the names of
the arguments.

```jldoctest
using WaterWaveBase
coast = CoastalGridDomain(((52, 56), (23, 26)); coordinates = :spherical, nested_levels = 2)
coast.nested_levels, coast.density

# output
(2, 1025.0)
```
"""
struct CoastalGridDomain{D, T <: AbstractFloat} <: AbstractWaveDomain{D, T}
    coordinates::Symbol
    bounds::NTuple{D, Tuple{T, T}}
    nested_levels::Int
    unstructured::Bool
    gravity::T
    density::T
    datum::Symbol

    function CoastalGridDomain{D, T}(
        coordinates::Symbol,
        bounds::NTuple{D, Tuple{Real, Real}},
        nested_levels::Integer,
        unstructured::Bool,
        gravity::Real,
        density::Real,
        datum::Symbol,
    ) where {D, T <: AbstractFloat}
        D in (1, 2) || throw(ArgumentError("Got $D intervals. Give one for a transect or two for a map."))
        coordinates in (:cartesian, :spherical) ||
            throw(ArgumentError("Got coordinates = :$coordinates. Choose :cartesian or :spherical."))
        datum in (:still_water, :mean_sea_level) ||
            throw(ArgumentError("Got datum = :$datum. Choose :still_water or :mean_sea_level."))
        coordinates === :cartesian || D == 1 || all(θ -> -90 <= θ <= 90, bounds[2]) ||
            throw(ArgumentError("Got latitude limits $(bounds[2]). Give degrees between −90 and 90, positive north."))
        return new{D, T}(
            coordinates,
            increasing(T, bounds),
            whole_number("nested_levels", nested_levels, 1),
            unstructured,
            positive(T, "gravity", gravity),
            positive(T, "density", density),
            datum,
        )
    end
end

function CoastalGridDomain(
    bounds::NTuple{D, Tuple{Real, Real}};
    coordinates::Symbol = :cartesian,
    nested_levels::Integer = 1,
    unstructured::Bool = false,
    gravity::Union{Nothing, Real} = nothing,
    density::Union{Nothing, Real} = nothing,
    datum::Symbol = :still_water,
) where {D}
    T0 = isempty(bounds) ? Float64 : float(bounds_type(bounds))
    T, g, ρ = fluid(T0, gravity, density, seawater_density)
    return CoastalGridDomain{D, T}(coordinates, bounds, nested_levels, unstructured, g, ρ, datum)
end

"""
    NotImplementedError(verb::Symbol, target::Type)

Return the error for a missing solver method. The symbol names the
function and `target` is the type for which the solver must define it.

```jldoctest
using WaterWaveBase
err = NotImplementedError(:domain, Float64)
err.verb

# output
:domain
```
"""
struct NotImplementedError <: Exception
    verb::Symbol
    target::Type
end

function Base.showerror(io::IO, e::NotImplementedError)
    print(io, "The solver has no method for WaterWaveBase.", e.verb, " on ", e.target,
          ". Define this method for ", e.target, " or choose a solver that provides it.")
end

"""
    OverturningSurfaceError()
    OverturningSurfaceError(message::String)

Return an error for a crest with more than one height at a horizontal
position. A solver should throw it from `surface_elevation` and provide
`surface_nodes` for the whole curve or sheet. Smooth non-overturning gravity
waves end at Stokes's 120° crest corner (see [Craik (2005)](@cite:Craik2005),
p. 37, and [Williams (1981)](@cite:Williams1981), pp. 139–140), while pure
capillary waves overhang above `H_w = 2λ/π` (see
[Crapper (1957)](@cite:Crapper1957), pp. 537–539).

```jldoctest
using WaterWaveBase
occursin("surface_nodes", sprint(showerror, OverturningSurfaceError()))

# output
true
```
"""
struct OverturningSurfaceError <: Exception
    message::String
end

OverturningSurfaceError() = OverturningSurfaceError(
    "The crest has several heights at one position. Call surface_nodes instead of surface_elevation.",
)

function Base.showerror(io::IO, e::OverturningSurfaceError)
    print(io, "OverturningSurfaceError: ", e.message)
end

"""
    surface_representation(x)

Return the kind of surface used to represent the wave.
A periodic box or coastal grid gives
`GraphSurface()` and a basin gives `ParametricSurface()`. Define this
function for your own solver, problem or state to describe its surface.

```jldoctest
using WaterWaveBase
surface_representation(CoastalGridDomain(((0, 100),))) isa GraphSurface

# output
true
```
"""
surface_representation(::PeriodicBoxDomain) = GraphSurface()
surface_representation(::BoundedBasinDomain) = ParametricSurface()
surface_representation(::CoastalGridDomain) = GraphSurface()
surface_representation(x) = throw(NotImplementedError(:surface_representation, typeof(x)))

"""
    SolverCapabilities(; horizontal_dimension, domain_type, surface = GraphSurface(),
                       variable_bed = false, moving_bed = false, overturning = false,
                       surface_tension = false, arbitrary_precision = false,
                       gpu_capable = false, time_reversible = false,
                       conserves_energy = false, conserves_momentum = false,
                       well_balanced = false, discrete_reciprocity = false,
                       differentiable = false)

A record of the domains, surfaces and physical or numerical properties a solver supports.
Give the number of
horizontal coordinates (one or two) and the domain type, or a `Union` of the
types accepted. Set a flag only for a property the solver supports. A
variable bed varies in space and a moving bed changes in time. A
well-balanced scheme preserves water at rest. Discrete reciprocity means
that a source and a receiver may be interchanged: the receiver records the
same signal. With the rotation of the Earth this holds when the rotation is
reversed with the interchange.

```jldoctest
using WaterWaveBase
c = SolverCapabilities(horizontal_dimension = 1, domain_type = PeriodicBoxDomain, conserves_energy = true)
c.conserves_energy, c.moving_bed

# output
(true, false)
```
"""
struct SolverCapabilities
    horizontal_dimension::Int
    domain_type::Type{<:AbstractWaveDomain}
    surface::SurfaceRepresentation
    variable_bed::Bool
    moving_bed::Bool
    overturning::Bool
    surface_tension::Bool
    arbitrary_precision::Bool
    gpu_capable::Bool
    time_reversible::Bool
    conserves_energy::Bool
    conserves_momentum::Bool
    well_balanced::Bool
    discrete_reciprocity::Bool
    differentiable::Bool

    function SolverCapabilities(
        horizontal_dimension::Integer,
        domain_type::Type,
        surface::SurfaceRepresentation,
        flags::Vararg{Bool, 12},
    )
        horizontal_dimension isa Bool &&
            throw(ArgumentError(lazy"Got horizontal_dimension = $horizontal_dimension (Bool). Give 1 for a vertical section or 2 for a three-dimensional flow."))
        horizontal_dimension in (1, 2) ||
            throw(ArgumentError("Got horizontal_dimension = $horizontal_dimension. Give 1 for a vertical section or 2 for a three-dimensional flow."))
        domain_type <: AbstractWaveDomain ||
            throw(ArgumentError("Got domain_type = $domain_type. Give a subtype of AbstractWaveDomain."))
        typeintersect(domain_type, AbstractWaveDomain{Int(horizontal_dimension)}) === Union{} &&
            throw(ArgumentError("Got horizontal_dimension = $horizontal_dimension for $domain_type. Match the horizontal dimension of the domain."))
        return new(horizontal_dimension, domain_type, surface, flags...)
    end
end

function SolverCapabilities(;
    horizontal_dimension::Integer,
    domain_type::Type,
    surface::SurfaceRepresentation = GraphSurface(),
    variable_bed::Bool = false,
    moving_bed::Bool = false,
    overturning::Bool = false,
    surface_tension::Bool = false,
    arbitrary_precision::Bool = false,
    gpu_capable::Bool = false,
    time_reversible::Bool = false,
    conserves_energy::Bool = false,
    conserves_momentum::Bool = false,
    well_balanced::Bool = false,
    discrete_reciprocity::Bool = false,
    differentiable::Bool = false,
)
    return SolverCapabilities(
        horizontal_dimension,
        domain_type,
        surface,
        variable_bed,
        moving_bed,
        overturning,
        surface_tension,
        arbitrary_precision,
        gpu_capable,
        time_reversible,
        conserves_energy,
        conserves_momentum,
        well_balanced,
        discrete_reciprocity,
        differentiable,
    )
end
