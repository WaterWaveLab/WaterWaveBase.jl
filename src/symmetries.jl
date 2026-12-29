# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function axis_index(name, axis)
    !(axis isa Bool) && axis in (1, 2) || throw(ArgumentError(
        lazy"Got $name = $axis. Give 1 for the first horizontal axis or 2 for the second."))
    return Int(axis)
end

"""
    AbstractSymmetry

Use this supertype for continuous and discrete symmetries of a wave problem.
Subtypes fall into [`ContinuousSymmetry`](@ref) (Lie groups with one or more
real parameters) and [`DiscreteSymmetry`](@ref) (finite transformations such
as reflections and time reversal). Query a solver with [`symmetries`](@ref),
apply an element with [`apply_symmetry`](@ref), and request the infinitesimal
generator of a continuous symmetry with [`symmetry_generator`](@ref); for
equivariant continuation and symmetry slicing see
[Beyn et al. (2014)](@cite:Beyn2014a), pp. 94, 106–107 and 114–115, and
[Budanur et al. (2015)](@cite:Budanur2015).

```jldoctest
using WaterWaveBase
Translation1D() isa AbstractSymmetry && TimeReversal() isa AbstractSymmetry

# output
true
```
"""
abstract type AbstractSymmetry end

"""
    ContinuousSymmetry

Use this supertype for Lie-group symmetries parameterized by one or more
continuous coordinates, such as horizontal translations, complex phase
rotations and Galilean boosts. Query the number of group parameters with
[`symmetry_dimension`](@ref).

```jldoctest
using WaterWaveBase
PhaseRotation() isa ContinuousSymmetry

# output
true
```
"""
abstract type ContinuousSymmetry <: AbstractSymmetry end

"""
    DiscreteSymmetry

Use this supertype for finite symmetries with no continuous parameter, such as
spatial reflections, shift-and-reflect symmetries and time reversal. Query the
smallest positive integer power returning the identity with
[`symmetry_order`](@ref).

```jldoctest
using WaterWaveBase
SpatialReflection() isa DiscreteSymmetry

# output
true
```
"""
abstract type DiscreteSymmetry <: AbstractSymmetry end

"""
    Translation1D(axis = 1)

Describe one-dimensional horizontal translation along coordinate `axis` (`1`
for `x` or `2` for `y`). For a shift `s` in the domain's length unit (metres
in SI units), the group action follows the moving-frame sign of
[Beyn et al. (2014)](@cite:Beyn2014a), p. 94, Eq. (19) and p. 106, Eq. (53),
shifting a profile in the positive direction: `(g(s) u)(x) = u(x − s)`. Its
infinitesimal generator is `T(u) = −∂u/∂x` (or `−∂u/∂y` when `axis = 2`).

```jldoctest
using WaterWaveBase
t = Translation1D()
t.axis, symmetry_dimension(t)

# output
(1, 1)
```
"""
struct Translation1D <: ContinuousSymmetry
    axis::Int
    Translation1D(axis::Integer = 1) = new(axis_index("axis", axis))
end

"""
    Translation2D()

Describe two-dimensional horizontal translation in the `(x, y)` plane. For a
pair of shifts `(s_x, s_y)` in the domain's length unit (metres in SI units),
the group action follows the moving-frame sign of
[Beyn et al. (2014)](@cite:Beyn2014a), p. 94, Eq. (19), moving a profile in the
positive direction: `(g(s_x, s_y) u)(x, y) = u(x − s_x, y − s_y)`. Its
infinitesimal generator is the pair `(−∂u/∂x, −∂u/∂y)`.

```jldoctest
using WaterWaveBase
symmetry_dimension(Translation2D())

# output
2
```
"""
struct Translation2D <: ContinuousSymmetry end

"""
    PhaseRotation()

Describe global `U(1)` phase rotation of a complex wave envelope or complex
amplitude (as in the nonlinear Schrödinger envelope equations of
[Zakharov (1968)](@cite:Zakharov1968), p. 192, and
[Hasimoto and Ono (1972)](@cite:Hasimoto1972), p. 807). For an angle `θ` in
radians, the group action multiplies the complex field by `exp(i θ)`, so its
infinitesimal generator is `T(A) = i A`.

```jldoctest
using WaterWaveBase
symmetry_dimension(PhaseRotation()), is_reversing(PhaseRotation())

# output
(1, false)
```
"""
struct PhaseRotation <: ContinuousSymmetry end

"""
    GalileanBoost(axis = 1)

Describe a Galilean velocity boost along horizontal coordinate `axis` (`1` for
`x` or `2` for `y`). For a boost speed `c` in the solver's velocity unit (m/s
in SI units), the solver shifts the fluid velocity (or applies the matching
gauge transformation on an envelope or reduced model, together with the moving
frame `x ↦ x − c t` in space-time) and provides the corresponding tangent via
[`symmetry_generator`](@ref).

```jldoctest
using WaterWaveBase
b = GalileanBoost(2)
b.axis, symmetry_dimension(b)

# output
(2, 1)
```
"""
struct GalileanBoost <: ContinuousSymmetry
    axis::Int
    GalileanBoost(axis::Integer = 1) = new(axis_index("axis", axis))
end

"""
    SpatialReflection(axis = 1)

Describe reflection across horizontal coordinate `axis` (`1` for `x ↦ −x` or
`2` for `y ↦ −y`). Spatial reflection is an involution of order two: applying
it twice restores the state. Scalar fields such as elevation transform by
spatial pullback `η(x) ↦ η(−x)` (without an extra sign, so a profile is even
when invariant under reflection), while the velocity component along `axis`
reverses sign.

```jldoctest
using WaterWaveBase
r = SpatialReflection()
r.axis, symmetry_order(r)

# output
(1, 2)
```
"""
struct SpatialReflection <: DiscreteSymmetry
    axis::Int
    SpatialReflection(axis::Integer = 1) = new(axis_index("axis", axis))
end

"""
    ShiftReflect(shift_axis = 1, reflect_axis = shift_axis)

Describe a half-period translation along `shift_axis` composed with a spatial
reflection across `reflect_axis` (both `1` or `2`). In one horizontal
dimension `ShiftReflect()` maps `x ↦ L/2 − x` (often with an odd sign change
of the field); in two dimensions `ShiftReflect(1, 2)` maps
`(x, y) ↦ (x + L_x/2, −y)`. On a periodic domain both forms are involutions
of order two.

```jldoctest
using WaterWaveBase
sr = ShiftReflect(1, 2)
(sr.shift_axis, sr.reflect_axis), symmetry_order(sr)

# output
((1, 2), 2)
```
"""
struct ShiftReflect <: DiscreteSymmetry
    shift_axis::Int
    reflect_axis::Int
    function ShiftReflect(shift_axis::Integer = 1, reflect_axis::Integer = shift_axis)
        return new(axis_index("shift_axis", shift_axis), axis_index("reflect_axis", reflect_axis))
    end
end

"""
    TimeReversal()

Describe the time-reversing involution `R` of a reversible wave equation.
Unlike commuting symmetries, time reversal satisfies `F(R u) = −R F(u)` for
an evolution equation `∂u/∂t = F(u)` and `Φ_t(R u) = R Φ_{−t}(u)` for its
flow, matching the in-place action of [`reverse_flow!`](@ref).

```jldoctest
using WaterWaveBase
symmetry_order(TimeReversal()), is_reversing(TimeReversal())

# output
(2, true)
```
"""
struct TimeReversal <: DiscreteSymmetry end

"""
    symmetry_dimension(sym)

Return the number of real group parameters of `sym` or its type. Discrete
symmetries have dimension `0`; one-dimensional translations, phase rotations
and Galilean boosts have dimension `1`; two-dimensional translations have
dimension `2`.

```jldoctest
using WaterWaveBase
(symmetry_dimension(SpatialReflection()), symmetry_dimension(Translation1D), symmetry_dimension(Translation2D()))

# output
(0, 1, 2)
```
"""
@inline symmetry_dimension(::Type{<:DiscreteSymmetry}) = 0
@inline symmetry_dimension(::Type{Translation1D}) = 1
@inline symmetry_dimension(::Type{Translation2D}) = 2
@inline symmetry_dimension(::Type{PhaseRotation}) = 1
@inline symmetry_dimension(::Type{GalileanBoost}) = 1
symmetry_dimension(::Type{T}) where {T <: AbstractSymmetry} =
    throw(NotImplementedError(:symmetry_dimension, T))
@inline symmetry_dimension(sym::AbstractSymmetry) = symmetry_dimension(typeof(sym))

"""
    symmetry_order(sym)

Return the smallest positive integer `m` such that applying discrete symmetry
`sym` `m` times equals the identity. Reflections, shift-and-reflect symmetries
and time reversal all have order `2`. A continuous symmetry represents an
infinite group (even though individual elements such as a half-turn rotation
have finite order) and throws an `ArgumentError`.

```jldoctest
using WaterWaveBase
(symmetry_order(SpatialReflection()), symmetry_order(ShiftReflect), symmetry_order(TimeReversal()))

# output
(2, 2, 2)
```
"""
@inline symmetry_order(::Type{SpatialReflection}) = 2
@inline symmetry_order(::Type{ShiftReflect}) = 2
@inline symmetry_order(::Type{TimeReversal}) = 2
function symmetry_order(::Type{T}) where {T <: ContinuousSymmetry}
    throw(ArgumentError(lazy"$T is a continuous symmetry representing an infinite group. Call symmetry_dimension instead."))
end
symmetry_order(::Type{T}) where {T <: AbstractSymmetry} =
    throw(NotImplementedError(:symmetry_order, T))
@inline symmetry_order(sym::AbstractSymmetry) = symmetry_order(typeof(sym))

"""
    is_reversing(sym)

Return `true` when `sym` reverses the direction of time, so that
`F(R u) = −R F(u)` for an evolution equation `∂u/∂t = F(u)`, and `false` for
an ordinary commuting symmetry with `F(g u) = g F(u)`.

```jldoctest
using WaterWaveBase
is_reversing(TimeReversal()), is_reversing(Translation1D())

# output
(true, false)
```
"""
@inline is_reversing(::Type{<:AbstractSymmetry}) = false
@inline is_reversing(::Type{TimeReversal}) = true
@inline is_reversing(sym::AbstractSymmetry) = is_reversing(typeof(sym))

"""
    symmetries(problem)

Return a tuple of [`AbstractSymmetry`](@ref) values under which `problem` is
equivariant or time-reversible. Return `()` when a problem has no symmetries.
Define this method for solvers consumed by continuation, periodic-orbit or
stability routines.

```jldoctest
using WaterWaveBase
struct PeriodicEnvelope end
WaterWaveBase.symmetries(::PeriodicEnvelope) = (Translation1D(), PhaseRotation(), TimeReversal())
length(symmetries(PeriodicEnvelope()))

# output
3
```
"""
symmetries(problem) = throw(NotImplementedError(:symmetries, typeof(problem)))

"""
    apply_symmetry(problem, sym, state)
    apply_symmetry(problem, sym, state, parameter)

Return a new state obtained by applying symmetry `sym` to `state` without
mutating `state`. Discrete symmetries take no parameter; continuous symmetries
take a scalar shift, angle or boost speed (or a pair `(s_x, s_y)` for
[`Translation2D`](@ref)). For a continuous symmetry, `parameter = 0` must
reproduce `state` and `g(s₁)(g(s₂) u)` must equal `g(s₁ + s₂) u`.

```jldoctest
using WaterWaveBase
struct Envelope end
WaterWaveBase.apply_symmetry(::Envelope, ::PhaseRotation, a, θ) = cis(θ) * a
apply_symmetry(Envelope(), PhaseRotation(), 1.0 + 0.0im, π / 2) ≈ im

# output
true
```
"""
function apply_symmetry(problem, sym, state)
    sym isa ContinuousSymmetry && throw(ArgumentError(
        lazy"Continuous symmetry $sym requires a group parameter. Call apply_symmetry(problem, sym, state, parameter)."))
    throw(NotImplementedError(:apply_symmetry, typeof(problem)))
end

function apply_symmetry(problem, sym, state, parameter)
    sym isa DiscreteSymmetry && throw(ArgumentError(
        lazy"Discrete symmetry $sym takes no group parameter. Call apply_symmetry(problem, sym, state)."))
    throw(NotImplementedError(:apply_symmetry, typeof(problem)))
end

"""
    symmetry_generator(problem, sym, state)

Return the infinitesimal generator `T(u) = d/ds [g(s) u]` evaluated at `s = 0`
for a continuous symmetry acting on `state`. For a one-parameter symmetry
return a tangent state in the same layout as `state`; for
[`Translation2D`](@ref) return the pair `(T_x(u), T_y(u))`. Continuation and
slicing methods use `T(u)` to impose transverse phase conditions, see
[Budanur et al. (2015)](@cite:Budanur2015) and
[Beyn et al. (2014)](@cite:Beyn2014a), pp. 106–107 and 114–115. Passing a
discrete symmetry throws an `ArgumentError`.

```jldoctest
using WaterWaveBase
struct Envelope end
WaterWaveBase.symmetry_generator(::Envelope, ::PhaseRotation, a) = im * a
symmetry_generator(Envelope(), PhaseRotation(), 2.0 + 0.0im)

# output
0.0 + 2.0im
```
"""
function symmetry_generator(problem, sym, state)
    sym isa DiscreteSymmetry && throw(ArgumentError(
        lazy"Discrete symmetry $sym has no infinitesimal generator. Call apply_symmetry instead."))
    throw(NotImplementedError(:symmetry_generator, typeof(problem)))
end
