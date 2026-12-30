# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    AbstractBreakingCriterion

Use this supertype for a local test of wave-breaking onset. A criterion
reports the decision and its inputs through [`breaking_onset`](@ref).
The distinction between detection and dissipation follows
[Kazolea and Ricchiuto (2018)](@cite:Kazolea2018a), Section 4.

```jldoctest
using WaterWaveBase
BarthelemyBannerCriterion() isa AbstractBreakingCriterion

# output
true
```
"""
abstract type AbstractBreakingCriterion end

"""
    AbstractBreakingModel

Use this supertype for a surf-zone or deep-water closure combining a
criterion with energy dissipation. A solver can supply an eddy viscosity
as in [Kennedy et al. (2000)](@cite:Kennedy2000) or transport enstrophy
as in [Kazakova and Richard (2019)](@cite:Kazakova2019). Extend
[`breaking_criterion`](@ref) and [`breaking_onset`](@ref) on the closure.

```jldoctest
using WaterWaveBase
struct Roller <: AbstractBreakingModel end
WaterWaveBase.breaking_criterion(::Roller) = KazoleaRicchiutoCriterion()
breaking_criterion(Roller()).slope_onset

# output
0.35
```
"""
abstract type AbstractBreakingModel end

"""
    BarthelemyBannerCriterion(T = Float64; threshold = 855//1000)

Compare the local energy flux speed with the speed of the tracked crest.
The positive dimensionless threshold defaults to the midpoint of the
0.85 to 0.86 band in [Barthelemy et al. (2018)](@cite:Barthelemy2018),
pp. 475–476. Use the instantaneous crest velocity because a crest can
slow down near focus, as observed by [Banner et al. (2014)](@cite:Banner2014).
Equality leaves the flag off.

```jldoctest
using WaterWaveBase
crest = BarthelemyBannerCriterion(Float32)
breaking_onset(crest, 0.9f0, 1f0).breaking, crest.threshold

# output
(true, 0.855f0)
```
"""
struct BarthelemyBannerCriterion{T <: AbstractFloat} <: AbstractBreakingCriterion
    threshold::T
    function BarthelemyBannerCriterion(::Type{T} = Float64; threshold::Real = 855//1000) where T
        concrete_float_type("T", T)
        return new{T}(positive(T, "threshold", threshold))
    end
end

"""
    DAlessandroCriterion(T = Float64; ctfn = 147//100)

Compare the rise rate with the Breaking Celerity Index on a shallow front.
The positive dimensionless `ctfn` is the critical relative trough Froude
number in [D'Alessandro and Tomasicchio (2008)](@cite:DAlessandro2008),
Eqs. (11)–(15). Equality leaves the flag off.

```jldoctest
using WaterWaveBase
front = DAlessandroCriterion(; ctfn = 1.5)
breaking_onset(front, 1, 4, 0.5, 1; depth = 1).equivalent_slope

# output
1.0
```
"""
struct DAlessandroCriterion{T <: AbstractFloat} <: AbstractBreakingCriterion
    ctfn::T
    function DAlessandroCriterion(::Type{T} = Float64; ctfn::Real = 147//100) where T
        concrete_float_type("T", T)
        return new{T}(positive(T, "ctfn", ctfn))
    end
end

"""
    KazoleaRicchiutoCriterion(T = Float64; slope_onset = 35//100,
        rate_onset = 65//100, rate_final = 15//100, duration_factor = 5,
        froude_onset = Inf)

Flag a steep or rising front, optionally also a large Froude number.
All thresholds and the duration factor are dimensionless. Supply a slope
magnitude (the tangent of the angle) and `rate_onset ⩾ rate_final ⩾ 0`.
The initial rate coefficient, slope and duration factor must be positive.
A finite positive `froude_onset` enables the extra test. Equality counts.

The slope and rate tests follow
[Kazolea and Ricchiuto (2018)](@cite:Kazolea2018a), p. 20, and
[Kazolea and Ricchiuto (2024)](@cite:Kazolea2024), Section 2.4. Pass
`abs(η_t)` for their two-sided test. The signed rate selects rising fronts
with the age dependence of [Kennedy et al. (2000)](@cite:Kennedy2000),
Eq. (13), scaled here by total depth.

```jldoctest
using WaterWaveBase
zone = KazoleaRicchiutoCriterion()
breaking_onset(zone, 0.1, 0.5, 1, 1; age = [0, 5]).breaking == [false, true]

# output
true
```
"""
struct KazoleaRicchiutoCriterion{T <: AbstractFloat} <: AbstractBreakingCriterion
    slope_onset::T
    rate_onset::T
    rate_final::T
    duration_factor::T
    froude_onset::T

    function KazoleaRicchiutoCriterion(::Type{T} = Float64;
            slope_onset::Real = 35//100, rate_onset::Real = 65//100,
            rate_final::Real = 15//100, duration_factor::Real = 5,
            froude_onset::Real = Inf) where T
        concrete_float_type("T", T)
        slope = positive(T, "slope_onset", slope_onset)
        initial = positive(T, "rate_onset", rate_onset)
        final = nonnegative(T, "rate_final", rate_final)
        # Compare like representations before narrowing. A decimal 0.15 and
        # the rational default 15//100 agree in the caller's floating type.
        lower, upper = promote(rate_final, rate_onset)
        lower <= upper && final <= initial || throw(ArgumentError(
            lazy"Got rate_final = $rate_final. Use a value ⩽ rate_onset = $rate_onset."))
        duration = positive(T, "duration_factor", duration_factor)
        froude = froude_onset == Inf ? T(Inf) : positive(T, "froude_onset", froude_onset)
        return new{T}(slope, initial, final, duration, froude)
    end
end

"""
    breaking_model(problem)

Return the wave-breaking closure of a problem, or `nothing` by default
for an [`AbstractWaveProblem`](@ref). A solver can provide, for example,
the roller model of [Kazakova and Richard (2019)](@cite:Kazakova2019).
An unknown object raises [`NotImplementedError`](@ref).

```jldoctest
using WaterWaveBase
struct CalmTank <: AbstractWaveProblem{1, Float64} end
isnothing(breaking_model(CalmTank()))

# output
true
```
"""
breaking_model(::AbstractWaveProblem) = nothing
breaking_model(x) = throw(NotImplementedError(:breaking_model, typeof(x)))

"""
    breaking_criterion(x)

Return the onset criterion of a problem or closure. The query passes
through a criterion or `nothing` unchanged. A closure must define this
method to expose its detector, for example the local test of
[Kazolea and Ricchiuto (2018)](@cite:Kazolea2018a). An unimplemented
query raises [`NotImplementedError`](@ref).

```jldoctest
using WaterWaveBase
struct Breaker <: AbstractBreakingModel end
struct Beach <: AbstractWaveProblem{1, Float64} end
WaterWaveBase.breaking_model(::Beach) = Breaker()
WaterWaveBase.breaking_criterion(::Breaker) = DAlessandroCriterion()
breaking_criterion(Beach()).ctfn

# output
1.47
```
"""
breaking_criterion(c::AbstractBreakingCriterion) = c
breaking_criterion(::Nothing) = nothing
breaking_criterion(p::AbstractWaveProblem) = breaking_criterion(breaking_model(p))
breaking_criterion(x) = throw(NotImplementedError(:breaking_criterion, typeof(x)))

# A scalar is shared by all cells. Require identical axes for fields so a
# row and a column cannot accidentally turn a transect into a square grid.
@inline function breaking_fields(f::F, args::Vararg{Any, N}) where {F, N}
    any(x -> x isa AbstractArray, args) || return f(args...)
    grid = nothing
    for x in args
        x isa AbstractArray || continue
        if isnothing(grid)
            grid = axes(x)
        elseif axes(x) != grid
            throw(DimensionMismatch("Got axes $(axes(x)). Match the breaking fields to $grid."))
        end
    end
    rows = broadcast(f, map(x -> x isa AbstractArray ? x : Ref(x), args)...)
    # Julia unwraps a broadcast over zero-dimensional arrays.
    return grid === () ? fill(rows) : rows
end

# Keep the scalar names for grids, with one array per diagnostic.
onset_columns(row::NamedTuple) = row
onset_columns(rows::AbstractArray) = throw(ArgumentError(
    lazy"Got a grid of $(eltype(rows)) results. Give numeric fields with concrete element types."))
function onset_columns(rows::AbstractArray{R}) where {K, R <: NamedTuple{K}}
    return NamedTuple{K}(ntuple(i -> onset_column(rows, Val(i)), Val(fieldcount(R))))
end

function onset_column(rows::AbstractArray{R}, ::Val{I}) where {R, I}
    column = similar(rows, fieldtype(R, I))
    return map!(row -> getfield(row, I), column, rows)
end

# Horizontal velocity may be a pair, an array of pairs or two component fields.
velocity_pairs(v) = v
velocity_pairs(v::Tuple{Any, Any}) = breaking_fields(tuple, v...)

@inline function signed_input(T, name, x::Real)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Give a finite signed value."))
    y = T(x)
    isfinite(y) && iszero(y) == iszero(x) || out_of_range(name, x)
    return y
end

@inline function depth_speed(g, h)
    gh = g * h
    # Even when the product overflows or underflows, its root can be in range.
    return isfinite(gh) && gh >= floatmin(typeof(gh)) ? sqrt(gh) : sqrt(g) * sqrt(h)
end

"""
    zone_froude(H_max, H_min)

Return the dimensionless Froude number of an already identified zone.
Give its largest and smallest total depths in the same units, with
`H_max ⩾ H_min > 0`. The square is `r(r + 1)/2` for `r = H_max/H_min`,
as in [Kazolea and Ricchiuto (2018)](@cite:Kazolea2018a), p. 20.
Equal depths give one. Arrays of zones must have matching axes.

```jldoctest
using WaterWaveBase
zone_froude(2, 1) ≈ sqrt(3)

# output
true
```
"""
zone_froude(H_max, H_min) = breaking_fields(zone_ratio, H_max, H_min)

function zone_ratio(H_max::Real, H_min::Real)
    T = float(promote_type(typeof(H_max), typeof(H_min)))
    hi = positive(T, "H_max", H_max)
    lo = positive(T, "H_min", H_min)
    H_max >= H_min || throw(ArgumentError(
        lazy"Got H_max = $H_max below H_min = $H_min. Give the larger depth first."))
    r = hi / lo
    # A large depth contrast can overflow before the factor close to 1/√2.
    isfinite(r) && return r * sqrt((one(T) + inv(r)) / 2)
    return (hi * sqrt((one(T) + lo/hi) / 2)) / lo
end

"""
    breaking_onset(criterion, u, c; p = nothing, E = nothing, projection = :along)
    breaking_onset(criterion, η_t, H, u_ref, g; depth = nothing)
    breaking_onset(criterion, slope, η_t, H, g; age = 0, froude = nothing)
    breaking_onset(model, args...; kwargs...)

Return a named tuple with a Boolean `breaking` and the local diagnostics.
Use finite real inputs in consistent units. Arrays must have identical
axes and return one field per diagnostic. Scalars apply at every cell.
The calculation promotes the criterion and input types together.

For [`BarthelemyBannerCriterion`](@ref), give signed water and nonzero
crest velocities in m/s. The index is `u/c` for scalars and `(u⋅c)/(c⋅c)`
for horizontal pairs. Use `projection = :norm` for the ratio of magnitudes.
Below the surface supply both excess pressure `p` and positive local energy
density `E` in Pa. The flux factor is `1 + p/E`, in magnitude for the norm.
The flag requires `index > threshold` and `margin = index − threshold`,
following [Barthelemy et al. (2018)](@cite:Barthelemy2018), Eqs. (5.6)–(5.9).

For [`DAlessandroCriterion`](@ref), give elevation rate `η_t` and reference
velocity `u_ref` in m/s, positive total depth `H` in m and positive gravity
`g` in m/s². The flag requires `rate > bci` with `rate = η_t` and
`bci = (√(g H) − u_ref)/ctfn`. The margin is `rate − bci`. Giving the
positive still-water `depth` returns `equivalent_slope = bci/√(g depth)`,
otherwise `nothing`. See [D'Alessandro and Tomasicchio (2008)](@cite:DAlessandro2008),
Eqs. (14)–(15).

For [`KazoleaRicchiutoCriterion`](@ref), use the same units, a nonnegative
slope magnitude, elapsed `age` in seconds and an optional nonnegative
`froude`. The fields `slope_triggered`, `rate_triggered` and `froude_triggered`
record inclusive comparisons. Any one suffices. The result includes `slope`,
`rate = η_t`, the interpolated `gamma` and `rate_threshold = gamma * √(g H)`.
Use zero age to test a fresh front. The solver tracks elapsed time and
supplies the dissipation law when extending the model method.

```jldoctest
using WaterWaveBase
rule = BarthelemyBannerCriterion(; threshold = 0.8)
flags = breaking_onset(rule, [0.8, 0.9], 1).breaking
flags == [false, true] && !breaking_onset(rule, (0, 1), (1, 0)).breaking

# output
true
```
"""
breaking_onset(model::AbstractBreakingModel, args...; kwargs...) =
    throw(NotImplementedError(:breaking_onset, typeof(model)))

function breaking_onset(rule::BarthelemyBannerCriterion, u, c;
                        p = nothing, E = nothing, projection = :along)
    projection === :along || projection === :norm || throw(ArgumentError(
        lazy"Got projection = $projection. Use :along or :norm."))
    isnothing(p) == isnothing(E) || throw(ArgumentError(
        lazy"Got p = $p and E = $E. Supply both excess pressure and energy density or omit both."))
    rows = breaking_fields(velocity_pairs(u), velocity_pairs(c), p, E) do water, crest, pressure, energy
        crest_onset(rule, water, crest, pressure, energy, projection)
    end
    return onset_columns(rows)
end

@inline function crest_onset(rule, u, c, p, E, projection)
    (u isa Real && c isa Real || u isa Tuple{Real, Real} && c isa Tuple{Real, Real}) ||
        throw(ArgumentError(lazy"Got u = $u and c = $c. Give two scalars or two horizontal pairs."))
    T = promote_type(typeof(rule.threshold), velocity_type(u), velocity_type(c))
    if !isnothing(p)
        T = promote_type(T, typeof(p), typeof(E))
    end
    ratio = crest_ratio(T, u, c, projection)
    factor = isnothing(p) ? one(T) : one(T) + signed_input(T, "p", p) / positive(T, "E", E)
    # Either zero makes the flux vanish, even if the other ratio overflows.
    flux = iszero(ratio) || iszero(factor) ? zero(T) : ratio * factor
    index = projection === :norm ? abs(flux) : flux
    threshold = T(rule.threshold)
    return (; breaking = index > threshold, index, threshold, margin = index - threshold)
end

velocity_type(v::Real) = typeof(v)
velocity_type(v::Tuple{Real, Real}) = promote_type(typeof(v[1]), typeof(v[2]))

@inline function crest_ratio(T, u::Real, c::Real, projection)
    speed = signed_input(T, "c", c)
    iszero(speed) && throw(ArgumentError(lazy"Got c = $c. Give a nonzero crest velocity."))
    return signed_input(T, "u", u) / speed
end

@inline function crest_ratio(T, u::Tuple{Real, Real}, c::Tuple{Real, Real}, projection)
    ux, uy = signed_input(T, "u_x", u[1]), signed_input(T, "u_y", u[2])
    cx, cy = signed_input(T, "c_x", c[1]), signed_input(T, "c_y", c[2])
    scale = max(abs(cx), abs(cy))
    iszero(scale) && throw(ArgumentError(lazy"Got c = $c. Give a nonzero crest velocity."))
    # Divide both vectors by the largest crest component before forming c⋅c.
    x, y = cx / scale, cy / scale
    ratio = horizontal_ratio(ux / scale, uy / scale, x, y, projection)
    isfinite(ratio) && return ratio
    # A large transverse velocity can overflow before projection. Form the
    # numerator first, leaving room for the sum of two components.
    half = horizontal_ratio(ux / 2, uy / 2, x, y, projection)
    return 2 * (half / scale)
end

@inline function horizontal_ratio(a, b, x, y, projection)
    return projection === :norm ? hypot(a, b) / hypot(x, y) : (a*x + b*y) / (x*x + y*y)
end

function breaking_onset(rule::DAlessandroCriterion, η_t, H, u_ref, g; depth = nothing)
    rows = breaking_fields(η_t, H, u_ref, g, depth) do rate, h, velocity, gravity, d
        front_onset(rule, rate, h, velocity, gravity, d)
    end
    result = onset_columns(rows)
    return isnothing(depth) ? merge(result, (; equivalent_slope = nothing)) : result
end

@inline function front_onset(rule, η_t, H, u_ref, g, depth)
    T = promote_type(typeof(rule.ctfn), typeof(η_t), typeof(H), typeof(u_ref), typeof(g))
    isnothing(depth) || (T = promote_type(T, typeof(depth)))
    h = positive(T, "H", H)
    gravity = positive(T, "g", g)
    rate = signed_input(T, "η_t", η_t)
    velocity = signed_input(T, "u_ref", u_ref)
    speed, ctfn = depth_speed(gravity, h), T(rule.ctfn)
    difference = speed - velocity
    bci = isfinite(difference) ? difference / ctfn : speed / ctfn - velocity / ctfn
    equivalent_slope = isnothing(depth) ? nothing : bci / depth_speed(gravity, positive(T, "depth", depth))
    return (; breaking = rate > bci, bci, rate, margin = rate - bci, equivalent_slope)
end

function breaking_onset(rule::KazoleaRicchiutoCriterion, slope, η_t, H, g;
                        age = 0, froude = nothing)
    rows = breaking_fields(slope, η_t, H, g, age, froude) do s, rate, h, gravity, elapsed, fr
        zone_onset(rule, s, rate, h, gravity, elapsed, fr)
    end
    return onset_columns(rows)
end

@inline function zone_onset(rule, slope, η_t, H, g, age, froude)
    T = promote_type(typeof(rule.rate_onset), typeof(slope), typeof(η_t), typeof(H), typeof(g), typeof(age))
    isnothing(froude) || (T = promote_type(T, typeof(froude)))
    slope = nonnegative(T, "slope", slope)
    rate = signed_input(T, "η_t", η_t)
    h = positive(T, "H", H)
    gravity = positive(T, "g", g)
    elapsed = nonnegative(T, "age", age)
    fr = isnothing(froude) ? nothing : nonnegative(T, "froude", froude)

    initial, final = T(rule.rate_onset), T(rule.rate_final)
    ratio = h / gravity
    time_scale = isfinite(ratio) && ratio >= floatmin(T) ? sqrt(ratio) : sqrt(h) / sqrt(gravity)
    duration = T(rule.duration_factor) * time_scale
    # Interpolate from the closer end to preserve both thresholds exactly.
    t = iszero(elapsed) ? zero(T) : min(one(T), elapsed / duration)
    gamma = t <= one(T)/2 ? initial + t*(final - initial) : final + (one(T) - t)*(initial - final)
    rate_threshold = gamma * depth_speed(gravity, h)
    slope_triggered = slope >= rule.slope_onset
    rate_triggered = rate >= rate_threshold
    froude_triggered = isfinite(rule.froude_onset) && !isnothing(fr) && fr >= rule.froude_onset
    return (; breaking = slope_triggered || rate_triggered || froude_triggered,
            slope_triggered, rate_triggered, froude_triggered, rate_threshold, gamma, slope, rate)
end
