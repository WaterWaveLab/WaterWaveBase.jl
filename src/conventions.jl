# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    standard_gravity(T = Float64)

Return the positive magnitude of gravity, 9.80665 m/s², in the floating-point
type `T`. The vertical acceleration is `−g`. The value comes from the exact ratio
`196133/20000`.

```jldoctest
julia> using WaterWaveBase

julia> standard_gravity(BigFloat) == parse(BigFloat, "9.80665")
true
```
"""
standard_gravity(::Type{T} = Float64) where {T <: AbstractFloat} = T(196133 // 20000)
# Julia 1.10 converts the numerator to Float16 before division.
standard_gravity(::Type{Float16}) = Float16(standard_gravity(Float64))

"""
    fresh_water_density(T = Float64)

Return the reference density of fresh water, 1000 kg/m³, as a positive
number of floating-point type `T`.

```jldoctest
julia> using WaterWaveBase

julia> fresh_water_density(Float32)
1000.0f0
```
"""
fresh_water_density(::Type{T} = Float64) where {T <: AbstractFloat} = T(1000)

"""
    seawater_density(T = Float64)

Return the reference density of seawater, 1025 kg/m³, as a positive
number of floating-point type `T`.

```jldoctest
julia> using WaterWaveBase

julia> seawater_density() - fresh_water_density()
25.0
```
"""
seawater_density(::Type{T} = Float64) where {T <: AbstractFloat} = T(1025)

"""
    water_surface_tension(T = Float64)

Return the positive surface tension of water in air, 0.0728 N/m, in the
floating-point type `T`. The functions for linear waves take it as `surface_tension`, together with
the density of the water.

```jldoctest
julia> using WaterWaveBase

julia> water_surface_tension()
0.0728
```
"""
water_surface_tension(::Type{T} = Float64) where {T <: AbstractFloat} = T(91 // 1250)

# Convert an input to the type T of the calculation. Test the sign of the given value, since
# a small negative number can round to zero. A nonzero value may not vanish or overflow.
# The message is formed only when the error is printed, outside a device kernel.
function positive(T, name, x)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Use a finite positive value."))
    y = T(x)
    x > 0 || throw(ArgumentError(lazy"Got $name = $x. Use a finite positive value."))
    y > 0 && isfinite(y) || out_of_range(name, x)
    return y
end

function nonnegative(T, name, x)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Use a finite value ⩾ 0."))
    y = T(x)
    x >= 0 || throw(ArgumentError(lazy"Got $name = $x. Use a finite value ⩾ 0."))
    isfinite(y) && iszero(y) == iszero(x) || out_of_range(name, x)
    return y
end

# Infinity means deep water, so a finite depth has to stay finite.
function positive_depth(T, x)
    x isa Bool && throw(ArgumentError(lazy"Got depth = $x (Bool). Use a positive depth or Inf for deep water."))
    y = T(x)
    x > 0 || throw(ArgumentError(lazy"Got depth = $x. Use a positive depth or Inf for deep water."))
    y > 0 && isinf(y) == isinf(x) || out_of_range("depth", x)
    return y
end

# Exact thread-safe dyadic decomposition x = (num / den) * 2^exp2 for any finite positive Real,
# without mutating global BigFloat precision.
@noinline function exact_dyadic(x::Integer)
    return (BigInt(x), Int128(0), BigInt(1))
end

@noinline function exact_dyadic(x::Rational)
    return (BigInt(numerator(x)), Int128(0), BigInt(denominator(x)))
end

@noinline function exact_dyadic(x::Union{Float16, Float32, Float64, BigFloat})
    n, p, d = Base.decompose(x)
    nb = BigInt(n)
    if !iszero(nb)
        tz = trailing_zeros(nb)
        if tz > 0
            nb >>= tz
            p = Int128(p) + Int128(tz)
        end
    end
    return (nb, Int128(p), BigInt(d))
end

@noinline function exact_dyadic(x::Real)
    if applicable(Base.decompose, x)
        n, p, d = Base.decompose(x)
        nb = BigInt(n)
        if !iszero(nb)
            tz = trailing_zeros(nb)
            if tz > 0
                nb >>= tz
                p = Int128(p) + Int128(tz)
            end
        end
        return (nb, Int128(p), BigInt(d))
    end
    return exact_dyadic(BigFloat(x))
end

# Compare two nonnegative dyadic integers u * 2^eu vs v * 2^ev without large shifts.
# Returns -1 if <, 0 if ==, +1 if >.
@noinline function compare_dyadic_int(u::BigInt, eu::Int128, v::BigInt, ev::Int128)::Int
    zu, zv = iszero(u), iszero(v)
    zu && zv && return 0
    zu && return -1
    zv && return 1
    top_u = Int128(ndigits(u; base = 2)) + eu
    top_v = Int128(ndigits(v; base = 2)) + ev
    top_u < top_v && return -1
    top_u > top_v && return 1
    if eu >= ev
        return cmp(u << Int(eu - ev), v)
    else
        return cmp(u, v << Int(ev - eu))
    end
end

# Compare two nonnegative dyadic rationals (nu / du) * 2^eu vs (nv / dv) * 2^ev.
@noinline function compare_dyadic(nu::BigInt, eu::Int128, du::BigInt,
                                  nv::BigInt, ev::Int128, dv::BigInt)::Int
    return compare_dyadic_int(nu * dv, eu, nv * du, ev)
end

# Safely scale a finite positive value m by 2^e (with Int128 exponent e), clamping overflow to Inf
# and underflow to zero without overflowing Int in ldexp.
# On IEEE floats keep exponent arithmetic in Int so GPU kernels (OpenCL/JLArrays) never emit i128.
# On wider types such as BigFloat, widen exponents to Int128 to prevent overflow, and pass Clong to
# ldexp on BigFloat so Windows (where Clong is Int32) calls MPFR directly instead of exp2(BigFloat(e)).
@inline exp_widen(::Type{<:Base.IEEEFloat}, n::Integer) = Int(n)
@inline exp_widen(::Type, n::Integer) = Int128(n)

@inline ldexp_safe(m::T, e::Int) where {T <: Base.IEEEFloat} = iszero(e) ? m : ldexp(m, e)

@inline function ldexp_safe(m::T, e::Integer) where {T <: AbstractFloat}
    iszero(e) && return m
    if T === BigFloat
        if typemin(Clong) <= e <= typemax(Clong)
            return ldexp(m, Clong(e))
        end
        return e > 0 ? T(Inf) : zero(T)
    end
    if typemin(Int) <= e <= typemax(Int)
        return ldexp(m, Int(e))
    end
    return e > 0 ? T(Inf) : zero(T)
end

out_of_range(name, x) = throw(ArgumentError(
    lazy"Got $name = $x, outside the range of the arithmetic in use. Give finite values in a wider type such as Float64."))

function wave_parameters(k, depth, g, tension, density, name = "wavenumber magnitude k")
    T = float(promote_type(typeof(k), typeof(depth), typeof(g), typeof(tension), typeof(density)))
    return nonnegative(T, name, k), positive_depth(T, depth), positive(T, "gravity g", g),
           nonnegative(T, "surface_tension", tension), positive(T, "density", density)
end

# Gravity waves need no density. With surface tension a density taken for granted would be wrong
# by a factor of a thousand, either for water in SI units or for scaled variables.
function wave_parameters(k, depth, g, tension, ::Nothing, name = "wavenumber magnitude k")
    tension isa Bool && throw(ArgumentError(lazy"Got surface_tension = $tension (Bool). Use a finite value ⩾ 0."))
    tension > 0 && throw(ArgumentError(
        lazy"Got surface_tension = $tension without density. Give the density with the surface tension. For water in SI units write density = fresh_water_density(). In scaled variables write density = 1."))
    return wave_parameters(k, depth, g, tension, one(g), name)
end

# The speed c of a crest, and the share q/(g + q) of capillarity, where
#
#     c² = (g + q) tanh(kd)/k,   q = σk²/ρ.
#
# In shallow water tanh(kd)/k tends to d, also when the product kd rounds to zero.
# In deep water kd is infinite for every k, so its derivative in k is zero.
function wave_speed(k, d, g, σ, ρ)
    x, a = isinf(d) ? d : k * d, σ / ρ
    b = a * k
    q = b * k
    h = iszero(x) ? d : x < 1 ? d * (tanh(x) / x) : tanh(x) / k
    c² = (g + q) * h
    small = floatmin(typeof(k))
    if isfinite(c²) && c² >= small && h >= small &&
       (iszero(σ) || iszero(k) || min(a, b, q) >= small)
        return sqrt(c²), q / (g + q), exp_widen(typeof(k), 0)
    end
    return scaled_speed(k, d, g, σ, ρ, x)
end

# Align gravity and capillarity at a common binary exponent before adding.
# Use Int on IEEE floats (GPU-safe without i128) and Int128 on wider types such as BigFloat.
function scaled_speed(k, d, g, σ, ρ, x)
    T = typeof(k)
    mk, ek = frexp(k)
    mg, eg = frexp(g)
    mσ, eσ = frexp(σ)
    mρ, eρ = frexp(ρ)
    mq = mσ / mρ * mk * mk
    eq = exp_widen(T, eσ) - exp_widen(T, eρ) + exp_widen(T, 2) * exp_widen(T, ek)
    egw = exp_widen(T, eg)
    e = iszero(mq) ? egw : max(egw, eq)
    cut = -exp_widen(T, 2) * exp_widen(T, precision(T)) - exp_widen(T, 16)
    dq = eq - e
    dg = egw - e
    q = iszero(mq) || dq < cut ? zero(T) : ldexp_safe(mq, dq)
    force = (dg < cut ? zero(T) : ldexp_safe(mg, dg)) + q
    if x < 1
        md, ed = frexp(d)
        eh = exp_widen(T, ed)
        mh = iszero(x) ? md : md * (tanh(x) / x)
    else
        mh, eh = tanh(x) / mk, -exp_widen(T, ek)
    end
    power = e + eh
    c² = force * mh
    return sqrt(isodd(power) ? 2c² : c²), q / force, fld(power, exp_widen(T, 2))
end

"""
    linear_dispersion(k, depth, g; surface_tension = 0, density = nothing)

Return the nonnegative angular frequency `ω` of a linear wave in rad/s.
For wavenumber magnitude `k ⩾ 0` in rad/m and depth `d > 0` in metres,
the frequency satisfies `ω² = (g k + σ k³/ρ) tanh(k d)`.

Use `Inf` for deep water. Give positive gravity `g` in m/s², surface tension
`σ ⩾ 0` in N/m and positive density `ρ` in kg/m³. Only a positive surface
tension needs the density. All values except depth must be finite. The same
relation holds in any consistent units, and [`wavenumber`](@ref) inverts it.
For the history of the gravity relation (Laplace, Poisson, Airy) and capillary
ripples (Thomson) see [Craik (2004)](@cite:Craik2004), pp. 3, 6 and 19, and
[Craik (2005)](@cite:Craik2005), p. 36; both effects stand together in
[Whitham (1974)](@cite:Whitham1974), p. 403, Eq. (12.1), and
[Lannes (2013)](@cite:Lannes2013), p. 15.

```jldoctest
julia> using WaterWaveBase

julia> linear_dispersion(2, Inf, 4; surface_tension = 2, density = 2)
4.0
```
"""
function linear_dispersion(k::Real, depth::Real, g::Real;
                           surface_tension::Real = zero(g), density::Union{Nothing, Real} = nothing)
    k, d, g, σ, ρ = wave_parameters(k, depth, g, surface_tension, density)
    iszero(k) && return zero(k)
    c, _, e = wave_speed(k, d, g, σ, ρ)
    iszero(e) && return k * c
    m, p = frexp(k)
    return ldexp_safe(m * c, exp_widen(typeof(k), p) + e)
end

"""
    phase_speed(k, depth, g; surface_tension = 0, density = nothing)

Return the positive speed of a crest, `ω/k` in m/s. Use a wavenumber
magnitude in rad/m, a depth in metres and positive gravity in m/s².
Surface tension in N/m and density in kg/m³ follow `linear_dispersion`, see
[Whitham (1974)](@cite:Whitham1974), p. 403, and
[Lannes (2013)](@cite:Lannes2013), p. 15.
At `k = 0` the limit is `sqrt(g * depth)`, infinite for infinite depth.

```jldoctest
julia> using WaterWaveBase

julia> phase_speed(0, 4, 9)
6.0
```
"""
function phase_speed(k::Real, depth::Real, g::Real;
                     surface_tension::Real = zero(g), density::Union{Nothing, Real} = nothing)
    k, d, g, σ, ρ = wave_parameters(k, depth, g, surface_tension, density)
    iszero(k) && isinf(d) && return d
    c, _, e = wave_speed(k, d, g, σ, ρ)
    return iszero(e) ? c : ldexp_safe(c, e)
end

"""
    group_speed(k, depth, g; surface_tension = 0, density = nothing)

Return the positive speed of a narrow wave packet, `dω/dk` in m/s. Give
wavenumber magnitude in rad/m, depth in metres and positive gravity in m/s².
Surface tension in N/m and density in kg/m³ follow `linear_dispersion`.
At `k = 0` the speed tends to `sqrt(g * depth)`, infinite in deep water.
In deep water a packet of pure gravity waves moves half as fast as its crests,
see [Craik (2005)](@cite:Craik2005), p. 36,
[Whitham (1974)](@cite:Whitham1974), pp. 403–405, and
[Lannes (2013)](@cite:Lannes2013), p. 22.

```jldoctest
julia> using WaterWaveBase

julia> group_speed(4, Inf, 1), phase_speed(4, Inf, 1)
(0.25, 0.5)
```
"""
function group_speed(k::Real, depth::Real, g::Real;
                     surface_tension::Real = zero(g), density::Union{Nothing, Real} = nothing)
    k, d, g, σ, ρ = wave_parameters(k, depth, g, surface_tension, density)
    iszero(k) && isinf(d) && return d
    c, share, e = wave_speed(k, d, g, σ, ρ)
    # The logarithmic derivative of ω, which avoids the difference 1 − tanh(x)² in deep water.
    x = k * d
    depth_term = iszero(x) ? one(x) / 2 : isinf(x) ? zero(x) : x / sinh(2x)
    speed = c * (one(k) / 2 + share + depth_term)
    return iszero(e) ? speed : ldexp_safe(speed, e)
end

"""
    wavenumber(ω, depth, g; surface_tension = 0, density = nothing)

Return the wavenumber magnitude `k` in rad/m of a small wave of angular
frequency `ω ⩾ 0` in rad/s. For a wave of period `T` in seconds write
`ω = 2π/T`, and the wavelength is `2π/k`. The function inverts
[`linear_dispersion`](@ref) (the gravity–capillary relation of
[Whitham (1974)](@cite:Whitham1974), p. 403, Eq. (12.1)) and takes the same
depth, gravity, surface tension and density. Zero frequency gives zero
wavenumber. If the result would vanish or overflow, change units or use a
wider type.

```jldoctest
julia> using WaterWaveBase

julia> k = wavenumber(2π/12, 15, 9.81); round(2π/k; digits = 2)
135.35
```
"""
function wavenumber(ω::Real, depth::Real, g::Real;
                    surface_tension::Real = zero(g), density::Union{Nothing, Real} = nothing)
    ω, d, g, σ, ρ = wave_parameters(ω, depth, g, surface_tension, density, "angular frequency ω")
    iszero(ω) && return zero(ω)
    T = typeof(ω)
    W = T === Float16 || T === Float32 ? Float64 : T
    y, s = scaled_wavenumber(W(ω), W(d), W(g), W(σ), W(ρ))
    k = T(ldexp_safe(y, s))
    isfinite(k) && k > 0 && return k
    throw(ArgumentError(lazy"At ω = $ω the wavenumber vanishes or overflows in $T. Change units or use a wider type such as BigFloat."))
end

# Put k = 2^s y. Match the larger restoring term to ω², using powers of
# two and min(1, kd) for tanh(kd). Widen before adding BigFloat exponents.
function scaled_wavenumber(ω, d, g, σ, ρ)
    mω, eω = frexp(ω)
    mg, eg = frexp(g)
    mσ, eσ = frexp(σ)
    mρ, eρ = frexp(ρ)
    md, ed = isinf(d) ? (d, 0) : frexp(d)
    G = 2 * widen(eω) - eg
    C = 2 * widen(eω) - eσ + eρ
    s = isinf(d) ? G : max(G, fld(G - ed, 2))
    if !iszero(σ)
        t = fld(C, 3)
        s = min(s, isinf(d) ? t : max(t, fld(C - ed, 4)))
    end

    # Both exponents after scaling are nonpositive. Drop a term only
    # when even multiplication by 16^4 leaves it below 2^(-2p).
    p = precision(typeof(ω))
    h = isinf(d) ? 0 : min(0, s + ed)
    a = s + h - G
    b = 3s + h - C
    A = a < -2p - 16 ? zero(g) : ldexp_safe(mg, a)
    B = iszero(σ) || b < -2p - 16 ? zero(σ) : ldexp_safe(mσ / mρ, b)
    r = isinf(d) ? p + 6 : s + ed
    x = abs(r) > p + 5 ? md : ldexp_safe(md, r)

    lo, hi = one(ω) / 16, 16one(ω)
    target = mω * mω
    for _ in 1:p+8
        y = (lo + hi) / 2
        # Evaluate 2^(-h) tanh(kd) or its shallow or deep limit.
        factor = r < -p - 5 ? md * y : r > p + 5 ? one(y) : ldexp_safe(tanh(x * y), -h)
        value = (A + B * y * y) * y * factor
        value == target && return y, s
        if value < target
            lo = y
        else
            hi = y
        end
    end
    return (lo + hi) / 2, s
end
