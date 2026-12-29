# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Internal helpers for mixed-precision escalation and conditioning bounds.

@inline concrete_float_type(::AbstractString, ::Type{Float16}) = Float16
@inline concrete_float_type(::AbstractString, ::Type{Float32}) = Float32
@inline concrete_float_type(::AbstractString, ::Type{Float64}) = Float64

function concrete_float_type(name::AbstractString, T::Type)
    isconcretetype(T) && T <: AbstractFloat && return T
    throw(ArgumentError(lazy"Got $name = $T. Give a concrete subtype of AbstractFloat such as Float32, Float64 or BigFloat."))
end

function positive_ratio(name::AbstractString, x::Real)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Give a finite positive number."))
    xf = Float64(x)
    x > 0 && isfinite(x) && xf > 0 && isfinite(xf) ||
        throw(ArgumentError(lazy"Got $name = $x. Give a finite positive number."))
    return xf
end

function unit_interval_ratio(name::AbstractString, x::Real; open_upper::Bool = false)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Give a number in (0, 1)."))
    xf = Float64(x)
    ok = open_upper ? (0 < x < 1 && 0 < xf < 1) : (0 < x <= 1 && 0 < xf <= 1)
    ok && isfinite(x) || throw(ArgumentError(
        open_upper ? lazy"Got $name = $x. Give a finite number with 0 < $name < 1." :
                     lazy"Got $name = $x. Give a finite number with 0 < $name ⩽ 1."))
    return xf
end

function check_open_unit_interval(name::AbstractString, x::Real)
    x isa Bool && throw(ArgumentError(lazy"Got $name = $x (Bool). Give a finite number with 0 < $name < 1."))
    isfinite(x) && 0 < x < 1 ||
        throw(ArgumentError(lazy"Got $name = $x. Give a finite number with 0 < $name < 1."))
    return x
end

# Exact thread-safe check of the normwise conditioning inequality
#     B(u, κ; c_b) <= τ  <==>  (2 + τ) * c_b * κ * u <= τ  <==>  2 c_b κ u / τ + c_b κ u <= 1
# using exact dyadic triples (num, exp2, den) without touching BigFloat global precision.
@noinline function exact_cond_bound_le(
    nu::BigInt, eu::Int128, du::BigInt,
    nκ::BigInt, eκ::Int128, dκ::BigInt,
    nτ::BigInt, eτ::Int128, dτ::BigInt,
    nc::BigInt, ec::Int128, dc::BigInt,
)::Bool
    # X = (2 * nc * nκ * nu * dτ) / (dc * dκ * du * nτ) * 2^(ec + eκ + eu - eτ)
    # Y = (nc * nκ * nu) / (dc * dκ * du) * 2^(ec + eκ + eu)
    # Check X + Y <= 1 (exact). Note 0 < τ implies Y > 0, so X >= 1 => X + Y > 1.
    nc_nκ_nu = nc * nκ * nu
    dc_dκ_du = dc * dκ * du
    A = nc_nκ_nu * dτ
    B = dc_dκ_du * nτ
    E1 = ec + eκ + eu - eτ + Int128(1)
    # Compare X = (A / B) * 2^E1 against 1.
    compare_dyadic_int(A, E1, B, Int128(0)) >= 0 && return false
    # Compute exact gap 1 - X = (gap_num / B) * 2^min(0, E1).
    # First check whether (1 + τ/2) * X <= 1 quickly when τ < 1 (so 3/2 * X <= 1 => X + Y < 1).
    if compare_dyadic_int(nτ, eτ, dτ, Int128(0)) < 0
        compare_dyadic_int(BigInt(3) * A, E1, B, Int128(1)) <= 0 && return true
    end
    # Since X < 1 and (for τ < 1) X > 2/3, the exponent shift E1 is bounded by bitlengths.
    # For arbitrary τ >= 1 (not used by required_precision_bits, safe if ever called), guard shift:
    top_A = Int128(ndigits(A; base = 2)) + E1
    top_B = Int128(ndigits(B; base = 2))
    # If X <= 1/2 (top_A < top_B) and Y <= 1/2, X + Y <= 1 immediately; otherwise compute exact gap.
    if top_A + Int128(1) < top_B
        # X < 1/2, so 1 - X > 1/2. Check Y <= 1/2 first; if Y < 1/2 then X + Y < 1.
        compare_dyadic_int(nc_nκ_nu, ec + eκ + eu + Int128(1), dc_dκ_du, Int128(0)) <= 0 && return true
    end
    # Exact gap 1 - X = (B * 2^0 - A * 2^E1) / B.
    if E1 <= Int128(0)
        shift = -E1
        gap_num = (B << Int(shift)) - A
        gap_e = E1
    else
        gap_num = B - (A << Int(E1))
        gap_e = Int128(0)
    end
    # Y <= 1 - X  <==>  (nc_nκ_nu * nτ / B) * 2^(ec + eκ + eu) <= (gap_num / B) * 2^gap_e
    return compare_dyadic_int(nc_nκ_nu * nτ, ec + eκ + eu, gap_num, gap_e) <= 0
end

@noinline function exact_cond_bound_le(::Type{T}, condition_number::Real,
                                       target_accuracy::Real, backward_factor::Real)::Bool where {T <: AbstractFloat}
    isinf(condition_number) && return false
    nu, eu, du = exact_dyadic(unit_roundoff(T))
    nκ, eκ, dκ = exact_dyadic(condition_number)
    nτ, eτ, dτ = exact_dyadic(target_accuracy)
    nc, ec, dc = exact_dyadic(backward_factor)
    return exact_cond_bound_le(nu, eu, du, nκ, eκ, dκ, nτ, eτ, dτ, nc, ec, dc)
end

@noinline function exact_cond_bound_le_scaled(::Type{T}, condition_number::Real,
                                              warning_fraction::Float64, target_accuracy::Float64,
                                              backward_factor::Real)::Bool where {T <: AbstractFloat}
    isinf(condition_number) && return false
    nu, eu, du = exact_dyadic(unit_roundoff(T))
    nκ, eκ, dκ = exact_dyadic(condition_number)
    nw, ew, dw = exact_dyadic(warning_fraction)
    nt, et, dt = exact_dyadic(target_accuracy)
    nc, ec, dc = exact_dyadic(backward_factor)
    return exact_cond_bound_le(nu, eu, du, nκ, eκ, dκ, nw * nt, ew + et, dw * dt, nc, ec, dc)
end

@inline ieee_roundoff(::Type{Float16}) = 0.00048828125 # 2^-11
@inline ieee_roundoff(::Type{Float32}) = 5.960464477539063e-8 # 2^-24
@inline ieee_roundoff(::Type{Float64}) = 1.1102230246251565e-16 # 2^-53

# Compare unit roundoffs of two concrete floating-point types without assuming a mutual promote_rule.
@inline function roundoff_gt(::Type{T1}, ::Type{T2}) where {T1 <: AbstractFloat, T2 <: AbstractFloat}
    T1 === T2 && return false
    if T1 <: Base.IEEEFloat && T2 <: Base.IEEEFloat
        return ieee_roundoff(T1) > ieee_roundoff(T2)
    end
    u1, u2 = unit_roundoff(T1), unit_roundoff(T2)
    P = promote_type(T1, T2)
    if isconcretetype(P) && P <: AbstractFloat
        return P(u1) > P(u2)
    end
    return BigFloat(u1) > BigFloat(u2)
end

@inline safe_promote(::Type{Float64}, ::Type{Float16}) = Float64
@inline safe_promote(::Type{Float64}, ::Type{Float32}) = Float64
@inline safe_promote(::Type{Float64}, ::Type{Float64}) = Float64

@inline function safe_promote(::Type{A}, ::Type{B}) where {A <: AbstractFloat, B <: AbstractFloat}
    P = promote_type(A, B)
    return isconcretetype(P) && P <: AbstractFloat ? P : BigFloat
end

@inline float_metric_type(::Type{Nothing}) = Float64
@inline float_metric_type(::Type{X}) where {X <: Real} = float(X)

@inline metric_type(::Type{T}) where {T <: AbstractFloat} = safe_promote(Float64, T)
@inline metric_type(::Type{T}, ::Type{A}) where {T <: AbstractFloat, A} =
    safe_promote(metric_type(T), float_metric_type(A))
@inline metric_type(::Type{T}, ::Type{A}, ::Type{B}) where {T <: AbstractFloat, A, B} =
    safe_promote(metric_type(T, A), float_metric_type(B))
@inline metric_type(::Type{T}, ::Type{A}, ::Type{B}, ::Type{C}) where {T <: AbstractFloat, A, B, C} =
    safe_promote(metric_type(T, A, B), float_metric_type(C))

"""
    unit_roundoff(T = Float64)
    unit_roundoff(x)

Return the unit roundoff `u(T) = eps(one(T)) / 2` in floating-point type `T`
(or the type of `x`). In IEEE binary arithmetic with `p` significand bits,
`u(T) = 2^(−p)` bounds the relative error of rounding any real number in range
to the nearest element of `T`, see [Higham (2002)](@cite:Higham2002),
pp. 37–38, Theorem 2.2.

```jldoctest
using WaterWaveBase
unit_roundoff(Float32), unit_roundoff(Float64)

# output
(5.9604645f-8, 1.1102230246251565e-16)
```
"""
@inline unit_roundoff(::Type{Float16}) = ldexp(Float16(1), -11)
@inline unit_roundoff(::Type{Float32}) = ldexp(1.0f0, -24)
@inline unit_roundoff(::Type{Float64}) = ldexp(1.0, -53)

function unit_roundoff(::Type{T} = Float64) where {T <: AbstractFloat}
    concrete_float_type("floating-point type T", T)
    return eps(T) / T(2)
end

unit_roundoff(x::AbstractFloat) = unit_roundoff(typeof(x))

"""
    accumulator_precision(T, min_type = Float64)
    accumulator_precision(x, min_type = Float64)

Return the floating-point type used for time clocks, global energy or volume
sums and gauge accumulations when wave fields run in type `T` (or `eltype(x)`).
The result never narrows below `min_type`: it returns `min_type` whenever
`unit_roundoff(T) > unit_roundoff(min_type)`, and `T` otherwise. Extended
accumulation suppresses summation rounding error across large grids and matches
reduced-precision shallow-water mitigation strategies, see
[Higham (2002)](@cite:Higham2002), pp. 63–64, Lemma 3.1, and
[Klöwer et al. (2020)](@cite:Klower2020), pp. 1 and 12–15.

```jldoctest
using WaterWaveBase
accumulator_precision(Float32), accumulator_precision(BigFloat)

# output
(Float64, BigFloat)
```
"""
function accumulator_precision(::Type{T}, min_type::Type{<:AbstractFloat} = Float64) where {T <: AbstractFloat}
    concrete_float_type("floating-point type T", T)
    concrete_float_type("min_type", min_type)
    return roundoff_gt(T, min_type) ? min_type : T
end

accumulator_precision(x::AbstractFloat, min_type::Type{<:AbstractFloat} = Float64) =
    accumulator_precision(typeof(x), min_type)

accumulator_precision(x::Union{AbstractWaveDomain, AbstractWaveProblem, AbstractWaveState},
                      min_type::Type{<:AbstractFloat} = Float64) =
    accumulator_precision(eltype(x), min_type)

@inline function conditioning_error_bound_core(::Type{T}, condition_number::Real,
                                               backward_factor::Real) where {T <: AbstractFloat}
    concrete_float_type("floating-point type T", T)
    condition_number isa Bool &&
        throw(ArgumentError(lazy"Got condition_number = $condition_number (Bool). Give a value ⩾ 1."))
    !isnan(condition_number) && condition_number >= 1 ||
        throw(ArgumentError(lazy"Got condition_number = $condition_number. Give a condition number ⩾ 1 (or Inf for a singular system)."))
    backward_factor isa Bool &&
        throw(ArgumentError(lazy"Got backward_factor = $backward_factor (Bool). Give a finite value ⩾ 1."))
    isfinite(backward_factor) && backward_factor >= 1 ||
        throw(ArgumentError(lazy"Got backward_factor = $backward_factor. Give a finite value ⩾ 1."))
    W = metric_type(T, typeof(condition_number), typeof(backward_factor))
    isinf(condition_number) && return W(Inf)
    u = W(unit_roundoff(T))
    κ = W(condition_number)
    cb = W(backward_factor)
    ε = cb * u
    ek = ε * κ
    (!isfinite(ek) || ek >= one(W)) && return W(Inf)
    return (W(2) * ek) / (one(W) - ek)
end

"""
    conditioning_error_bound(T, condition_number; backward_factor = 1)

Return the normwise relative forward-error bound
`2 ε κ / (1 − ε κ)` for a linear or covariance system of condition number
`κ = condition_number ⩾ 1` solved in floating-point type `T` with relative
backward error `ε = backward_factor * unit_roundoff(T)`, see
[Higham (2002)](@cite:Higham2002), pp. 120–121, Theorem 7.2. When `ε κ ⩾ 1` (or
`κ = Inf`), return `Inf`. Set `backward_factor ⩾ 1` to include a dimension- or
algorithm-dependent backward-error multiplier.

```jldoctest
using WaterWaveBase
round(conditioning_error_bound(Float32, 100); sigdigits = 4), isinf(conditioning_error_bound(Float32, 1e8))

# output
(1.192e-5, true)
```
"""
@inline conditioning_error_bound(::Type{T}, condition_number::Real;
                                 backward_factor::Real = 1) where {T <: AbstractFloat} =
    conditioning_error_bound_core(T, condition_number, backward_factor)

"""
    required_precision_bits(condition_number, target_accuracy; backward_factor = 1)

Return the smallest positive integer number of binary significand bits `p`
whose unit roundoff `u = 2^(−p)` satisfies the normwise forward-error bound
`2 ε κ / (1 − ε κ) ⩽ τ` of [Higham (2002)](@cite:Higham2002), pp. 120–121,
Theorem 7.2, where `ε = backward_factor * u`, `κ = condition_number ⩾ 1` and
`τ = target_accuracy ∈ (0, 1)`. Equivalently,
`p = max(1, ceil(Int, log2((2 + τ) * backward_factor * κ / τ)))`.

```jldoctest
using WaterWaveBase
required_precision_bits(100, 1e-4), required_precision_bits(1e13, 1e-4)

# output
(21, 58)
```
"""
function required_precision_bits(condition_number::Real, target_accuracy::Real;
                                 backward_factor::Real = 1)
    condition_number isa Bool &&
        throw(ArgumentError(lazy"Got condition_number = $condition_number (Bool). Give a finite value ⩾ 1."))
    isfinite(condition_number) && condition_number >= 1 ||
        throw(ArgumentError(lazy"Got condition_number = $condition_number. Give a finite condition number ⩾ 1."))
    target_accuracy isa Bool &&
        throw(ArgumentError(lazy"Got target_accuracy = $target_accuracy (Bool). Give a finite value in (0, 1)."))
    isfinite(target_accuracy) && 0 < target_accuracy < 1 ||
        throw(ArgumentError(lazy"Got target_accuracy = $target_accuracy. Give a finite target accuracy with 0 < target_accuracy < 1."))
    backward_factor isa Bool &&
        throw(ArgumentError(lazy"Got backward_factor = $backward_factor (Bool). Give a finite value ⩾ 1."))
    isfinite(backward_factor) && backward_factor >= 1 ||
        throw(ArgumentError(lazy"Got backward_factor = $backward_factor. Give a finite value ⩾ 1."))

    # Zero-allocation fast path for ordinary IEEE/Int inputs far from an integer boundary.
    if condition_number isa Union{Float16, Float32, Float64, Int8, Int16, Int32, Int64, UInt8, UInt16, UInt32, UInt64} &&
       target_accuracy isa Union{Float16, Float32, Float64} &&
       backward_factor isa Union{Float16, Float32, Float64, Int8, Int16, Int32, Int64, UInt8, UInt16, UInt32, UInt64}
        κ = Float64(condition_number)
        τ = Float64(target_accuracy)
        cb = Float64(backward_factor)
        if isfinite(κ) && isfinite(τ) && isfinite(cb) && τ > 0
            mk, ek = frexp(κ)
            mc, ec = frexp(cb)
            mn, en = frexp(2.0 + τ)
            mt, et = frexp(τ)
            ratio = (mn * mc * mk) / mt
            e_sum = widen(en) + widen(ec) + widen(ek) - widen(et)
            if abs(e_sum) < Int128(1_000_000)
                log2_val = log2(ratio) + Float64(e_sum)
                if abs(log2_val - round(log2_val)) > 1e-7
                    return max(1, ceil(Int, log2_val))
                end
            end
        end
    end
    return refine_precision_bits_exact(condition_number, target_accuracy, backward_factor)
end

@noinline function refine_precision_bits_exact(condition_number::Real,
                                               target_accuracy::Real, backward_factor::Real)::Int
    nκ, eκ, dκ = exact_dyadic(condition_number)
    nτ, eτ, dτ = exact_dyadic(target_accuracy)
    nc, ec, dc = exact_dyadic(backward_factor)
    # Leading-term binary exponent for 2 * c_b * κ / τ; true value lies in (X, 3/2 * X).
    num_x = nc * nκ * dτ
    den_x = dc * dκ * nτ
    e_x = ec + eκ - eτ + Int128(1)
    p = max(Int128(1), Int128(ndigits(num_x; base = 2)) - Int128(ndigits(den_x; base = 2)) + e_x)
    one_bi = BigInt(1)
    while p > Int128(1) && exact_cond_bound_le(one_bi, -(p - Int128(1)), one_bi, nκ, eκ, dκ, nτ, eτ, dτ, nc, ec, dc)
        p -= Int128(1)
    end
    while !exact_cond_bound_le(one_bi, -p, one_bi, nκ, eκ, dκ, nτ, eτ, dτ, nc, ec, dc)
        p += Int128(1)
    end
    p <= Int128(typemax(Int)) || throw(ArgumentError(
        lazy"Required significand bit count $p exceeds typemax(Int)."))
    return Int(p)
end

"""
    spectral_tail_ratio(k, variance; tail_fraction = 1 // 3)

Return the share of non-mean modal energy lying in the upper band of active
wavenumbers, `k ⩾ (1 − tail_fraction) * k_max`, where `k_max = maximum(k)`.
The arrays `k` (wavenumber magnitudes `⩾ 0`) and `variance` (nonnegative modal
energies or squared amplitudes on any common scale) must have the same size,
matching [`check_regime`](@ref). The mean mode `k = 0` is excluded, and an
empty or zero-energy spectrum returns `0`.

```jldoctest
using WaterWaveBase
k = collect(0:9)
v = [10.0; [0.5^j for j in 1:9]]
round(spectral_tail_ratio(k, v); sigdigits = 4)

# output
0.02935
```
"""
function spectral_tail_ratio(k::AbstractArray{<:Real}, variance::AbstractArray{<:Real};
                             tail_fraction::Real = 1 // 3)
    size(k) == size(variance) || throw(DimensionMismatch(
        lazy"Got wavenumbers of size $(size(k)) and variances of size $(size(variance)). Give each mode its variance."))
    check_open_unit_interval("tail_fraction", tail_fraction)
    W = promote_type(Float64, float(eltype(k)), float(eltype(variance)))
    k_max = zero(W)
    k_max_orig = zero(eltype(k))
    has_k = false
    for (q, v) in zip(k, variance)
        qf = nonnegative(W, "wavenumber magnitude k", q)
        nonnegative(W, "variance", v)
        if !has_k || q > k_max_orig
            k_max_orig = q
            k_max = qf
            has_k = true
        end
    end
    iszero(k_max) && return zero(W)
    return tail_share(W, k, variance, k_max, k_max_orig, tail_fraction)
end

@noinline function exact_in_tail(q::Real, k_max_orig::Real, tail_fraction::Real)::Bool
    nq, eq, dq = exact_dyadic(q)
    nm, em, dm = exact_dyadic(k_max_orig)
    compare_dyadic(nq, eq, dq, nm, em, dm) >= 0 && return true
    nt, et, dt = exact_dyadic(tail_fraction)
    # Branch on tail_fraction < 1/2 vs >= 1/2 so shifts stay bounded by bit lengths even at extreme exponents.
    if compare_dyadic_int(nt, et + Int128(1), dt, Int128(0)) < 0
        # tail_fraction < 1/2 => q >= (1 - t) * m  <==>  m - q <= t * m.
        # If q <= m/2 then q < (1 - t) * m immediately since 1 - t > 1/2.
        compare_dyadic(nq, eq + Int128(1), dq, nm, em, dm) <= 0 && return false
        # Now m/2 < q < m, so |em - eq| is bounded by bit lengths; form exact diff = m - q > 0.
        um = nm * dq
        uq = nq * dm
        if em >= eq
            diff_n = (um << Int(em - eq)) - uq
            diff_e = eq
        else
            diff_n = um - (uq << Int(eq - em))
            diff_e = em
        end
        # diff_n / (dm * dq) * 2^diff_e <= (nt * nm) / (dt * dm) * 2^(et + em)
        return compare_dyadic(diff_n, diff_e, dq, nt * nm, et + em, dt) <= 0
    end
    # tail_fraction >= 1/2 => 1/2 <= t < 1, so |et| is bounded by bit lengths; form exact 1 - t.
    if et <= Int128(0)
        keep_n = (dt << Int(-et)) - nt
        keep_e = et
    else
        keep_n = dt - (nt << Int(et))
        keep_e = Int128(0)
    end
    return compare_dyadic(nq, eq, dq, keep_n * nm, keep_e + em, dt * dm) >= 0
end

function tail_share(::Type{W}, k, variance, k_max::W, k_max_orig::Real,
                    tail_fraction::Real) where {W <: AbstractFloat}
    k_cut = tail_fraction isa Rational ?
        (k_max / W(denominator(tail_fraction))) * W(denominator(tail_fraction) - numerator(tail_fraction)) :
        (one(W) - W(tail_fraction)) * k_max
    tol = W(16) * eps(W) * k_max

    total = zero(W)
    tail = zero(W)
    max_v = zero(W)
    for (q, v) in zip(k, variance)
        qf = W(q)
        iszero(qf) && continue
        vf = W(v)
        iszero(vf) && continue
        vf > max_v && (max_v = vf)
        total += vf
        in_tail = abs(qf - k_cut) <= tol ? exact_in_tail(q, k_max_orig, tail_fraction) : (qf >= k_cut)
        in_tail && (tail += vf)
    end
    if isinf(total) && isfinite(max_v) && max_v > zero(W)
        _, max_e = frexp(max_v)
        scale_shift = -max_e
        total = zero(W)
        tail = zero(W)
        for (q, v) in zip(k, variance)
            qf = W(q)
            iszero(qf) && continue
            vf = ldexp_safe(W(v), scale_shift)
            iszero(vf) && continue
            total += vf
            in_tail = abs(qf - k_cut) <= tol ? exact_in_tail(q, k_max_orig, tail_fraction) : (qf >= k_cut)
            in_tail && (tail += vf)
        end
    end
    iszero(total) && return zero(W)
    return min(one(W), tail / total)
end

"""
    PrecisionPolicy(; ladder = (Float32, Float64, BigFloat),
                      mode = :escalate,
                      energy_drift_warn = 1e-4,
                      energy_drift_escalate = 1e-3,
                      spectral_tail_warn = 1e-4,
                      spectral_tail_escalate = 1e-2,
                      target_accuracy = 1e-4,
                      warning_fraction = 0.1,
                      backward_factor = 1.0,
                      accumulator_min = Float64)

Configure automatic mixed-precision monitoring and escalation for a solver or
time stepper. The `ladder` lists concrete floating-point types in strictly
increasing precision (strictly decreasing [`unit_roundoff`](@ref)); external
extended-precision types such as `Double64` can be inserted between `Float64`
and `BigFloat` without adding dependencies to WaterWaveBase.

The `mode` is `:escalate` (promote on trigger), `:warn` (cap decisions at
`:warn` without promoting) or `:off` (record metrics silently and keep the
current precision). The fields `energy_drift_warn` and `energy_drift_escalate`
bound relative Hamiltonian drift `|ℋ(t) − ℋ(0)| / ℋ_ref`,
`spectral_tail_warn` and `spectral_tail_escalate` bound the high-wavenumber
energy share from [`spectral_tail_ratio`](@ref), and `target_accuracy` bounds
the normwise forward error from [`conditioning_error_bound`](@ref) (warning
above `warning_fraction * target_accuracy`, following
[Higham (2002)](@cite:Higham2002), pp. 120–121). Time clocks and global sums
use at least `accumulator_min`, following [Higham (2002)](@cite:Higham2002),
pp. 63–64, and [Klöwer et al. (2020)](@cite:Klower2020), pp. 1 and 12–15.

```jldoctest
using WaterWaveBase
policy = PrecisionPolicy(; ladder = (Float32, Float64, BigFloat), target_accuracy = 1e-5)
policy.mode, policy.accumulator_min

# output
(:escalate, Float64)
```
"""
struct PrecisionPolicy{N}
    ladder::NTuple{N, DataType}
    mode::Symbol
    energy_drift_warn::Float64
    energy_drift_escalate::Float64
    spectral_tail_warn::Float64
    spectral_tail_escalate::Float64
    target_accuracy::Float64
    warning_fraction::Float64
    backward_factor::Float64
    accumulator_min::DataType

    function PrecisionPolicy(
        ladder::NTuple{N, Type},
        mode::Symbol,
        energy_drift_warn::Real,
        energy_drift_escalate::Real,
        spectral_tail_warn::Real,
        spectral_tail_escalate::Real,
        target_accuracy::Real,
        warning_fraction::Real,
        backward_factor::Real,
        accumulator_min::Type,
    ) where {N}
        N >= 1 || throw(ArgumentError("Got an empty precision ladder. Provide at least one concrete floating-point type such as (Float32, Float64, BigFloat)."))
        checked = ntuple(i -> concrete_float_type("ladder[$i]", ladder[i]), N)
        for i in 1:(N - 1)
            roundoff_gt(checked[i], checked[i + 1]) || throw(ArgumentError(
                lazy"Got ladder = $checked, which is not strictly increasing in precision at position $i ($(checked[i]) to $(checked[i + 1])). Order types by strictly decreasing unit_roundoff."))
        end
        mode in (:escalate, :warn, :off) || throw(ArgumentError(
            lazy"Got mode = :$mode. Choose :escalate, :warn or :off."))
        edw = positive_ratio("energy_drift_warn", energy_drift_warn)
        ede = positive_ratio("energy_drift_escalate", energy_drift_escalate)
        edw <= ede || throw(ArgumentError(
            lazy"Got energy_drift_warn = $edw > energy_drift_escalate = $ede. Require energy_drift_warn ⩽ energy_drift_escalate."))
        stw = unit_interval_ratio("spectral_tail_warn", spectral_tail_warn)
        ste = unit_interval_ratio("spectral_tail_escalate", spectral_tail_escalate)
        stw <= ste || throw(ArgumentError(
            lazy"Got spectral_tail_warn = $stw > spectral_tail_escalate = $ste. Require spectral_tail_warn ⩽ spectral_tail_escalate."))
        tau = unit_interval_ratio("target_accuracy", target_accuracy; open_upper = true)
        wf = unit_interval_ratio("warning_fraction", warning_fraction)
        backward_factor isa Bool &&
            throw(ArgumentError(lazy"Got backward_factor = $backward_factor (Bool). Give a finite value ⩾ 1."))
        bf = Float64(backward_factor)
        isfinite(backward_factor) && backward_factor >= 1 && isfinite(bf) && bf >= 1 ||
            throw(ArgumentError(lazy"Got backward_factor = $backward_factor. Give a finite value ⩾ 1."))
        acc = concrete_float_type("accumulator_min", accumulator_min)
        return new{N}(checked, mode, edw, ede, stw, ste, tau, wf, bf, acc)
    end
end

function PrecisionPolicy(;
    ladder::Tuple{Vararg{Type}} = (Float32, Float64, BigFloat),
    mode::Symbol = :escalate,
    energy_drift_warn::Real = 1e-4,
    energy_drift_escalate::Real = 1e-3,
    spectral_tail_warn::Real = 1e-4,
    spectral_tail_escalate::Real = 1e-2,
    target_accuracy::Real = 1e-4,
    warning_fraction::Real = 0.1,
    backward_factor::Real = 1.0,
    accumulator_min::Type = Float64,
)
    return PrecisionPolicy(
        ladder, mode,
        energy_drift_warn, energy_drift_escalate,
        spectral_tail_warn, spectral_tail_escalate,
        target_accuracy, warning_fraction, backward_factor,
        accumulator_min,
    )
end

"""
    PrecisionVerdict

Decision returned by [`assess_precision`](@ref). The field `action` is one of
`:keep`, `:warn`, `:escalate` or `:exhausted`; `current_type` is the scalar
type inspected; `target_type` is the recommended scalar type;
`accumulator_type` is the non-narrowing accumulator type for `target_type`;
`reasons` is a tuple of triggered monitor symbols (`:energy_drift`,
`:spectral_tail`, `:condition_number`); and `energy_drift`, `spectral_tail`,
`condition_number` and `conditioning_bound` record the evaluated metrics.

```jldoctest
using WaterWaveBase
v = assess_precision(Float32; condition_number = 5000)
v isa PrecisionVerdict && (v.action, v.target_type, v.reasons) == (:escalate, Float64, (:condition_number,))

# output
true
```
"""
struct PrecisionVerdict{M <: AbstractFloat, R <: Tuple{Vararg{Symbol}}}
    action::Symbol
    current_type::DataType
    target_type::DataType
    accumulator_type::DataType
    reasons::R
    energy_drift::Union{Nothing, M}
    spectral_tail::Union{Nothing, M}
    condition_number::Union{Nothing, M}
    conditioning_bound::Union{Nothing, M}

    function PrecisionVerdict(
        ::Type{M},
        action::Symbol,
        current_type::Type{<:AbstractFloat},
        target_type::Type{<:AbstractFloat},
        accumulator_type::Type{<:AbstractFloat},
        reasons::R,
        energy_drift::Union{Nothing, M},
        spectral_tail::Union{Nothing, M},
        condition_number::Union{Nothing, M},
        conditioning_bound::Union{Nothing, M},
    ) where {M <: AbstractFloat, R <: Tuple{Vararg{Symbol}}}
        return new{M, R}(
            action, current_type, target_type, accumulator_type, reasons,
            energy_drift, spectral_tail, condition_number, conditioning_bound,
        )
    end
end

# Construct canonical subset of (:energy_drift, :spectral_tail, :condition_number) without allocations.
@inline function trigger_reasons(e::Bool, s::Bool, c::Bool)
    if e
        if s
            return c ? (:energy_drift, :spectral_tail, :condition_number) : (:energy_drift, :spectral_tail)
        else
            return c ? (:energy_drift, :condition_number) : (:energy_drift,)
        end
    elseif s
        return c ? (:spectral_tail, :condition_number) : (:spectral_tail,)
    else
        return c ? (:condition_number,) : ()
    end
end

function cond_exceeds_accuracy(::Type{T}, condition_number::Real,
                               policy::PrecisionPolicy, cb_approx::AbstractFloat)::Bool where {T <: AbstractFloat}
    isinf(condition_number) && return true
    isinf(cb_approx) && return true
    τ = oftype(cb_approx, policy.target_accuracy)
    diff = cb_approx >= τ ? cb_approx - τ : τ - cb_approx
    scale = one(cb_approx) >= τ ? one(cb_approx) : τ
    if diff <= oftype(cb_approx, 64) * eps(typeof(cb_approx)) * scale
        return !exact_cond_bound_le(T, condition_number, policy.target_accuracy, policy.backward_factor)
    end
    return cb_approx > τ
end

function cond_exceeds_warning(::Type{T}, condition_number::Real,
                              policy::PrecisionPolicy, cb_approx::AbstractFloat)::Bool where {T <: AbstractFloat}
    isinf(condition_number) && return true
    isinf(cb_approx) && return true
    wτ = oftype(cb_approx, policy.warning_fraction) * oftype(cb_approx, policy.target_accuracy)
    diff = cb_approx >= wτ ? cb_approx - wτ : wτ - cb_approx
    scale = one(cb_approx) >= wτ ? one(cb_approx) : wτ
    if diff <= oftype(cb_approx, 64) * eps(typeof(cb_approx)) * scale
        return !exact_cond_bound_le_scaled(T, condition_number, policy.warning_fraction,
                                           policy.target_accuracy, policy.backward_factor)
    end
    return cb_approx > wτ
end

function select_target_type(::Type{T}, policy::PrecisionPolicy, escalate_cond::Bool,
                            condition_number) where {T <: AbstractFloat}
    first_higher = nothing
    last_higher = nothing
    for R in policy.ladder
        if roundoff_gt(T, R)
            isnothing(first_higher) && (first_higher = R)
            last_higher = R
            if escalate_cond
                b = conditioning_error_bound(R, condition_number; backward_factor = policy.backward_factor)
                if !cond_exceeds_accuracy(R, condition_number, policy, b)
                    return R
                end
            else
                return R
            end
        end
    end
    return escalate_cond ? last_higher : first_higher
end

"""
    assess_precision(T, policy = PrecisionPolicy();
                    energy_drift = nothing,
                    spectral_tail = nothing,
                    condition_number = nothing)
    assess_precision(x, policy = PrecisionPolicy(); kwargs...)

Evaluate mixed-precision health indicators for scalar type `T` (or `eltype(x)`
for a domain, problem or state) under `policy`, returning a
[`PrecisionVerdict`](@ref). Pass any subset of the dimensionless indicators
`energy_drift ⩾ 0` (`|ℋ(t) − ℋ(0)| / ℋ_ref`, allowing `Inf` on overflow),
`spectral_tail ∈ [0, 1]` (from [`spectral_tail_ratio`](@ref)) and
`condition_number ⩾ 1` (allowing `Inf` for a singular matrix).

When `policy.mode === :escalate` and any monitor crosses its escalation limit,
`assess_precision` picks the lowest higher-precision rung in `policy.ladder`
satisfying the conditioning bound (or the next rung when only drift or tail
energy triggered, or the highest available rung if none suffices). When no
higher rung exists in `policy.ladder`, `action` is `:exhausted`.

```jldoctest
using WaterWaveBase
p = PrecisionPolicy(; ladder = (Float32, Float64, BigFloat))
v1 = assess_precision(Float32, p; energy_drift = 1e-5, condition_number = 20)
v2 = assess_precision(Float32, p; condition_number = 1e13)
(v1.action, v1.target_type), (v2.action, v2.target_type)

# output
((:keep, Float32), (:escalate, BigFloat))
```
"""
function assess_precision(::Type{T}, policy::PrecisionPolicy = PrecisionPolicy();
                         energy_drift::Union{Nothing, Real} = nothing,
                         spectral_tail::Union{Nothing, Real} = nothing,
                         condition_number::Union{Nothing, Real} = nothing) where {T <: AbstractFloat}
    concrete_float_type("floating-point type T", T)
    if !isnothing(energy_drift)
        energy_drift isa Bool &&
            throw(ArgumentError(lazy"Got energy_drift = $energy_drift (Bool). Give a value ⩾ 0."))
        !isnan(energy_drift) && energy_drift >= 0 ||
            throw(ArgumentError(lazy"Got energy_drift = $energy_drift. Give a relative drift ⩾ 0 (or Inf on overflow)."))
    end
    if !isnothing(spectral_tail)
        spectral_tail isa Bool &&
            throw(ArgumentError(lazy"Got spectral_tail = $spectral_tail (Bool). Give a fraction in [0, 1]."))
        isfinite(spectral_tail) && 0 <= spectral_tail <= 1 ||
            throw(ArgumentError(lazy"Got spectral_tail = $spectral_tail. Give a finite tail share in [0, 1]."))
    end
    if !isnothing(condition_number)
        condition_number isa Bool &&
            throw(ArgumentError(lazy"Got condition_number = $condition_number (Bool). Give a value ⩾ 1."))
        !isnan(condition_number) && condition_number >= 1 ||
            throw(ArgumentError(lazy"Got condition_number = $condition_number. Give a condition number ⩾ 1 (or Inf for a singular system)."))
    end

    M = metric_type(T, typeof(energy_drift), typeof(spectral_tail), typeof(condition_number))
    ed = isnothing(energy_drift) ? nothing : M(energy_drift)
    st = isnothing(spectral_tail) ? nothing : M(spectral_tail)
    cn = isnothing(condition_number) ? nothing : M(condition_number)
    cb = isnothing(condition_number) ? nothing :
         M(conditioning_error_bound(T, condition_number; backward_factor = policy.backward_factor))

    if policy.mode === :off
        acc = accumulator_precision(T, policy.accumulator_min)
        return PrecisionVerdict(M, :keep, T, T, acc, (), ed, st, cn, cb)
    end

    esc_e = !isnothing(ed) && ed > M(policy.energy_drift_escalate)
    esc_s = !isnothing(st) && st > M(policy.spectral_tail_escalate)
    esc_c = !isnothing(cb) && cond_exceeds_accuracy(T, condition_number, policy, cb)
    warn_e = !isnothing(ed) && ed > M(policy.energy_drift_warn)
    warn_s = !isnothing(st) && st > M(policy.spectral_tail_warn)
    warn_c = !isnothing(cb) && cond_exceeds_warning(T, condition_number, policy, cb)

    if esc_e || esc_s || esc_c
        if policy.mode === :warn
            reasons = trigger_reasons(warn_e, warn_s, warn_c)
            acc = accumulator_precision(T, policy.accumulator_min)
            return PrecisionVerdict(M, :warn, T, T, acc, reasons, ed, st, cn, cb)
        end
        reasons = trigger_reasons(esc_e, esc_s, esc_c)
        target = select_target_type(T, policy, esc_c, condition_number)
        if isnothing(target)
            acc = accumulator_precision(T, policy.accumulator_min)
            return PrecisionVerdict(M, :exhausted, T, T, acc, reasons, ed, st, cn, cb)
        end
        acc = accumulator_precision(target, policy.accumulator_min)
        return PrecisionVerdict(M, :escalate, T, target, acc, reasons, ed, st, cn, cb)
    elseif warn_e || warn_s || warn_c
        reasons = trigger_reasons(warn_e, warn_s, warn_c)
        acc = accumulator_precision(T, policy.accumulator_min)
        return PrecisionVerdict(M, :warn, T, T, acc, reasons, ed, st, cn, cb)
    else
        acc = accumulator_precision(T, policy.accumulator_min)
        return PrecisionVerdict(M, :keep, T, T, acc, (), ed, st, cn, cb)
    end
end

assess_precision(x::Union{AbstractWaveDomain, AbstractWaveProblem, AbstractWaveState},
                policy::PrecisionPolicy = PrecisionPolicy(); kwargs...) =
    assess_precision(eltype(x), policy; kwargs...)

"""
    escalate_precision(domain, ::Type{T}) where {T <: AbstractFloat}
    escalate_precision(problem, state, ::Type{T}) where {T <: AbstractFloat}

Promote a wave domain or a solver's `(problem, state)` pair without mutation to
a concrete floating-point type `T` of equal or higher precision
(`unit_roundoff(T) ⩽ unit_roundoff(current)`). WaterWaveBase implements
`escalate_precision` for [`PeriodicBoxDomain`](@ref), [`BoundedBasinDomain`](@ref)
and [`CoastalGridDomain`](@ref); solvers extend
`WaterWaveBase.escalate_precision(problem::MyProblem, state::MyState, ::Type{T}) where {T <: AbstractFloat}`
to convert their state arrays, caches and transforms when [`assess_precision`](@ref)
recommends escalation.

```jldoctest
using WaterWaveBase
box32 = PeriodicBoxDomain(100.0f0, 256; depth = 10.0f0)
box64 = escalate_precision(box32, Float64)
eltype(box32), eltype(box64), box64.depth

# output
(Float32, Float64, 10.0)
```
"""
function escalate_precision(d::PeriodicBoxDomain{D, S}, ::Type{T}) where {D, S <: AbstractFloat, T <: AbstractFloat}
    concrete_float_type("target type T", T)
    T === S && return d
    roundoff_gt(T, S) && throw(ArgumentError(
        lazy"Cannot narrow PeriodicBoxDomain from $S to $T with escalate_precision. Choose a type with unit_roundoff(T) ⩽ unit_roundoff($S)."))
    return PeriodicBoxDomain{D, T}(d.lengths, d.sizes, d.depth, d.gravity, d.density)
end

function escalate_precision(d::BoundedBasinDomain{D, S}, ::Type{T}) where {D, S <: AbstractFloat, T <: AbstractFloat}
    concrete_float_type("target type T", T)
    T === S && return d
    roundoff_gt(T, S) && throw(ArgumentError(
        lazy"Cannot narrow BoundedBasinDomain from $S to $T with escalate_precision. Choose a type with unit_roundoff(T) ⩽ unit_roundoff($S)."))
    return BoundedBasinDomain{D, T}(d.bounds, d.depth, d.gravity, d.density,
                                    d.has_wavemaker, d.has_sponge, d.has_immersed_bodies)
end

function escalate_precision(d::CoastalGridDomain{D, S}, ::Type{T}) where {D, S <: AbstractFloat, T <: AbstractFloat}
    concrete_float_type("target type T", T)
    T === S && return d
    roundoff_gt(T, S) && throw(ArgumentError(
        lazy"Cannot narrow CoastalGridDomain from $S to $T with escalate_precision. Choose a type with unit_roundoff(T) ⩽ unit_roundoff($S)."))
    return CoastalGridDomain{D, T}(d.coordinates, d.bounds, d.nested_levels, d.unstructured,
                                   d.gravity, d.density, d.datum)
end

escalate_precision(x, ::Type{T}) where {T <: AbstractFloat} =
    throw(NotImplementedError(:escalate_precision, typeof(x)))

escalate_precision(problem, state, ::Type{T}) where {T <: AbstractFloat} =
    throw(NotImplementedError(:escalate_precision, typeof(problem)))
