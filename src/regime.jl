# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    wave_regime(k, depth; amplitude = nothing)

Say whether the water is shallow, intermediate or deep for a gravity wave, and
how wrong the speed of its crests would be in five simpler models. Give the
wavenumber magnitude `k ⩾ 0` in rad/m and the still-water depth in metres, or
`Inf` for deep water. The answer is a named tuple.

The field `regime` is `:shallow` for `kd ⩽ π/10`, when the wave is at least
twenty depths long, `:deep` for `kd ⩾ π`, when it is at most two depths long,
and `:intermediate` between them, following
[Dean and Dalrymple (1991)](@cite:Dean1991), p. 64. The numbers behind it are
`kd`, the depth in wavelengths `depth_ratio = d/λ` and `tanh_kd`.

The field `speed_errors` holds the relative error `c_model/c − 1` for a small
wave without surface tension, positive in a model whose crests run too fast.
Its entries are `hydrostatic` for the shallow water equations (see
[Whitham (1974)](@cite:Whitham1974), pp. 456–459), `korteweg_de_vries` (see
[Boussinesq (1877)](@cite:Boussinesq1877), p. 360, and
[Korteweg and de Vries (1895)](@cite:Korteweg1895), p. 428), `serre` for the
equations of Serre, Green and Naghdi (see [Serre (1953)](@cite:Serre1953a),
p. 860, [Su and Gardner (1969)](@cite:Su1969), p. 536, and
[Green and Naghdi (1976)](@cite:Green1976), p. 244), `improved_serre` for the
same equations with the coefficient 2/15 that improves their short waves (see
[Clamond et al. (2017)](@cite:Clamond2015c), pp. 249–251), and `deep` for
`c = √(g/k)`. With `Float64` inputs, rounding can hide errors below about
`1e-15`. Use `BigFloat` inputs to resolve smaller differences.

An `amplitude` in metres, half the height from trough to crest of a sine, adds
the `steepness = k a`, the `nonlinearity = a/d` and the `ursell = a/(k²d³)`
number (see [Ursell (1953)](@cite:Ursell1953), pp. 685–687, and
[Dean and Dalrymple (1991)](@cite:Dean1991), pp. 303–304). Without it these
three are `nothing`. At finite depth a positive amplitude gives an infinite
Ursell number at `k = 0`. The function returns zero for this number if the
amplitude is zero or the depth is infinite. Water of infinite depth is deep
for every wave, `k = 0` included.

```jldoctest
julia> using WaterWaveBase

julia> swell = wave_regime(2π/100, 10; amplitude = 1);

julia> swell.regime, round(swell.ursell; digits = 3)
(:intermediate, 0.253)

julia> map(e -> round(100e; digits = 2), swell.speed_errors)
(hydrostatic = 6.22, korteweg_de_vries = -0.77, serre = -0.15, improved_serre = 0.0, deep = 34.0)
```
"""
function wave_regime(k::Real, depth::Real; amplitude::Union{Nothing, Real} = nothing)
    T = float(promote_type(typeof(k), typeof(depth), isnothing(amplitude) ? typeof(k) : typeof(amplitude)))
    # An error is a small difference of two speeds. Short number types would lose its digits.
    W = promote_type(T, Float64)
    k, d = abs(nonnegative(W, "wavenumber magnitude k", k)), positive_depth(W, depth)
    x = isinf(d) ? d : k * d
    regime = x <= W(π) / 10 ? :shallow : x >= W(π) ? :deep : :intermediate
    a = isnothing(amplitude) ? nothing : nonnegative(W, "amplitude", amplitude)
    return (; regime, kd = T(x), depth_ratio = T(x / 2W(π)), tanh_kd = T(tanh(x)), size_ratios(T, a, k, d, x)...,
            speed_errors = map(T, speed_errors(x, k, d)))
end

size_ratios(T, ::Nothing, k, d, x) = (; steepness = nothing, nonlinearity = nothing, ursell = nothing)
function size_ratios(T, a, k, d, x)
    ratio = a / d
    if iszero(a) || isinf(d)
        ur = zero(a)
    elseif iszero(k)
        ur = oftype(a, Inf)
    elseif isfinite(ratio) && !iszero(ratio) && isfinite(x) && !iszero(x)
        # Divide twice. The square of a small kd can vanish before the quotient overflows.
        ur = ratio / x / x
    else
        # Scale exponents so extreme k, d, a whose Ursell number a / (k² d³) fits do not vanish or overflow.
        ma, ea = frexp(a)
        mk, ek = frexp(k)
        md, ed = frexp(d)
        mu = ma / (mk * mk * md * md * md)
        eu = widen(ea) - Int128(2) * widen(ek) - Int128(3) * widen(ed)
        ur = ldexp_safe(mu, eu)
    end
    return map(T, (; steepness = k * a, nonlinearity = ratio, ursell = ur))
end

# With x = kd the exact speed satisfies c²/(gd) = tanh(x)/x. The models replace it by
#
#     1,   (1 − x²/6)²,   1/(1 + x²/3),   (1 + x²/15)/(1 + 2x²/5),   1/x.
#
function speed_errors(x)
    errors(shallow, kdv, serre, improved, deep) =
        (; hydrostatic = shallow, korteweg_de_vries = kdv, serre, improved_serre = improved, deep)
    isinf(x) && return errors(x, -x, -one(x), x, zero(x))
    s = iszero(x) ? one(x) : x / tanh(x)
    long = x <= 1
    y = long ? x * x : inv(x) / x
    pade(b) = long ? (1 + b * y) / (1 + (b + one(x) / 3) * y) : (y + b) / (y + b + one(x) / 3)
    return errors(sqrt(s) - 1, (1 - x * x / 6) * sqrt(s) - 1, sqrt(s * pade(zero(x))) - 1,
                  sqrt(s * pade(one(x) / 15)) - 1, inv(sqrt(tanh(x))) - 1)
end

function speed_errors(x, k, d)
    if iszero(x) && !iszero(k) && !isinf(d)
        # k * d underflowed while both k and d are positive: tanh(kd) ~ kd, so 1/sqrt(tanh(kd)) ~ 1/sqrt(kd).
        mk, ek = frexp(k)
        md, ed = frexp(d)
        prod_m = mk * md
        prod_e = widen(ek) + widen(ed)
        inv_root_m = inv(sqrt(isodd(prod_e) ? 2 * prod_m : prod_m))
        deep_err = ldexp_safe(inv_root_m, -fld(prod_e, Int128(2))) - one(x)
        z = zero(x)
        return (; hydrostatic = z, korteweg_de_vries = z, serre = z, improved_serre = z, deep = deep_err)
    elseif isinf(x) && isfinite(k) && isfinite(d)
        # k * d overflowed while both k and d are finite: tanh(kd) = 1, so sqrt(kd) and sqrt(kd/6) can still fit.
        mk, ek = frexp(k)
        md, ed = frexp(d)
        prod_m = mk * md
        prod_e = widen(ek) + widen(ed)
        root_m = sqrt(isodd(prod_e) ? 2 * prod_m : prod_m)
        half_e = fld(prod_e, Int128(2))
        hydro = ldexp_safe(root_m, half_e) - one(x)
        imp = ldexp_safe(root_m / sqrt(oftype(x, 6)), half_e) - one(x)
        return (; hydrostatic = hydro, korteweg_de_vries = -oftype(x, Inf),
                  serre = -one(x), improved_serre = imp, deep = zero(x))
    end
    return speed_errors(x)
end

"""
    check_regime(model, k, variance, depth; regime_check = :strict)

Return the shares of elevation variance carried by waves whose speed errors exceed the warning and stopping thresholds.
The array `k` holds
wavenumber magnitudes in rad/m and `variance` the variance of the elevation
that each of them carries, on any common scale. The `model` is a name from the
`speed_errors` of [`wave_regime`](@ref), such as `:serre`, or a function that
returns the relative error of the speed for a value of `kd`. The mean level at
`k = 0` does not count.

If more than a tenth of the variance runs at a speed wrong by more than ten per
cent, the function throws a [`RegimeValidityError`](@ref). If more than a tenth
is wrong by more than 2.5 per cent, it warns. This catches high-frequency tails
in broadband wind seas such as the Pierson–Moskowitz spectrum, see
[Holthuijsen (2007)](@cite:Holthuijsen2007), p. 158, Eq. (6.3.13). With
`regime_check = :warn` it never refuses a valid sea (invalid inputs or a
callback returning `NaN` still raise an error) and with `:off` it is silent.
The answer holds the choice and both shares, so that a solver can keep them
with its results.

```jldoctest
julia> using WaterWaveBase

julia> check_regime(:serre, [0.1, 0.5], [16, 9], 1)
(regime_check = :strict, warn_share = 0.0, stop_share = 0.0)

julia> check_regime(:serre, [1, 4], [16, 9], 1; regime_check = :off)
(regime_check = :off, warn_share = 0.36, stop_share = 0.36)
```

In strict mode the second sea stops with a message that names a better model.
"""
function check_regime(model, k::AbstractArray{<:Real}, variance::AbstractArray{<:Real}, depth::Real;
                      regime_check::Symbol = :strict)
    regime_check in (:strict, :warn, :off) ||
        throw(ArgumentError(lazy"Got regime_check = :$regime_check. Use :strict, :warn or :off."))
    size(k) == size(variance) || throw(DimensionMismatch(
        lazy"Got wavenumbers of size $(size(k)) and variances of size $(size(variance)). Give each wave its variance."))
    W = promote_type(Float64, float(eltype(k)), float(eltype(variance)), typeof(float(depth)))
    d = positive_depth(W, depth)
    foreach(q -> nonnegative(W, "wavenumber magnitude k", q), k)
    foreach(v -> nonnegative(W, "variance", v), variance)
    errfn = speed_error(model, W)
    share_fn(fn, level) = wrong_share(fn, level, k, variance, d)
    warn = share_fn(errfn, W(1) / 40)
    stop = share_fn(errfn, W(1) / 10)
    if regime_check != :off && (warn.exceeds || stop.exceeds)
        others = filter(!=(model), collect(keys(speed_errors(one(W)))))
        fits(level) = filter(m -> !share_fn(speed_error(m, W), level).exceeds, others)
        better = isempty(fits(W(1) / 40)) ? fits(W(1) / 10) : fits(W(1) / 40)
        refused = stop.exceeds
        message = regime_message(model, refused ? 10 : 2.5, refused ? stop : warn, better)
        refused && regime_check == :strict && throw(RegimeValidityError(message *
            " Pass regime_check = :warn to run it all the same."))
        @warn message
    end
    return (; regime_check, warn_share = warn.share, stop_share = stop.share)
end

function speed_error(model, ::Type{W}) where {W <: AbstractFloat}
    applicable(model, one(W)) || throw(ArgumentError(
        "Got model = $model. Give a callable function of kd or one of $(join(keys(speed_errors(1.0)), ", "))."))
    return model
end

function speed_error(model::Symbol, ::Type{W}) where {W <: AbstractFloat}
    names = keys(speed_errors(1.0))
    model in names || throw(ArgumentError("Got model = :$model. Use a function of kd or one of $(join(names, ", "))."))
    return x -> speed_errors(x)[model]
end

# Exact scale- and order-independent test of 9 * Σ_{bad} v_j > Σ_{good} v_j (i.e. bad / (bad + good) > 1/10).
# Returns +1 if strictly > 1/10, 0 if == 1/10, -1 if < 1/10.
@noinline function exact_tenth_cmp(error, level, k, variance, d)::Int
    bad_triples = NTuple{3, Any}[]
    good_triples = NTuple{3, Any}[]
    any_rat = false
    for (q, v) in zip(k, variance)
        (iszero(q) || iszero(v)) && continue
        x = q * d
        e = oftype(d, error(x))
        nt, et, dt = exact_dyadic(v)
        iszero(nt) && continue
        dt != 1 && (any_rat = true)
        if abs(e) > level
            push!(bad_triples, (nt, et, dt))
        else
            push!(good_triples, (nt, et, dt))
        end
    end
    isempty(bad_triples) && return -1
    isempty(good_triples) && return 1
    if any_rat
        sb = zero(Rational{BigInt})
        for (nt, et, dt) in bad_triples
            term = Rational{BigInt}(nt, dt)
            sb += et >= 0 ? (term * (BigInt(1) << Int(et))) : (term // (BigInt(1) << Int(-et)))
        end
        sg = zero(Rational{BigInt})
        for (nt, et, dt) in good_triples
            term = Rational{BigInt}(nt, dt)
            sg += et >= 0 ? (term * (BigInt(1) << Int(et))) : (term // (BigInt(1) << Int(-et)))
        end
        return cmp(BigInt(9) * sb, sg)
    end
    # Pure binary dyadic sums (dt == 1 for all terms). Use exact banded accumulation to stay OOM-safe.
    e_min = typemax(Int128)
    e_max = typemin(Int128)
    for (_, et, _) in bad_triples
        et < e_min && (e_min = et)
        et > e_max && (e_max = et)
    end
    for (_, et, _) in good_triples
        et < e_min && (e_min = et)
        et > e_max && (e_max = et)
    end
    if e_max - e_min <= Int128(65536)
        sb = BigInt(0)
        for (nt, et, _) in bad_triples
            sb += nt << Int(et - e_min)
        end
        sg = BigInt(0)
        for (nt, et, _) in good_triples
            sg += nt << Int(et - e_min)
        end
        return cmp(BigInt(9) * sb, sg)
    end
    # Banded fallback for extreme BigFloat exponent spread: sort signed terms by descending top bit.
    signed_terms = Tuple{Int128, BigInt, Int128}[]
    for (nt, et, _) in bad_triples
        b9 = BigInt(9) * nt
        push!(signed_terms, (Int128(ndigits(b9; base = 2)) + et, b9, et))
    end
    for (nt, et, _) in good_triples
        push!(signed_terms, (Int128(ndigits(nt; base = 2)) + et, -nt, et))
    end
    sort!(signed_terms; by = first, rev = true)
    n_tot = length(signed_terms)
    acc = BigInt(0)
    acc_e = signed_terms[1][3]
    idx = 1
    while idx <= n_tot
        top_hi = signed_terms[idx][1]
        band_floor = top_hi - Int128(32768)
        j = idx
        min_e = signed_terms[idx][3]
        while j <= n_tot && signed_terms[j][1] >= band_floor
            signed_terms[j][3] < min_e && (min_e = signed_terms[j][3])
            j += 1
        end
        if iszero(acc)
            acc_e = min_e
        elseif min_e < acc_e
            acc <<= Int(acc_e - min_e)
            acc_e = min_e
        else
            min_e = acc_e
        end
        for t in idx:(j - 1)
            _, val, et = signed_terms[t]
            acc += val << Int(et - min_e)
        end
        idx = j
        if idx <= n_tot && !iszero(acc)
            rem_count = n_tot - idx + 1
            rem_bound_top = signed_terms[idx][1] + Int128(ndigits(rem_count; base = 2))
            acc_low_top = Int128(ndigits(abs(acc); base = 2)) - Int128(1) + acc_e
            if acc_low_top > rem_bound_top
                return acc > 0 ? 1 : -1
            end
        end
    end
    return acc > 0 ? 1 : acc < 0 ? -1 : 0
end

# The share of the variance whose speed is wrong by more than a level, with exact scale- and
# permutation-invariant threshold check (bad / total > 1/10 <=> 9 * bad > good) and strongest offender.
function wrong_share(error, level, k, variance, d)
    W = typeof(d)
    bad = good = strongest = kd = worst = zero(W)
    n_active = 0
    max_v = zero(W)
    for (q, v) in zip(k, variance)
        (iszero(q) || iszero(v)) && continue
        n_active += 1
        vf = oftype(d, v)
        vf > max_v && (max_v = vf)
        x = q * d
        e = oftype(d, error(x))
        isnan(e) && throw(ArgumentError(lazy"Got the error NaN from the model at kd = $x. Return the relative error of the speed."))
        if abs(e) <= level
            good += vf
        else
            bad += vf
            vf > strongest && ((strongest, kd, worst) = (vf, x, e))
        end
    end
    total = bad + good
    if isinf(total) && isfinite(max_v) && max_v > zero(W)
        # Rescale by an exact power of two so every binary mantissa bit stays unchanged.
        _, max_e = frexp(max_v)
        scale_shift = -max_e
        bad = good = zero(W)
        for (q, v) in zip(k, variance)
            (iszero(q) || iszero(v)) && continue
            vf = ldexp_safe(oftype(d, v), scale_shift)
            x = q * d
            e = oftype(d, error(x))
            if abs(e) <= level
                good += vf
            else
                bad += vf
            end
        end
        total = bad + good
    end
    iszero(total) && return (; share = zero(W), exceeds = false, kd, error = worst)
    lhs = W(9) * bad
    diff = lhs - good
    bound = W(4 * n_active + 16) * eps(W) * max(lhs, good)
    if abs(diff) <= bound
        c = exact_tenth_cmp(error, level, k, variance, d)
        exceeds = c > 0
        raw_share = bad / total
        tenth = W(1) / 10
        share = c == 0 ? tenth : (c < 0 ? min(raw_share, tenth) : raw_share)
    else
        exceeds = diff > zero(W)
        share = bad / total
    end
    return (; share, exceeds, kd, error = worst)
end

function regime_message(model, level, wrong, better)
    percent(x) = round(100Float64(x); sigdigits = 3)
    name = model isa Symbol ? "The model $model" : "This model"
    advice = isempty(better) ? "Take equations for water of any depth." :
             "Better for this sea: $(join(better, ", "))."
    return "$name moves $(percent(wrong.share)) per cent of the variance of the sea at a speed wrong by more " *
           "than $level per cent. The strongest such wave has kd = $(round(Float64(wrong.kd); sigdigits = 3)) and " *
           "an error of $(percent(wrong.error)) per cent. $advice"
end

"""
    RegimeValidityError(message::String)

Return an error for a wave outside of the range in which a model holds, such
as a wave of the open ocean in equations for shallow water. The function
[`check_regime`](@ref) throws it before the first step of a solver. A solver
with a rule of its own names the ratio at fault with its value and its limit,
the error that the wave would suffer and a model that fits. The numbers come
from [`wave_regime`](@ref), following the depth criteria of
[Dean and Dalrymple (1991)](@cite:Dean1991), p. 64, and spectral-tail checks
such as [Holthuijsen (2007)](@cite:Holthuijsen2007), p. 158.

```jldoctest
julia> using WaterWaveBase

julia> r = wave_regime(1, 4);

julia> serre, deep = round.(100 .* (r.speed_errors.serre, r.speed_errors.deep); digits = 2);

julia> showerror(stdout, RegimeValidityError(
           "Got kd = \$(r.kd), above the limit 3. The crests would run \$serre per cent wrong. " *
           "The deep-water formula is \$deep per cent wrong."))
RegimeValidityError: Got kd = 4.0, above the limit 3. The crests would run -20.5 per cent wrong. The deep-water formula is 0.03 per cent wrong.
```
"""
struct RegimeValidityError <: Exception
    message::String
end

Base.showerror(io::IO, e::RegimeValidityError) = print(io, "RegimeValidityError: ", e.message)
