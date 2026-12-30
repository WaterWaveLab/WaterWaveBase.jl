# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
include("inverse.jl")
include("measure_methods.jl")
const credit = "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"
# Differentiate the squared frequency directly at the exact binary inputs.
function reference(k, d, b)
    k, d, b = BigFloat(k), BigFloat(d), BigFloat(b)
    t = tanh(k*d)
    dt = isinf(d) ? zero(k) : d*(1-t^2)
    f = k + b*k^3
    w = sqrt(f*t)
    (w, w/k, ((1+3b*k^2)*t+f*dt)/(2w))
end
function speeds(k,d,b)
    map(f -> f(k,d,one(k); surface_tension=b, density=1),
        (linear_dispersion, phase_speed, group_speed))
end
function survey(io,T,lo,hi)
    peak = zeros(3)
    failed = 0
    count = 0
    for n in 8lo:8hi
        k = exp2(T(n)/8)
        worst = zeros(3)
        for d in (one(T), T(Inf)), b in (T(0), T(1)/16, T(16))
            expected = reference(k,d,b)
            computed = speeds(k,d,b)
            @assert all(isfinite,computed) && all(>(0),computed)
            errors = Float64.(abs.(computed ./ expected .- 1))
            worst .= max.(worst,errors)
            plain = sqrt((k + b*k^3)*tanh(k*d))
            failed += iszero(plain) || !isfinite(plain)
            count += 1
        end
        peak .= max.(peak,worst)
        println(io,join((T,n/8,worst...),','))
    end
    @assert maximum(peak) < 6eps(T)
    (T,count,peak,failed)
end
# The five models of wave_regime. The errors of the first four grow with kd, that of the last one decays.
const models = keys(wave_regime(1, 1).speed_errors)
function last_true(f; T = BigFloat)
    lo, hi = T(0), T(20)
    for _ in 1:200
        x = (lo + hi)/2
        f(x) ? (lo = x) : (hi = x)
    end
    return Float64(lo)
end
limit(model, error) = last_true(x -> (abs(wave_regime(x, 1).speed_errors[model]) < error) == (model != :deep))
# The peak of a wind sea that check_regime just accepts. The spectrum ω⁻⁵ exp(−5/4 (ω_p/ω)⁴) has a tenth of its variance
# above r ω_p, for the models of long waves, and a tenth below r ω_p, for the formula of deep water.
function peak(model, error)
    r, x = (5/4log(model == :deep ? 10 : 10/9))^(1/4), limit(model, error)
    return last_true(y -> y*tanh(y) < x*tanh(x)/r^2)
end
function regimes(io)
    println(io, credit, "\nkd,", join(models, ','))
    for n in -64:360
        x = exp2(n/64) * 0.2
        println(io, join((x, wave_regime(x, 1).speed_errors...), ','))
    end
end
# The depth kd at which the speed is wrong by one and by ten per cent, and the first of them as a wavelength in depths.
function scales()
    names = zip(models, ("shallow", "kdv", "serre", "improved", "deep"))
    kd = [name*word => (limit(m, big(p)/100), 3) for (m, name) in names for (word, p) in ("One" => 1, "Ten" => 10)]
    lengths = [name*"Length" => (2π/limit(m, big(1)/100), 1) for (m, name) in names]
    # Surface tension multiplies the speed on deep fresh water by √(1 + σk²/(ρg)).
    k = sqrt((1.01^2 - 1)*fresh_water_density()*standard_gravity()/water_surface_tension())
    seas = ["serrePeak" => (peak(:serre, big(1)/10), 2), "serreCalmPeak" => (peak(:serre, big(1)/40), 2)]
    high = height(1/2)
    crest = ["kdvHighSpeed" => (high.kdvSpeed, 1), "serreHighSpeed" => (high.serreSpeed, 1),
             "kdvHighWidth" => (-high.kdvWidth, 0), "serreHighWidth" => (high.serreWidth, 0),
             "improvedHighWidth" => (high.improvedWidth, 0), "crestShear" => (high.shear, 2)]
    excess, longest = rule()
    # The wavelength of a swell of 12 s in 15 m of water, if it travelled like a long wave.
    swell = 12*sqrt(standard_gravity()*15)
    return [kd; lengths; seas; crest; "tensionLength" => (100*2π/k, 0); "frontTime" => (front_time(), 1);
            "heightRule" => (excess, 1); "heightRuleLength" => (longest, 0); "swellLong" => (swell, 1);
            "swellLongDepth" => (2π*15/swell, 3)]
end
# Depth over wavelength and height over depth of the highest waves, Williams (1981), pp. 162–163, Table 7.
const highest = [
    (0.032378, 0.78591), (0.040606, 0.77545), (0.048871, 0.76546), (0.057167, 0.75585), (0.065487, 0.74651),
    (0.073826, 0.73732), (0.082176, 0.72813), (0.098895, 0.70931), (0.115609, 0.68940), (0.132290, 0.66822),
    (0.148920, 0.64593), (0.165486, 0.62284), (0.198411, 0.57582), (0.231071, 0.52986), (0.263505, 0.48677),
    (0.29576, 0.44746), (0.32789, 0.41218), (0.40787, 0.34044), (0.56723, 0.24816), (0.80599, 0.17500),
    (1.12430, 0.12547), (1.60177, 0.088067)]
# The largest excess in per cent of the rule of thumb 0.141063 λ tanh(kd), and the wavelength in depths where it occurs.
function rule()
    excess((d, H)) = 0.141063*tanh(2π*d)/(d*H) - 1
    w = argmax(excess, highest)
    return 100*excess(w), 1/w[1]
end
# The solitary wave of the full equations with its crest at the height a, for g = d = 1, found by a variant of the iteration of
# Clamond and Dutykh (2013), p. 36, Eqs. (2.4) to (3.2). Half of the wave lies on 0 ⩽ ξ ⩽ L in the conformal strip, where
# the elevation is a sum of cosines. The secant rule finds the speed. The last field is the horizontal velocity of the
# water at the crest over that at the bed below it.
function solitary(a; L = 25/sqrt(3a), N = 700)
    k, ξ = (0:N) .* (π/L), (0:N) .* (L/N)
    w = [n in (0, N) ? 1/2 : 1.0 for n in 0:N]
    T = cos.(ξ .* k')
    A = 2/N .* w .* T' .* w'
    s = [iszero(q) ? 1.0 : q*coth(q) for q in k]
    C(f) = T*(s .* (A*f))
    function wave(c, η)
        for j in 1:5000
            left, right = c^2 .* C(η) .- η, η .* C(η) .+ C(η.^2) ./ 2
            S = sum(w .* η .* left)/sum(w .* η .* right)
            new = S^2 .* (T*((A*right) ./ (c^2 .* s .- 1)))
            maximum(abs, new .- η) < 1e-14 && return new, j
            η = new
        end
        error("no solitary wave of the speed $c")
    end
    c, before = sqrt(1 + a) - 0.01, sqrt(1 + a)
    η, inner = wave(before, a .* sech.(sqrt(3a)/2 .* ξ).^2)
    miss = η[1] - a
    outer = 0
    while abs(miss) > 1e-12
        outer += 1
        η, inner = wave(c, η)
        c, before, miss = c - (η[1] - a)*(c - before)/(η[1] - a - miss), c, η[1] - a
    end
    b, q = A*η, k[2:end]
    x(ξ) = ξ*(1 + b[1]) + sum(b[2:end] .* coth.(q) .* sin.(q .* ξ))
    place(h) = x(last_true(z -> z < L && sum(b .* cos.(k .* z)) > h; T = Float64))
    bed = 1 + b[1] + sum(b[2:end] .* q ./ sinh.(q))
    cη = C(η)
    residual = maximum(abs, before^2 .* cη .- η .- η .* cη .- C(η.^2) ./ 2)
    return (; c = before, place, outer, inner, residual, shear = (1 - 1/(1 + cη[1]))/(1 - 1/bed))
end
# The position x(s) at which the solitary wave a sech²(s) of the improved equations has its height, by Simpson's rule.
function improved_place(a, s; β = 2/15, steps = 400)
    γ, F, h = one(β)/3 + β/2, 1 + a, s/steps
    slope(s) = 2sqrt((γ*F - β/2*(1 + a*sech(s)^2)^3)/a)
    return h/6*sum(n -> slope(n*h) + 4slope(n*h + h/2) + slope(n*h + h), 0:steps-1)
end
# A crest of height one half in the full equations and in three models of long waves.
function crests(io)
    a, exact = 1/2, solitary(1/2)
    println(io, credit, "\nelevation,kdv,serre,improved,exact")
    for s in 0:0.01:4
        h = a*sech(s)^2
        println(io, join((h, s/sqrt(3a/4), s/sqrt(3a/4(1 + a)), improved_place(a, s), exact.place(h)), ','))
    end
end
# The solitary waves of the models against the Euler wave of the same height. The errors of the speed and of the width at
# half the height are in per cent.
function height(a)
    w, s = solitary(a), acosh(sqrt(2))
    wide(x) = 100*(x/w.place(a/2) - 1)
    return (; a, w.c, kdvSpeed = 100*((1 + a/2)/w.c - 1), serreSpeed = 100*(sqrt(1 + a)/w.c - 1),
            kdvWidth = wide(s/sqrt(3a/4)), serreWidth = wide(s/sqrt(3a/4(1 + a))),
            improvedWidth = wide(improved_place(a, s)), w.shear)
end
# The front of a long wave in the shallow water equations at the start, halfway and when it is vertical. The observer
# moves at the speed one of a long low wave, and a height η moves at 3√(1 + η) − 2.
hump(ξ) = 0.3exp(-(ξ/10)^2)
front_time() = 1/maximum(ξ -> 0.03ξ*hump(ξ)/sqrt(1 + hump(ξ)), 0:0.001:30)    # one over the steepest fall of the speed
function front(io)
    T, x = front_time(), (ξ, t) -> ξ + t*(3sqrt(1 + hump(ξ)) - 3)
    println(io, credit, "\nelevation,start,halfway,vertical")
    foreach(ξ -> println(io, join((hump(ξ), ξ, x(ξ, T/2), x(ξ, T)), ',')), -30:0.05:30)
end
function measure()
    mkpath(joinpath(@__DIR__,"data"))
    results = open(joinpath(@__DIR__,"data","errors.csv"),"w") do io
        println(io,credit)
        println(io,"type,log2k,frequency,phase,group")
        (survey(io,Float32,-100,60),survey(io,Float64,-700,500))
    end
    open(joinpath(@__DIR__,"numbers.json"),"w") do io
        println(io,"{\"errors\":{\"header\":[\"Type\",\"Cases\",\"Frequency\",\"Phase\",\"Group\",\"Lost\"],")
        println(io,"\"digits\":[0,0,0,0,0,0],\"rows\":[")
        for (j,(T,n,e,f)) in enumerate(results)
            vals = join([@sprintf("\"%.2e\"",v) for v in e],",")
            println(io,"[\"$T\",$n,$vals,$f]",j==1 ? "," : "")
        end
        println(io,"]},")
        println(io,"\"limits\":{\"header\":[\"Error in per cent\",\"Shallow water\",\"Korteweg–de Vries\",\"Serre\",\"Improved\",\"Deep water\"],")
        println(io,"\"digits\":[1,3,3,3,3,3],\"rows\":[")
        levels = (1, 2.5, 5, 10)
        for p in levels
            println(io,"[",join((p, (limit(m, big(p)/100) for m in models)...),","),"]",p == last(levels) ? "" : ",")
        end
        println(io,"]},")
        println(io,"\"seas\":{\"header\":[\"Wind sea\",\"Shallow water\",\"Korteweg–de Vries\",\"Serre\",\"Improved\",\"Deep water\"],")
        println(io,"\"digits\":[0,2,2,2,2,2],\"rows\":[")
        for (name, error) in (("Without a warning", big(1)/40), ("Not refused", big(1)/10))
            println(io,"[\"$name\",",join((peak(m, error) for m in models),","),"]",error < 1/20 ? "," : "")
        end
        println(io,"]},")
        println(io,"\"heights\":{\"header\":[\"Height over depth\",\"Euler speed\",\"Speed, Korteweg–de Vries\",\"Speed, Serre\",",
                "\"Width, Korteweg–de Vries\",\"Width, Serre\",\"Width, improved\",\"Water, crest over bed\"],")
        println(io,"\"digits\":[1,4,1,1,1,1,1,2],\"rows\":[")
        for a in 0.1:0.1:0.7
            println(io,"[",join((@sprintf("%.10g",v) for v in height(a)),","),"]",a < 0.65 ? "," : "")
        end
        println(io,"]},")
        method_tables(io)
        println(io,join([@sprintf("\"%s\":{\"value\":%.16g,\"digits\":%d}",n,v,d) for (n,(v,d)) in scales()],",\n"),"}")
    end
    open(crests, joinpath(@__DIR__,"data","crests.csv"), "w")
    open(front, joinpath(@__DIR__,"data","front.csv"), "w")
    open(regimes, joinpath(@__DIR__,"data","regimes.csv"), "w")
    open(joinpath(@__DIR__,"data","checkpointing.csv"), "w") do io
        println(io, credit)
        println(io, "snaps,steps,repetitions,forward_steps,writes,ratio")
        snaps_list = (2, 4, 8, 16, 32)
        for s in snaps_list
            for e in 10:2:60
                m = round(Int, 10^(e / 10))
                plan = CheckpointingPlan(m, s)
                @printf(io, "%d,%d,%d,%d,%d,%.10g\n",
                        s, m, plan.repetitions, plan.forward_steps, plan.writes,
                        plan.forward_steps / plan.steps)
            end
        end
    end
    open(joinpath(@__DIR__,"data","checkpointing_schedule.csv"), "w") do io
        println(io, credit)
        println(io, "index,kind,step,target,slot")
        for (idx, act) in enumerate(checkpoint_schedule(10, 3))
            println(io, join((idx, act.kind, act.step, act.target, act.slot), ','))
        end
    end
    open(joinpath(@__DIR__,"data","precision_bounds.csv"), "w") do io
        println(io, credit)
        println(io, "type,kappa,bound")
        u_d64 = ldexp(BigFloat(1), -105)
        u_big = ldexp(BigFloat(1), -256)
        for e in 0:1:80
            κ = 10.0^(e / 4)
            for (label, T) in (("Float16", Float16), ("Float32", Float32), ("Float64", Float64))
                b = conditioning_error_bound(T, κ)
                isfinite(b) && @printf(io, "%s,%.10g,%.10g\n", label, κ, b)
            end
            for (label, u) in (("Double64", u_d64), ("BigFloat", u_big))
                ek = u * BigFloat(κ)
                ek < 1 && @printf(io, "%s,%.10g,%.10g\n", label, κ, Float64((2 * ek) / (1 - ek)))
            end
        end
    end
    open(joinpath(@__DIR__,"data","precision_spectrum.csv"), "w") do io
        println(io, credit)
        println(io, "k,exact,float32,float64")
        # Periodic analytic Poisson kernel f(x) = sinh(α)/(cosh(α) - cos x) = 1 + 2 Σ_{k>=1} e^{-αk} cos(kx).
        # Use exact phase reduction via cospi so the measured floor reflects pure arithmetic roundoff O(u^2).
        N = 128
        α = 0.7
        function dft_cosine_energy(::Type{T}) where {T <: AbstractFloat}
            aT = T(α)
            f = [sinh(aT) / (cosh(aT) - cospi(T(2 * j) / T(N))) for j in 0:(N - 1)]
            energies = Vector{Float64}(undef, N ÷ 2 - 1)
            for m in 1:(N ÷ 2 - 1)
                s = zero(T)
                for j in 0:(N - 1)
                    s += f[j + 1] * cospi(T(2 * m * j) / T(N))
                end
                c_m = (T(2) * s) / T(N)
                energies[m] = Float64(c_m)^2
            end
            return energies
        end
        e32 = dft_cosine_energy(Float32)
        e64 = dft_cosine_energy(Float64)
        for m in 1:(N ÷ 2 - 1)
            ex = 4.0 * exp(-2 * α * m)
            @printf(io, "%d,%.10g,%.10g,%.10g\n", m, ex, max(e32[m], 1e-38), max(e64[m], 1e-38))
        end
    end
    open(joinpath(@__DIR__,"data","speeds.csv"),"w") do io
        println(io,credit)
        println(io,"B,k,frequency,phase,group")
        for b in (0.,0.01,1/3,16.), i in -400:500
            k = exp2(i/50)
            println(io,join((b,k,speeds(k,1.,b)...),','))
        end
    end
    open(joinpath(@__DIR__, "data", "breaking.csv"), "w") do io
        println(io, credit)
        println(io, "crest_speed,index,threshold,age,rate_threshold,rate")
        crest = BarthelemyBannerCriterion()
        zone = KazoleaRicchiutoCriterion()
        for j in 0:60
            c, age = (160 + j) / 200, j / 10
            a = breaking_onset(crest, 0.8, c)
            b = breaking_onset(zone, 0.2, 0.4, 1, 1; age)
            println(io, join((c, a.index, a.threshold, age, b.rate_threshold, b.rate), ','))
        end
    end
    measure_tutorials(credit)
end
include("measure_tutorials.jl")
abspath(PROGRAM_FILE) == (@__FILE__) && setprecision(measure,256)
