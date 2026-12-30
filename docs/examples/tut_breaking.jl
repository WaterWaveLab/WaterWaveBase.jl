# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf

crest_test = BarthelemyBannerCriterion()
period_s = 5
focus_time = collect(-1.5:0.25:0)
crest_speed = 4 .- 0.65 .* focus_time
surface = breaking_onset(crest_test, 4, crest_speed)
first_flag = findfirst(surface.breaking)
catch_up = findfirst(==(4), crest_speed)
lead = (focus_time[catch_up] - focus_time[first_flag]) / period_s
@assert first_flag == 3 && lead == 1/5
@assert !breaking_onset(crest_test, 0.855, 1).breaking

below = breaking_onset(crest_test, 4, 5; p = 100, E = 1000)
along = breaking_onset(crest_test, (4, 2), (5, 0))
speed = breaking_onset(crest_test, (4, 2), (5, 0); projection = :norm)
@assert below.index ≈ 0.88 && below.breaking
@assert !along.breaking && speed.breaking
@printf("First flag at %.2f s, lead %.2f periods\n",
        focus_time[first_flag], lead)
@printf("Subsurface %.3f, along %.3f, norm %.3f\n",
        below.index, along.index, speed.index)
##
function beach_record(T)
    t = T.(0:80) ./ 20
    g, u, ref = T(981//100), T(2), T(3//5)
    X = @. 3 + 4t - t^2 / 4
    c = @. 4 - t / 2
    A = T(8//25) .+ t ./ 10
    w = T(11//10) .- T(9//50) .* t
    d = T(23//10) .- (X .+ w) ./ 10
    edge = exp(-one(T) / 2)
    H = d .+ A .* edge
    slope = A .* edge ./ w
    rate = edge / 10 .+ slope .* (c .- T(9//50))
    return (; t, g, u, ref, X, c, A, w, d, H, slope, rate)
end

shore = beach_record(Float64)
function front_test(s, velocity)
    breaking_onset(DAlessandroCriterion(), s.rate, s.H, velocity, s.g;
                   depth = s.d)
end
following = front_test(shore, shore.ref)
opposing = front_test(shore, -shore.ref)
@assert all(opposing.bci .> following.bci)
tan_limit = following.bci ./ sqrt.(shore.g .* shore.d)
@assert following.equivalent_slope == tan_limit
@assert following.breaking[end] && !any(opposing.breaking)
@printf("Last rise %.3f m/s, BCI with flow %.3f, against %.3f m/s\n",
        shore.rate[end], following.bci[end], opposing.bci[end])
##
zone_test = KazoleaRicchiutoCriterion()
fresh = breaking_onset(zone_test, shore.slope, shore.rate, shore.H, shore.g)
start = findfirst(fresh.breaking)
@assert fresh.slope_triggered[start] && !any(fresh.rate_triggered)
age_s = max.(0, shore.t .- shore.t[start])
tracked = breaking_onset(zone_test, shore.slope, shore.rate, shore.H, shore.g;
                         age = age_s)
joined = findfirst(tracked.rate_triggered)
@assert start < joined && tracked.gamma[end] == zone_test.rate_final
@assert !breaking_onset(zone_test, 0.2, 0.4, 1, 1).breaking
@assert breaking_onset(zone_test, 0.2, 0.4, 1, 1; age = 2.5).breaking

fr = zone_froude([1.05, 1.8], 1)
roller = fr .>= 1.3
@assert roller == [false, true]
@printf("Slope at %.2f s, rate at %.2f s, final gamma %.2f\n",
        shore.t[start], shore.t[joined], tracked.gamma[end])
@printf("Weak front Fr %.3f, roller candidate Fr %.3f\n", fr...)
##
struct BeachClosure{C <: AbstractBreakingCriterion} <: AbstractBreakingModel
    rule::C
end
struct BeachRun{T, M <: AbstractBreakingModel} <: AbstractWaveProblem{1, T}
    model::M
end
WaterWaveBase.breaking_model(p::BeachRun) = p.model
WaterWaveBase.breaking_criterion(m::BeachClosure) = m.rule
samples(::BarthelemyBannerCriterion, s) = (s.u, s.c)
samples(::DAlessandroCriterion, s) = (s.rate, s.H, s.ref, s.g)
samples(::KazoleaRicchiutoCriterion, s) = (s.slope, s.rate, s.H, s.g)
function WaterWaveBase.breaking_onset(m::BeachClosure, s; options...)
    rule = breaking_criterion(m)
    q = breaking_onset(rule, samples(rule, s)...; options...)
    flag = q.breaking
    loss = ifelse.(flag, one(s.g) / 100, zero(s.g))
    return (; breaking = flag, loss)
end

function compare_flags(T)
    s = beach_record(T)
    @assert eltype(s.rate) == T
    rules = (BarthelemyBannerCriterion(T), DAlessandroCriterion(T),
             KazoleaRicchiutoCriterion(T))
    return map(rules) do rule
        model = BeachClosure(rule)
        run = BeachRun{T, typeof(model)}(model)
        @assert breaking_criterion(run) === rule
        result = breaking_onset(breaking_model(run), s)
        @assert eltype(result.loss) == T
        @assert (result.loss .> 0) == result.breaking
        return findfirst(result.breaking)
    end
end
for T in (Float32, Float64, BigFloat)
    indices = compare_flags(T)
    @assert indices == (68, 76, 32)
    @printf("%s first samples (crest, BCI, zone) %s\n", T, indices)
end
##
soft = (; slope = 0.2, rate = [0.4, 0.1, 0.4], H = 1.0, g = 1.0)
clock = [2.5, 3.0, 0.0]
ending = breaking_onset(BeachClosure(zone_test), soft; age = clock)
@assert ending.breaking == [true, false, false]
println("Tracked, faded, new front  ", Tuple(ending.breaking))

function rejects(f, expected)
    try
        f()
    catch err
        err isa expected || rethrow()
        return true
    end
    return false
end
@assert rejects(() -> breaking_onset(crest_test, 1, 0), ArgumentError)
@assert rejects(() -> breaking_onset(zone_test, 0, 0, 1, 1; age = -1),
                ArgumentError)
@assert rejects(() -> breaking_onset(DAlessandroCriterion(), 0, 0, 0, 1),
                ArgumentError)
@assert rejects(() -> breaking_onset(crest_test, ones(2), ones(2, 1)),
                DimensionMismatch)

at_bci = breaking_onset(DAlessandroCriterion(), 1, 1, 0, 1).bci
@assert !breaking_onset(DAlessandroCriterion(), at_bci, 1, 0, 1).breaking
line = breaking_onset(crest_test, shore.u, shore.c)
depths = hcat(shore.H, shore.H)
rates = hcat(shore.rate, shore.rate)
lane = fill(shore.ref, size(shore.t))
currents = hcat(lane, -lane)
two_lanes = (; rate = rates, H = depths, ref = currents, g = shore.g)
field = breaking_onset(BeachClosure(DAlessandroCriterion()), two_lanes)
@assert axes(line.breaking) == axes(shore.t)
@assert axes(field.breaking) == axes(depths)
@assert field.breaking == hcat(following.breaking, opposing.breaking)
@printf("Crest flags %d, following %d, opposing %d\n",
        count(line.breaking), count.(eachcol(field.breaking))...)
