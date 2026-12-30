# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module BreakingTests
using Test, WaterWaveBase
import WaterWaveBase as W

struct Tank <: AbstractWaveProblem{1, Float64} end
struct NoMethods <: AbstractBreakingModel end
struct Eddy{C} <: AbstractBreakingModel
    criterion::C
end
struct Beach{M} <: AbstractWaveProblem{1, Float64}
    closure::M
end
W.breaking_model(p::Beach) = p.closure
W.breaking_criterion(model::Eddy) = model.criterion
W.breaking_onset(model::Eddy, slope, rate, H, g; age = 0) =
    breaking_onset(breaking_criterion(model), slope, rate, H, g; age)

@testset "A solver supplies a closure or leaves breaking off" begin
    @test isnothing(breaking_model(Tank()))
    @test isnothing(breaking_criterion(Tank()))
    @test isnothing(breaking_criterion(nothing))
    criterion = KazoleaRicchiutoCriterion()
    model = Eddy(criterion)
    @test breaking_model(Beach(model)) === model
    @test breaking_criterion(Beach(model)) === criterion
    @test !breaking_onset(model, 0, 0.4, 1, 1).breaking
    @test breaking_onset(model, 0, 0.4, 1, 1; age = 5).breaking
    @test_throws NotImplementedError(:breaking_model, Int) breaking_model(1)
    @test_throws NotImplementedError(:breaking_criterion, NoMethods) breaking_criterion(NoMethods())
    @test_throws NotImplementedError(:breaking_onset, NoMethods) breaking_onset(NoMethods(), 1; age = 0)
    @test_throws NotImplementedError(:breaking_criterion, NoMethods) breaking_criterion(Beach(NoMethods()))
end

@testset "Onset in $T" for T in (Float16, Float32, Float64, BigFloat)
    b = BarthelemyBannerCriterion(T)
    d = DAlessandroCriterion(T)
    k = KazoleaRicchiutoCriterion(T)
    x, y = one(T), T(2)
    for c in (b, d, k)
        @test c isa AbstractBreakingCriterion
        @test breaking_criterion(c) === c
        @test all(==(T), fieldtypes(typeof(c)))
        @test !occursin('\n', string(c))
        @test occursin(string(T), string(c))
        @test all(f -> occursin(string(f, "="), string(c)), fieldnames(typeof(c)))
    end

    @testset "Crest speed, pressure and direction" begin
        @test b.threshold == T(855)/1000
        at = @inferred breaking_onset(b, b.threshold, x)
        @test at == (; breaking=false, index=b.threshold, threshold=b.threshold, margin=zero(T))
        @test breaking_onset(b, nextfloat(b.threshold), x).breaking
        @test !breaking_onset(b, prevfloat(b.threshold), x).breaking
        @test breaking_onset(b, -x, -x).breaking
        @test !breaking_onset(b, -x, x).breaking
        @test breaking_onset(b, x, y; p=x, E=x).index == x
        @test breaking_onset(b, x, y; p=0, E=x) == breaking_onset(b, x, y)
        @test breaking_onset(b, x, y; p=-x, E=x).index == 0
        @test breaking_onset(b, (x, -x), (x, x)).index == 0
        @test breaking_onset(b, (x, -x), (x, x); projection=:norm).index == x
        @test breaking_onset(b, (x, y), (y, x)).index ≈ T(4)/5
        @test breaking_onset(b, (-y, x), (-x, y)).index ≈ T(4)/5
        @test breaking_onset(b, (x, y), (y, x); p=x, E=y).index ≈ T(6)/5
        @test breaking_onset(b, (x, y), (y, x); p=-y, E=x, projection=:norm).index == x
        @test breaking_onset(b, T(300), T(400); p=T(12), E=T(36)).index ≈ x
        @test breaking_onset(b, (T(300), T(400)), (T(300), T(400))).index == x
        @test breaking_onset(b, x, y).margin isa T
    end

    @testset "Breaking Celerity Index and its equivalent slope" begin
        @test d.ctfn == T(147)/100
        q = @inferred breaking_onset(d, x, T(4), x, x; depth=T(4))
        @test q.bci == x / d.ctfn
        @test q.margin == q.rate - q.bci
        @test q.equivalent_slope == q.bci / 2
        @test q.breaking == (q.rate / 2 > q.equivalent_slope)
        @test q.bci isa T && q.rate isa T && q.equivalent_slope isa T
        at = breaking_onset(d, q.bci, T(4), x, x)
        @test isnothing(at.equivalent_slope)
        @test !at.breaking && iszero(at.margin)
        @test breaking_onset(d, nextfloat(q.bci), T(4), x, x).breaking
        @test !breaking_onset(d, prevfloat(q.bci), T(4), x, x).breaking
        @test breaking_onset(d, x, T(5), x, x).bci > q.bci
        @test breaking_onset(d, x, T(4), y, x).bci < q.bci
        @test breaking_onset(d, 0, x, y, x).bci < 0
        @test breaking_onset(d, 0, T(300), 0, T(300)).bci ≈ T(300)/d.ctfn
    end

    @testset "Inclusive triggers, event age and grouped depths" begin
        @test (k.slope_onset, k.rate_onset, k.rate_final, k.duration_factor, k.froude_onset) ==
              (T(35)/100, T(65)/100, T(15)/100, T(5), T(Inf))
        at = @inferred breaking_onset(k, k.slope_onset, k.rate_onset, x, x; froude=T(100))
        @test at.breaking && at.rate_triggered && at.slope_triggered && !at.froude_triggered
        @test at.gamma == k.rate_onset && at.rate_threshold == k.rate_onset
        @test at.rate isa T && at.slope isa T && at.gamma isa T
        @test !breaking_onset(k, prevfloat(k.slope_onset), prevfloat(k.rate_onset), x, x).breaking
        @test !breaking_onset(k, 0, -y, x, x).breaking
        @test breaking_onset(k, k.slope_onset, -y, x, x).breaking
        @test breaking_onset(k, 0, k.rate_final, x, x; age=5).rate_triggered
        for (h, gravity) in ((x,x), (T(4),x), (x,T(4)))
            duration = k.duration_factor * sqrt(h/gravity)
            ages = [zero(T), duration/4, duration/2, prevfloat(duration),
                    duration, nextfloat(duration), 2duration]
            curve = breaking_onset(k, 0, 0, h, gravity; age=ages)
            @test issorted(curve.gamma; rev=true)
            @test all(v -> k.rate_final <= v <= k.rate_onset, curve.gamma)
            @test curve.gamma[1] == k.rate_onset
            @test curve.gamma[3] ≈ T(2)/5
            @test curve.gamma[4] ≈ k.rate_final
            @test all(==(k.rate_final), curve.gamma[5:end])
            @test curve.rate_threshold == curve.gamma .* sqrt(h*gravity)
        end
        steady = KazoleaRicchiutoCriterion(T; rate_onset=1//2, rate_final=1//2)
        @test breaking_onset(steady, 0, 0, y, x; age=x).gamma == x/2
        zero_final = KazoleaRicchiutoCriterion(T; rate_final=0)
        @test breaking_onset(zero_final, 0, 0, x, x; age=5).rate_triggered
        critical = KazoleaRicchiutoCriterion(T; froude_onset=2)
        @test !breaking_onset(critical, 0, 0, x, x).breaking
        @test !breaking_onset(critical, 0, 0, x, x; froude=prevfloat(y)).breaking
        @test breaking_onset(critical, 0, 0, x, x; froude=y).froude_triggered
        @test zone_froude(x, x) == x
        @test zone_froude(y, x) ≈ sqrt(T(3))
        @test zone_froude(T(400), T(200)) ≈ zone_froude(y, x)
        @test zone_froude(T(400), x) ≈ T(20)*sqrt(T(401)/2)
        @test zone_froude(y, x) isa T
    end
end

@testset "Representable results near the limit of $T" for T in (Float16, Float32, Float64)
    high, low = floatmax(T), T(0.8)
    one_t, zero_t = one(T), zero(T)
    b = BarthelemyBannerCriterion(T)
    @test iszero(breaking_onset(b, (high, zero_t), (zero_t, low)).index)
    @test breaking_onset(b, (high, high), (one_t, one_t)).index == high
    @test breaking_onset(b, (high, zero_t), (low, low); projection=:norm).index ≈
          T(BigFloat(high) / (sqrt(big"2.0") * low))
    @test iszero(breaking_onset(b, high, low; p=-one_t, E=one_t).index)
    @test iszero(breaking_onset(b, zero_t, one_t; p=high, E=low).index)
    @test zone_froude(high, low) ≈ T(sqrt(BigFloat(high) * (BigFloat(high) + low) / (2 * BigFloat(low)^2)))
    d = DAlessandroCriterion(T)
    @test breaking_onset(d, zero_t, high/4, -high, high/4).bci ≈
          T((BigFloat(high) * 5/4) / d.ctfn)
end

@testset "Matching axes, shared scalars and promotion" begin
    b = BarthelemyBannerCriterion(Float32)
    d = DAlessandroCriterion(Float32)
    k = KazoleaRicchiutoCriterion(Float32; froude_onset=2)
    u = Float32[0.8 0.9; 1.0 0.5]
    c = ones(Float32, 2, 2)
    original = copy(u)
    r = breaking_onset(b, u, 1; p=zeros(2, 2), E=1)
    @test all(a -> axes(a) == axes(u), r)
    @test r.breaking == (u .> b.threshold)
    @test eltype(r.index) == eltype(r.threshold) == eltype(r.margin) == Float64
    @test r.index == u
    @test r.margin == r.index .- r.threshold
    @test breaking_onset(b, (u, c), (c, zero(c))).index == u
    @test breaking_onset(b, tuple.(u, c), (1, 0)).index == u
    @test breaking_onset(b, (1, 0), tuple.(c, c)).index == fill(0.5f0, 2, 2)
    @test breaking_onset(b, (u, c), (1, 0); projection=:norm).index ≈ hypot.(u, c)
    @test breaking_onset(b, u, c; p=1f0, E=Float64.(c)).index == 2 .* u
    @test breaking_onset(b, 1f0, 2f0; p=big"1.0", E=1).index isa BigFloat
    @test breaking_onset(d, 0.1f0, 1, u, c).equivalent_slope === nothing
    result = breaking_onset(d, u, c, 0, 1; depth=4.0)
    @test all(a -> axes(a) == axes(u), result)
    @test result.equivalent_slope == result.bci ./ 2
    @test result.breaking == (result.margin .> 0)
    @test eltype(result.rate) == Float64
    @test breaking_onset(d, 0, 1, 0, 1; depth=big"4.0").bci isa BigFloat
    z = breaking_onset(k, 0, 0, 1, 1; age=u, froude=2 .* c)
    @test all(a -> axes(a) == axes(u), z)
    @test all(z.breaking) && all(z.froude_triggered)
    @test z.gamma ≈ 0.65f0 .- u ./ 10
    @test eltype(z.rate_threshold) == Float32
    @test breaking_onset(k, 0, 0, 1, 1; age=0.5).gamma isa Float64
    @test breaking_onset(k, 0, 0, 1, 1; froude=big"1.0").gamma isa BigFloat
    @test zone_froude(c, u) ≈ sqrt.((c .+ u) ./ (2 .* u.^2))
    @test breaking_onset(b, fill(0.9f0), 1).breaking isa Array{Bool, 0}
    @test breaking_onset(b, (fill(1), 0), (1, 0)).index[] == 1
    @test breaking_onset(d, 0, fill(1), 0, 1).rate isa Array{Float32, 0}
    @test breaking_onset(k, 0, 0, 1, 1; age=fill(5)).gamma[] == k.rate_final
    @test zone_froude(fill(1), 1) isa Array{Float64, 0}
    @test KazoleaRicchiutoCriterion(; rate_onset=0.15).rate_final == 0.15
    @test breaking_onset(k, 0, 0, 1f-24, 1f24; age=1f-25).gamma ≈ 0.64f0
    @test breaking_onset(k, 0, 0, 1f24, 1f-24; age=1f23).gamma ≈ 0.64f0
    @test u == original
    @test eltype(breaking_onset(b, Float32[], 1).index) == Float32
    @test eltype(breaking_onset(d, Float32[], 1, 1, 1).breaking) == Bool
    @test isempty(breaking_onset(k, 0, 0, 1, 1; age=Float32[]).gamma)
    @test_throws DimensionMismatch breaking_onset(b, u, ones(2))
    @test_throws DimensionMismatch breaking_onset(b, (u, ones(2)), (1, 0))
    @test_throws DimensionMismatch breaking_onset(d, u, c, 0, 1; depth=ones(1, 2))
    @test_throws DimensionMismatch breaking_onset(k, u, c, 1, 1; age=zeros(3))
    @test_throws DimensionMismatch zone_froude(u, ones(2, 1))
end

@testset "Input errors identify the quantity" begin
    b, d, k = BarthelemyBannerCriterion(), DAlessandroCriterion(), KazoleaRicchiutoCriterion()
    @test_throws ["rate_final", "rate_onset"] KazoleaRicchiutoCriterion(; rate_final=0.9)
    @test_throws ArgumentError KazoleaRicchiutoCriterion(Float16; rate_final=0.65001)
    @test_throws ArgumentError DAlessandroCriterion(Float16; ctfn=1e10)
    @test_throws ArgumentError BarthelemyBannerCriterion(Float32; threshold=1e-50)
    @test_throws ArgumentError KazoleaRicchiutoCriterion(Float16; froude_onset=1e8)
    @test_throws ArgumentError BarthelemyBannerCriterion(AbstractFloat)
    @test_throws ArgumentError DAlessandroCriterion(Int)
    @test_throws ArgumentError KazoleaRicchiutoCriterion(Bool)
    @test_throws ["projection", ":norm"] breaking_onset(b, 1, 1; projection=:unknown)
    @test_throws ["p", "E"] breaking_onset(b, 1, 1; p=0)
    @test_throws ["p", "E"] breaking_onset(b, 1, 1; E=1)
    @test_throws ["horizontal pairs"] breaking_onset(b, (0, 1), 1)
    @test_throws ["horizontal pairs"] breaking_onset(b, (0, 1, 2), (1, 0, 0))
    @test_throws ["nonzero"] breaking_onset(b, 1, 0)
    @test_throws ["nonzero"] breaking_onset(b, (1, 0), (0, 0))
    @test_throws ["H_max", "H_min"] zone_froude(1, 2)
    @test_throws ArgumentError breaking_onset(k, 0, 0, [1, 0], 1)
    @test_throws ArgumentError breaking_onset(b, (1, 0), (1, false))
    for x in (true, false, Inf, -Inf, NaN, -1, 0)
        @test_throws ArgumentError BarthelemyBannerCriterion(; threshold=x)
        @test_throws ArgumentError DAlessandroCriterion(; ctfn=x)
        @test_throws ArgumentError KazoleaRicchiutoCriterion(; slope_onset=x)
        @test_throws ArgumentError KazoleaRicchiutoCriterion(; rate_onset=x)
        @test_throws ArgumentError KazoleaRicchiutoCriterion(; duration_factor=x)
        if x != Inf
            @test_throws ArgumentError KazoleaRicchiutoCriterion(; froude_onset=x)
        end
        @test_throws ArgumentError breaking_onset(b, 0, 1; p=0, E=x)
        @test_throws ArgumentError breaking_onset(d, 0, x, 0, 1)
        @test_throws ArgumentError breaking_onset(d, 0, 1, 0, x)
        @test_throws ArgumentError breaking_onset(d, 0, 1, 0, 1; depth=x)
        @test_throws ArgumentError breaking_onset(k, 0, 0, x, 1)
        @test_throws ArgumentError breaking_onset(k, 0, 0, 1, x)
        @test_throws ArgumentError zone_froude(1, x)
        @test_throws ArgumentError zone_froude(x, 1)
        if x !== 0
            @test_throws ArgumentError KazoleaRicchiutoCriterion(; rate_final=x)
            @test_throws ArgumentError breaking_onset(k, x, 0, 1, 1)
            @test_throws ArgumentError breaking_onset(k, 0, 0, 1, 1; age=x)
            @test_throws ArgumentError breaking_onset(k, 0, 0, 1, 1; froude=x)
        end
        if x isa Bool || !isfinite(x)
            @test_throws ArgumentError breaking_onset(b, x, 1)
            @test_throws ArgumentError breaking_onset(b, 1, x)
            @test_throws ArgumentError breaking_onset(b, 1, 1; p=x, E=1)
            @test_throws ArgumentError breaking_onset(b, (1, x), (1, 1))
            @test_throws ArgumentError breaking_onset(d, x, 1, 0, 1)
            @test_throws ArgumentError breaking_onset(d, 0, 1, x, 1)
            @test_throws ArgumentError breaking_onset(k, 0, x, 1, 1)
        end
    end
end

function allocations(::Type{T}) where T
    b, d, k = BarthelemyBannerCriterion(T), DAlessandroCriterion(T), KazoleaRicchiutoCriterion(T)
    x, y = one(T), T(2)
    return (@allocated(breaking_onset(b, x, y)),
            @allocated(breaking_onset(b, (x, y), (y, x))),
            @allocated(breaking_onset(b, (x, y), (y, x); p=x, E=y, projection=:norm)),
            @allocated(breaking_onset(d, x, y, x, y)),
            @allocated(breaking_onset(d, x, y, x, y; depth=x)),
            @allocated(breaking_onset(k, x, y, x, y)),
            @allocated(breaking_onset(k, x, y, x, y; age=x, froude=y)),
            @allocated(zone_froude(y, x)))
end

@testset "No heap allocation for scalar onset in $T" for T in (Float32, Float64)
    allocations(T)
    @test all(iszero, allocations(T))
end
end
