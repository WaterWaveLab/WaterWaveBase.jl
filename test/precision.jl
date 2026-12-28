# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module PrecisionTests

using Test
using WaterWaveBase
import WaterWaveBase as W

# Minimal custom extended-precision type mimicking a 106-bit Double64 without external dependencies.
struct MockDouble64 <: AbstractFloat
    val::BigFloat
end
MockDouble64(x::Real) = MockDouble64(setprecision(BigFloat, 128) do; BigFloat(x); end)
Base.one(::Type{MockDouble64}) = MockDouble64(1)
Base.zero(::Type{MockDouble64}) = MockDouble64(0)
Base.eps(::Type{MockDouble64}) = MockDouble64(ldexp(BigFloat(1), -104))
Base.eps(::MockDouble64) = eps(MockDouble64)
Base.BigFloat(x::MockDouble64) = x.val
Base.Float64(x::MockDouble64) = Float64(x.val)
Base.:/(a::MockDouble64, b::MockDouble64) = MockDouble64(setprecision(BigFloat, 128) do; a.val / b.val; end)
Base.:*(a::MockDouble64, b::MockDouble64) = MockDouble64(setprecision(BigFloat, 128) do; a.val * b.val; end)
Base.:-(a::MockDouble64, b::MockDouble64) = MockDouble64(setprecision(BigFloat, 128) do; a.val - b.val; end)
Base.:+(a::MockDouble64, b::MockDouble64) = MockDouble64(setprecision(BigFloat, 128) do; a.val + b.val; end)
Base.:<(a::MockDouble64, b::MockDouble64) = a.val < b.val
Base.:<=(a::MockDouble64, b::MockDouble64) = a.val <= b.val
Base.:(==)(a::MockDouble64, b::MockDouble64) = a.val == b.val
Base.isfinite(x::MockDouble64) = isfinite(x.val)
Base.isinf(x::MockDouble64) = isinf(x.val)
Base.isnan(x::MockDouble64) = isnan(x.val)
Base.promote_rule(::Type{MockDouble64}, ::Type{Float64}) = MockDouble64
Base.promote_rule(::Type{MockDouble64}, ::Type{Float32}) = MockDouble64
Base.promote_rule(::Type{MockDouble64}, ::Type{Float16}) = MockDouble64
Base.promote_rule(::Type{MockDouble64}, ::Type{BigFloat}) = BigFloat

# Minimal solver supporting escalate_precision to verify end-to-end promotion without mutation.
struct EscalatingOscillator{T <: AbstractFloat} <: AbstractWaveProblem{1, T}
    dom::PeriodicBoxDomain{1, T}
    omega::T
end

struct OscillatorState{T <: AbstractFloat} <: AbstractWaveState{1, T}
    q::T
    p::T
end

W.domain(prob::EscalatingOscillator) = prob.dom
W.kinetic_energy(::EscalatingOscillator{T}, s::OscillatorState{T}) where {T} = s.p^2 / T(2)
W.potential_energy(prob::EscalatingOscillator{T}, s::OscillatorState{T}) where {T} =
    (prob.omega * s.q)^2 / T(2)
function W.escalate_precision(prob::EscalatingOscillator{S}, s::OscillatorState{S},
                              ::Type{T}) where {S <: AbstractFloat, T <: AbstractFloat}
    dom_T = escalate_precision(prob.dom, T)
    return EscalatingOscillator{T}(dom_T, T(prob.omega)), OscillatorState{T}(T(s.q), T(s.p))
end

function bytes(f::F, args::Vararg{Any, N}) where {F, N}
    f(args...)
    return @allocated f(args...)
end

function bytes_type(f::F, ::Type{T}, args::Vararg{Any, N}) where {F, T, N}
    f(T, args...)
    return @allocated f(T, args...)
end

@testset "Mixed-precision escalation and conditioning contract" begin
    @testset "Unit roundoff and accumulator precision" begin
        @test unit_roundoff() === ldexp(1.0, -53)
        @test unit_roundoff(Float16) === ldexp(Float16(1), -11)
        @test unit_roundoff(Float32) === ldexp(1.0f0, -24)
        @test unit_roundoff(Float64) === ldexp(1.0, -53)
        @test unit_roundoff(1.5f0) === unit_roundoff(Float32)
        @test unit_roundoff(1.5) === unit_roundoff(Float64)
        @test unit_roundoff(MockDouble64) == MockDouble64(ldexp(BigFloat(1), -105))
        for bits in (64, 128, 256, 512)
            setprecision(BigFloat, bits) do
                @test unit_roundoff(BigFloat) == ldexp(BigFloat(1), -bits)
            end
        end
        @test_throws ArgumentError unit_roundoff(AbstractFloat)

        # Accumulator precision never narrows below either T or min_type.
        @test accumulator_precision(Float16) === Float64
        @test accumulator_precision(Float32) === Float64
        @test accumulator_precision(Float64) === Float64
        @test accumulator_precision(MockDouble64) === MockDouble64
        @test accumulator_precision(BigFloat) === BigFloat
        @test accumulator_precision(Float16, Float32) === Float32
        @test accumulator_precision(Float32, Float32) === Float32
        @test accumulator_precision(Float64, Float32) === Float64
        @test accumulator_precision(1.0f0) === Float64
        @test accumulator_precision(PeriodicBoxDomain(10.0f0, 32)) === Float64
        @test accumulator_precision(PeriodicBoxDomain(big"10.0", 32)) === BigFloat
        @test_throws ArgumentError accumulator_precision(AbstractFloat)
        @test_throws ArgumentError accumulator_precision(Float32, AbstractFloat)

        for T in (Float16, Float32, Float64)
            @test bytes(unit_roundoff, T) == 0
            @test bytes(accumulator_precision, T) == 0
        end
    end

    @testset "Higham conditioning error bound and exact bit requirement" begin
        # Exact identity against 256-bit BigFloat reference across IEEE and extended types.
        setprecision(BigFloat, 256) do
            for T in (Float16, Float32, Float64, MockDouble64, BigFloat)
                u = BigFloat(unit_roundoff(T))
                for κ in (1.0, 3.5, 10.0, 1e2, 1e4, 1e8, 1e13, 1e20)
                    for cb in (1.0, 2.5, 16.0)
                        ek = BigFloat(cb) * u * BigFloat(κ)
                        expected = ek >= 1 ? BigFloat(Inf) : (2 * ek) / (1 - ek)
                        got = conditioning_error_bound(T, κ; backward_factor = cb)
                        if isinf(expected)
                            @test isinf(got)
                        else
                            @test isapprox(BigFloat(got), expected; rtol = 32 * eps(Float64))
                        end
                    end
                end
            end
        end

        # High-precision BigFloat does not underflow when 2^-p < floatmin(Float64).
        setprecision(BigFloat, 1200) do
            b = conditioning_error_bound(BigFloat, 1e300)
            @test b isa BigFloat
            @test isfinite(b) && b > 0
            @test isapprox(b, 2 * BigFloat(1e300) * ldexp(BigFloat(1), -1200); rtol = 1e-50)
        end

        # Exact saturation at c_b * u * κ == 1 and singular κ == Inf.
        @test isinf(conditioning_error_bound(Float32, 2^24))
        @test isfinite(conditioning_error_bound(Float32, 2^24 - 1))
        @test isinf(conditioning_error_bound(Float64, Inf))
        @test isinf(conditioning_error_bound(BigFloat, Inf))

        # Monotonicity in κ, backward_factor, and unit roundoff.
        @test conditioning_error_bound(Float32, 10) < conditioning_error_bound(Float32, 100)
        @test conditioning_error_bound(Float32, 10; backward_factor = 1) <
              conditioning_error_bound(Float32, 10; backward_factor = 4)
        @test conditioning_error_bound(BigFloat, 100) <
              conditioning_error_bound(MockDouble64, 100) <
              conditioning_error_bound(Float64, 100) <
              conditioning_error_bound(Float32, 100) <
              conditioning_error_bound(Float16, 100)

        # Exact equivalence between required_precision_bits and B(p, κ; c_b) <= τ.
        setprecision(BigFloat, 512) do
            for κ in (1, 2, 10, 838, 839, 10^4, 10^8, 10^13, big(10)^25)
                for τ in (1//2, 2//3, 1e-2, 1e-4, 1e-6, 1e-12, 1e-20)
                    for cb in (1, 3, 10)
                        p = required_precision_bits(κ, τ; backward_factor = cb)
                        @test p >= 1
                        ek_p = BigFloat(cb) * ldexp(BigFloat(1), -p) * BigFloat(κ)
                        @test ek_p < 1 && (2 * ek_p) / (1 - ek_p) <= BigFloat(τ)
                        if p > 1
                            ek_prev = BigFloat(cb) * ldexp(BigFloat(1), -(p - 1)) * BigFloat(κ)
                            @test ek_prev >= 1 || (2 * ek_prev) / (1 - ek_prev) > BigFloat(τ)
                        end
                    end
                end
            end
        end

        # Exact power-of-two rational boundaries and non-power-of-two exact fractions.
        @test required_precision_bits(2^20, 2//3) == 22
        @test required_precision_bits(2^20 + 1, 2//3) == 23
        @test required_precision_bits(1, 2//3) == 2
        @test required_precision_bits(3, 6//29) == 5
        @test required_precision_bits(1, ldexp(1.0, -300)) == 302
        @test required_precision_bits(1, nextfloat(0.0)) == 1076
        for k in (1, 3, 5, 7, 17, 1000)
            for p_exact in (4, 11, 24, 53, 106, 256)
                τ_exact = (2 * k) // (big(2)^p_exact - k)
                if 0 < τ_exact < 1
                    @test required_precision_bits(k, τ_exact) == p_exact
                end
            end
        end
        # High-precision BigFloat input must be evaluated exactly regardless of ambient BigFloat precision.
        τ_512 = setprecision(BigFloat, 512) do
            ldexp(BigFloat(1), -400)
        end
        setprecision(BigFloat, 64) do
            @test required_precision_bits(1, τ_512) == 402
            @test precision(BigFloat) == 64
        end
        # Exact boundary agreement between required_precision_bits and assess_precision:
        # conditioning_error_bound(Float32, 1) rounds 2/(2^24 - 1) slightly down in Float64,
        # so the exact bound exceeds τ_f32_1 (requiring 25 bits and escalating) while nextfloat(τ_f32_1)
        # strictly exceeds the exact bound (requiring 24 bits and keeping Float32).
        τ_f32_1 = conditioning_error_bound(Float32, 1)
        @test required_precision_bits(1, τ_f32_1) == 25
        @test required_precision_bits(1, nextfloat(τ_f32_1)) == 24
        pol_below = PrecisionPolicy(; target_accuracy = τ_f32_1, warning_fraction = 1.0)
        @test assess_precision(Float32, pol_below; condition_number = 1).action === :escalate
        pol_above = PrecisionPolicy(; target_accuracy = nextfloat(τ_f32_1), warning_fraction = 1.0)
        @test assess_precision(Float32, pol_above; condition_number = 1).action === :keep
        pol_warn_above = PrecisionPolicy(; target_accuracy = 2 * nextfloat(τ_f32_1), warning_fraction = 0.5)
        @test assess_precision(Float32, pol_warn_above; condition_number = 1).action === :keep
        # Extreme κ / τ where direct multiplication would overflow Float64.
        p_huge = required_precision_bits(1e300, 1e-200)
        @test p_huge == required_precision_bits(BigFloat(1e300), BigFloat(1e-200))
        @test p_huge > 1600
        # Concurrent calls must never mutate BigFloat ambient precision.
        if Threads.nthreads() >= 2
            orig_prec = precision(BigFloat)
            setprecision(BigFloat, 64) do
                bad_reads = zeros(Int, Threads.nthreads())
                done = Threads.Atomic{Bool}(false)
                tasks = [Threads.@spawn begin
                    tid = Threads.threadid()
                    while !done[]
                        precision(BigFloat) == 64 || (bad_reads[tid] += 1)
                        yield()
                    end
                end for _ in 1:(Threads.nthreads() - 1)]
                for _ in 1:500
                    @test required_precision_bits(3, 6//29) == 5
                    @test required_precision_bits(1, τ_512) == 402
                end
                done[] = true
                foreach(wait, tasks)
                @test sum(bad_reads) == 0
                @test precision(BigFloat) == 64
            end
            @test precision(BigFloat) == orig_prec
        end

        # Zero allocations on IEEE types.
        for T in (Float16, Float32, Float64)
            @test bytes_type(conditioning_error_bound, T, 100.0) == 0
        end
        @test bytes(required_precision_bits, 1000.0, 1e-4) == 0

        # Input validation.
        @test_throws ArgumentError conditioning_error_bound(AbstractFloat, 10)
        @test_throws ArgumentError conditioning_error_bound(Float64, 0.5)
        @test_throws ArgumentError conditioning_error_bound(Float64, NaN)
        @test_throws ArgumentError conditioning_error_bound(Float64, true)
        @test_throws ArgumentError conditioning_error_bound(Float64, 10; backward_factor = 0.5)
        @test_throws ArgumentError conditioning_error_bound(Float64, 10; backward_factor = Inf)
        @test_throws ArgumentError conditioning_error_bound(Float64, 10; backward_factor = true)
        @test_throws ArgumentError required_precision_bits(Inf, 1e-4)
        @test_throws ArgumentError required_precision_bits(0.5, 1e-4)
        @test_throws ArgumentError required_precision_bits(10, 0.0)
        @test_throws ArgumentError required_precision_bits(10, 1.0)
        @test_throws ArgumentError required_precision_bits(10, 1e-4; backward_factor = 0.9)
        @test_throws ArgumentError required_precision_bits(true, 1e-4)
        @test_throws ArgumentError required_precision_bits(10, true)
    end

    @testset "Spectral tail ratio" begin
        # Exact closed-form geometric-series formula for analytic decay v_j = q^j.
        for K in (9, 12, 24, 64), q in (0.2, 0.5, 0.85), theta in (1//3, 1//4, 1//2)
            k = collect(0:K)
            v = [1234.0; [q^j for j in 1:K]]  # Large mean mode at k = 0 must be ignored.
            m = ceil(Int, (1 - theta) * K)
            expected = (q^(m - 1) - q^K) / (1 - q^K)
            got = spectral_tail_ratio(k, v; tail_fraction = theta)
            @test isapprox(got, expected; rtol = 1e-12)
            @test 0 <= got <= 1
        end

        # 2D isotropic wavenumber arrays work identically.
        k2d = [0.0 1.0 2.0; 1.0 sqrt(2.0) sqrt(5.0); 2.0 sqrt(5.0) sqrt(8.0)]
        v2d = [99.0 1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 2.0]
        # k_max = sqrt(8), (2/3) * sqrt(8) ≈ 1.8856 -> modes 2.0, sqrt(5), sqrt(8) are in tail (energy 2 out of 4).
        @test spectral_tail_ratio(k2d, v2d) == 0.5

        # Overflow-safe scaling on extreme finite variances.
        huge = fill(floatmax(Float64), 7)
        @test spectral_tail_ratio(collect(0:6), huge) == 3 / 6

        # Exact cutoff inequality k_j >= (1 - tail_fraction) * k_max without rounding drift.
        @test spectral_tail_ratio([6004799503160661, 9007199254740992], [1, 0]) == 0.0
        @test spectral_tail_ratio([2 / 3, 1.0], [1.0, 0.0]) == 0.0
        @test spectral_tail_ratio([1, 2], [1, 0]; tail_fraction = 1 // big(2)^500) == 0.0
        @test spectral_tail_ratio([1, 2], [1, 0]; tail_fraction = 1 - 1 // big(2)^500) == 1.0
        setprecision(BigFloat, 512) do
            tf_small = ldexp(BigFloat(1), -400)
            tf_near1 = BigFloat(1) - tf_small
            @test spectral_tail_ratio([1, 2], [1, 0]; tail_fraction = tf_small) == 0.0
            @test spectral_tail_ratio([1, 2], [1, 0]; tail_fraction = tf_near1) == 1.0
        end

        # Empty, mean-only, and zero-energy arrays return 0.
        @test spectral_tail_ratio(Float64[], Float64[]) == 0.0
        @test spectral_tail_ratio([0.0, 0.0], [5.0, 3.0]) == 0.0
        @test spectral_tail_ratio([0.0, 1.0, 2.0], [5.0, 0.0, 0.0]) == 0.0

        # Validation errors.
        @test_throws DimensionMismatch spectral_tail_ratio([1.0, 2.0], [1.0])
        @test_throws ArgumentError spectral_tail_ratio([-1.0, 1.0], [1.0, 1.0])
        @test_throws ArgumentError spectral_tail_ratio([1.0, 2.0], [1.0, -1.0])
        @test_throws ArgumentError spectral_tail_ratio([1.0, 2.0], [1.0, 1.0]; tail_fraction = 0.0)
        @test_throws ArgumentError spectral_tail_ratio([1.0, 2.0], [1.0, 1.0]; tail_fraction = 1.0)
        @test_throws ArgumentError spectral_tail_ratio([1.0, 2.0], [1.0, 1.0]; tail_fraction = true)
    end

    @testset "PrecisionPolicy, assess_precision, and multi-rung ladders" begin
        default_pol = PrecisionPolicy()
        @test default_pol.ladder == (Float32, Float64, BigFloat)
        @test default_pol.mode === :escalate
        @test default_pol.accumulator_min === Float64
        @test !occursin('\n', string(default_pol))
        @test occursin("PrecisionPolicy", string(default_pol))

        # No monitors passed -> keep.
        v_empty = assess_precision(Float32, default_pol)
        @test v_empty.action === :keep
        @test v_empty.current_type === Float32
        @test v_empty.target_type === Float32
        @test v_empty.accumulator_type === Float64
        @test v_empty.reasons == ()
        @test isnothing(v_empty.energy_drift) && isnothing(v_empty.spectral_tail)
        @test isnothing(v_empty.condition_number) && isnothing(v_empty.conditioning_bound)
        @test !occursin('\n', string(v_empty))
        @test !occursin("->", string(v_empty))

        # Well-behaved Float32 run stays in Float32 with Float64 accumulator.
        v_ok = assess_precision(Float32, default_pol;
                               energy_drift = 1e-5, spectral_tail = 1e-5, condition_number = 20)
        @test v_ok.action === :keep && v_ok.target_type === Float32 && v_ok.accumulator_type === Float64

        # Warning band across individual and combined triggers.
        v_warn = assess_precision(Float32, default_pol;
                                 energy_drift = 2e-4, spectral_tail = 5e-4, condition_number = 200)
        @test v_warn.action === :warn
        @test v_warn.target_type === Float32
        @test v_warn.reasons == (:energy_drift, :spectral_tail, :condition_number)

        # Single-rung escalation on Hamiltonian drift or spectral tail.
        v_ed = assess_precision(Float32, default_pol; energy_drift = 2e-3)
        @test v_ed.action === :escalate && v_ed.target_type === Float64 && v_ed.reasons == (:energy_drift,)
        @test occursin("Float32 -> Float64", string(v_ed))

        v_st = assess_precision(Float32, default_pol; spectral_tail = 0.05)
        @test v_st.action === :escalate && v_st.target_type === Float64 && v_st.reasons == (:spectral_tail,)

        # Overflow in Float32 energy drift escalates cleanly.
        v_ovf = assess_precision(Float32, default_pol; energy_drift = Inf)
        @test v_ovf.action === :escalate && v_ovf.target_type === Float64 && isinf(v_ovf.energy_drift)

        # Multi-rung conditioning jump: Float32 -> BigFloat when Float64 also violates target_accuracy.
        v_jump = assess_precision(Float32, default_pol; condition_number = 1e13)
        @test v_jump.action === :escalate
        @test v_jump.target_type === BigFloat
        @test v_jump.accumulator_type === BigFloat
        @test v_jump.reasons == (:condition_number,)

        # Custom 4-rung ladder with dependency-free MockDouble64 lands on MockDouble64 for κ = 1e13.
        pol4 = PrecisionPolicy(; ladder = (Float32, Float64, MockDouble64, BigFloat))
        v_d64 = assess_precision(Float32, pol4; condition_number = 1e13)
        @test v_d64.action === :escalate
        @test v_d64.target_type === MockDouble64
        @test v_d64.accumulator_type === MockDouble64
        # Extreme κ = 1e35 skips MockDouble64 too and lands on BigFloat.
        v_big = assess_precision(Float32, pol4; condition_number = 1e35)
        @test v_big.action === :escalate && v_big.target_type === BigFloat

        # Starting below ladder bottom (Float16 with default ladder) smoothly promotes to Float32 or Float64.
        v_f16_drift = assess_precision(Float16, default_pol; energy_drift = 5e-3)
        @test v_f16_drift.action === :escalate && v_f16_drift.target_type === Float32
        v_f16_cond = assess_precision(Float16, default_pol; condition_number = 10)
        @test v_f16_cond.action === :escalate && v_f16_cond.target_type === Float32
        v_f16_steep = assess_precision(Float16, default_pol; condition_number = 2000)
        @test v_f16_steep.action === :escalate && v_f16_steep.target_type === Float64

        # Short ladder ceiling behaviour: escalates to highest available rung, then reports :exhausted.
        pol2 = PrecisionPolicy(; ladder = (Float32, Float64))
        v_top = assess_precision(Float32, pol2; condition_number = 1e13)
        @test v_top.action === :escalate && v_top.target_type === Float64
        v_ex = assess_precision(Float64, pol2; condition_number = 1e13)
        @test v_ex.action === :exhausted && v_ex.target_type === Float64 && v_ex.reasons == (:condition_number,)
        v_sing = assess_precision(Float64, pol2; condition_number = Inf)
        @test v_sing.action === :exhausted && isinf(v_sing.conditioning_bound)

        # Modes :warn and :off.
        pol_warn = PrecisionPolicy(; mode = :warn)
        vw = assess_precision(Float32, pol_warn; energy_drift = 0.1, spectral_tail = 5e-4)
        @test vw.action === :warn && vw.target_type === Float32 && vw.reasons == (:energy_drift, :spectral_tail)

        pol_off = PrecisionPolicy(; mode = :off)
        vo = assess_precision(Float32, pol_off; energy_drift = 0.5, condition_number = 1e13)
        @test vo.action === :keep && vo.target_type === Float32 && vo.reasons == ()
        @test vo.energy_drift == 0.5 && isinf(vo.conditioning_bound)

        # Exact threshold equality does not trigger warning or escalation.
        v_eq_warn = assess_precision(Float32, default_pol;
                                    energy_drift = default_pol.energy_drift_warn,
                                    spectral_tail = default_pol.spectral_tail_warn)
        @test v_eq_warn.action === :keep
        v_eq_esc = assess_precision(Float32, default_pol;
                                   energy_drift = default_pol.energy_drift_escalate,
                                   spectral_tail = default_pol.spectral_tail_escalate)
        @test v_eq_esc.action === :warn

        # Termination bound: repeated escalation along an L-rung ladder finishes in at most L - 1 steps.
        T_cur = Float16
        steps = 0
        while true
            ver = assess_precision(T_cur, pol4; energy_drift = 1.0)
            if ver.action === :escalate
                steps += 1
                @test unit_roundoff(ver.target_type) < unit_roundoff(T_cur)
                T_cur = ver.target_type
            else
                @test ver.action === :exhausted && T_cur === BigFloat
                break
            end
        end
        @test steps == length(pol4.ladder)

        # Dispatch on domain, problem, and state.
        box32 = PeriodicBoxDomain(10.0f0, 32)
        prob32 = EscalatingOscillator(box32, 2.0f0)
        st32 = OscillatorState(1.0f0, 0.0f0)
        for obj in (box32, prob32, st32)
            v = assess_precision(obj, default_pol; energy_drift = 2e-3)
            @test v.action === :escalate && v.current_type === Float32 && v.target_type === Float64
        end

        # Policy validation errors.
        @test_throws ArgumentError PrecisionPolicy(; ladder = ())
        @test_throws ArgumentError PrecisionPolicy(; ladder = (Int, Float64))
        @test_throws ArgumentError PrecisionPolicy(; ladder = (AbstractFloat,))
        @test_throws ArgumentError PrecisionPolicy(; ladder = (Float64, Float32))
        @test_throws ArgumentError PrecisionPolicy(; ladder = (Float64, Float64))
        @test_throws ArgumentError PrecisionPolicy(; mode = :strict)
        @test_throws ArgumentError PrecisionPolicy(; energy_drift_warn = 1e-2, energy_drift_escalate = 1e-3)
        @test_throws ArgumentError PrecisionPolicy(; spectral_tail_warn = 0.2, spectral_tail_escalate = 0.1)
        @test_throws ArgumentError PrecisionPolicy(; spectral_tail_escalate = 1.5)
        @test_throws ArgumentError PrecisionPolicy(; target_accuracy = 1.0)
        @test_throws ArgumentError PrecisionPolicy(; warning_fraction = 0.0)
        @test_throws ArgumentError PrecisionPolicy(; backward_factor = 0.5)
        @test_throws ArgumentError PrecisionPolicy(; accumulator_min = AbstractFloat)

        # assess_precision input errors.
        @test_throws ArgumentError assess_precision(AbstractFloat)
        @test_throws ArgumentError assess_precision(Float32; energy_drift = -0.1)
        @test_throws ArgumentError assess_precision(Float32; energy_drift = NaN)
        @test_throws ArgumentError assess_precision(Float32; energy_drift = true)
        @test_throws ArgumentError assess_precision(Float32; spectral_tail = -0.01)
        @test_throws ArgumentError assess_precision(Float32; spectral_tail = 1.01)
        @test_throws ArgumentError assess_precision(Float32; spectral_tail = Inf)
        @test_throws ArgumentError assess_precision(Float32; condition_number = 0.9)
        @test_throws ArgumentError assess_precision(Float32; condition_number = NaN)
    end

    @testset "escalate_precision on domains and solvers" begin
        box32 = PeriodicBoxDomain((10.0f0, 20.0f0), (16, 32); depth = 2.0f0,
                                  gravity = standard_gravity(Float32), density = fresh_water_density(Float32))
        @test escalate_precision(box32, Float32) === box32
        box64 = escalate_precision(box32, Float64)
        @test box64 isa PeriodicBoxDomain{2, Float64}
        @test box64.lengths == Float64.(box32.lengths) && box64.sizes == box32.sizes
        @test box64.depth == Float64(box32.depth)
        box_big = escalate_precision(box64, BigFloat)
        @test box_big isa PeriodicBoxDomain{2, BigFloat}
        @test_throws ArgumentError escalate_precision(box64, Float32)
        @test_throws ArgumentError escalate_precision(box64, AbstractFloat)

        tank32 = BoundedBasinDomain(((0.0f0, 8.0f0), (-2.0f0, 1.0f0)); depth = 2.0f0, has_wavemaker = true)
        @test escalate_precision(tank32, Float32) === tank32
        tank64 = escalate_precision(tank32, Float64)
        @test tank64 isa BoundedBasinDomain{1, Float64}
        @test tank64.has_wavemaker && tank64.depth == 2.0
        @test_throws ArgumentError escalate_precision(tank64, Float32)

        coast32 = CoastalGridDomain(((120.0f0, 130.0f0), (2.0f0, 10.0f0));
                                    coordinates = :spherical, nested_levels = 2, datum = :mean_sea_level)
        @test escalate_precision(coast32, Float32) === coast32
        coast64 = escalate_precision(coast32, Float64)
        @test coast64 isa CoastalGridDomain{2, Float64}
        @test coast64.coordinates === :spherical && coast64.nested_levels == 2 && coast64.datum === :mean_sea_level
        @test_throws ArgumentError escalate_precision(coast64, Float32)

        # Solver promotion preserves exact binary values and eliminates Float32 drift on continuation.
        prob32 = EscalatingOscillator(PeriodicBoxDomain(2.0f0 * Float32(π), 16), 3.0f0)
        st32 = OscillatorState(1.0f0, 0.5f0)
        E0 = Float64(energy(prob32, st32))
        prob64, st64 = escalate_precision(prob32, st32, Float64)
        @test eltype(prob64) === Float64 && eltype(st64) === Float64
        @test isapprox(energy(prob64, st64), E0; rtol = 8 * eps(Float32))

        # Unimplemented objects throw NotImplementedError naming WaterWaveBase.escalate_precision.
        @test_throws NotImplementedError escalate_precision(42, Float64)
        @test_throws ["WaterWaveBase.escalate_precision", "Define"] escalate_precision(:dummy, :state, Float64)
    end
end

end
