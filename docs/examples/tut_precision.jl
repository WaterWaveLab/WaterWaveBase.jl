# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf

function accumulate_energy_sq(samples::Vector{Float32}, ::Type{A}) where {A <: AbstractFloat}
    acc = zero(A)
    for x in samples
        acc += A(x) * A(x)
    end
    return acc
end

prec_n = 500_000
prec_samples = Float32[0.1f0 + 0.02f0 * sin(2.0f0 * Float32(π) * j / 1024.0f0)
                       for j in 0:(prec_n - 1)]
prec_acc_type = accumulator_precision(Float32)
prec_sum32 = accumulate_energy_sq(prec_samples, Float32)
prec_sum64 = accumulate_energy_sq(prec_samples, prec_acc_type)
prec_sum_err = abs(Float64(prec_sum32) - prec_sum64) / prec_sum64
prec_u_ratio = unit_roundoff(Float32) / unit_roundoff(Float64)
prec_v_sum = assess_precision(Float32; energy_drift = prec_sum_err)
@assert prec_acc_type === Float64 && prec_u_ratio == 2^29
@assert prec_sum_err > 1e-4 && prec_v_sum.action === :warn
@printf("u(Float32)/u(Float64) = %d   500k-cell sum drift = %.2e (%s)\n",
        Int(prec_u_ratio), prec_sum_err, prec_v_sum.action)
##
prec_pol = PrecisionPolicy()
prec_box32 = PeriodicBoxDomain(100.0f0, 256; depth = 10.0f0,
                               gravity = standard_gravity(Float32))
prec_ks = collect(0:32)
prec_calm_v = vcat(0.0, [exp(-2 * 0.25 * k) for k in 1:32])
prec_steep_v = vcat(0.0, [exp(-2 * 0.04 * k) for k in 1:32])
prec_tail_calm = spectral_tail_ratio(prec_ks, prec_calm_v)
prec_tail_steep = spectral_tail_ratio(prec_ks, prec_steep_v)
prec_v_calm = assess_precision(prec_box32, prec_pol;
                               spectral_tail = prec_tail_calm)
prec_v_steep = assess_precision(prec_box32, prec_pol;
                                spectral_tail = prec_tail_steep)
prec_box64 = escalate_precision(prec_box32, prec_v_steep.target_type)
@assert prec_v_calm.action === :keep && prec_v_steep.action === :escalate
@assert prec_v_steep.target_type === Float64 && eltype(prec_box32) === Float32
@assert eltype(prec_box64) === Float64 && prec_box64.depth == 10.0
@printf("calm tail = %.2e (%s)   steep tail = %.4f (%s -> %s)\n",
        prec_tail_calm, prec_v_calm.action, prec_tail_steep,
        prec_v_steep.action, prec_v_steep.target_type)
##
function solve_illcond_pair(::Type{T}, δ) where {T <: AbstractFloat}
    d = T(δ)
    b1 = T(4) / T(3)
    b2 = T(4) / T(3) + d / T(3)
    x2 = (b2 - b1) / d
    x1 = b1 - x2
    return hypot(Float64(x1) - 1.0, Float64(x2) - 1.0 / 3.0) /
           hypot(1.0, 1.0 / 3.0)
end

for δ in (1e-2, 1e-4, 1e-6)
    κ = 4.0 / δ
    e32 = solve_illcond_pair(Float32, δ)
    e64 = solve_illcond_pair(Float64, δ)
    b32 = conditioning_error_bound(Float32, κ)
    @printf("κ = %.0e  Float32 err = %.2e (bound %.2e)  Float64 err = %.2e\n",
            κ, e32, b32, e64)
end
prec_bits_1e13 = required_precision_bits(1e13, prec_pol.target_accuracy)
prec_v_jump = assess_precision(Float32, prec_pol; condition_number = 1e13)
@assert prec_bits_1e13 == 58
@assert prec_v_jump.action === :escalate && prec_v_jump.target_type === BigFloat
@printf("κ = 1e13: required bits = %d  verdict = %s -> %s\n",
        prec_bits_1e13, prec_v_jump.action, prec_v_jump.target_type)
##
struct EscalatingWaveProblem{T <: AbstractFloat} <: AbstractWaveProblem{1, T}
    box::PeriodicBoxDomain{1, T}
end
struct EscalatingWaveState{T <: AbstractFloat} <: AbstractWaveState{1, T}
    eta::Vector{T}
end
WaterWaveBase.domain(p::EscalatingWaveProblem) = p.box
function WaterWaveBase.escalate_precision(
    p::EscalatingWaveProblem{S}, st::EscalatingWaveState{S}, ::Type{T}
) where {S <: AbstractFloat, T <: AbstractFloat}
    return EscalatingWaveProblem(escalate_precision(p.box, T)),
           EscalatingWaveState(T.(st.eta))
end

function run_escalation_demo(p0, s0, pol)
    p, s = p0, s0
    stages = ((:calm, 1e-5, 1e-6, 20.0),
              (:steep, 1e-5, 0.05, 50.0),
              (:narrow, 1e-5, 1e-4, 1e13))
    types = DataType[]
    for (name, ed, st, κ) in stages
        v = assess_precision(p, pol; energy_drift = ed,
                             spectral_tail = st, condition_number = κ)
        if v.action === :escalate
            p, s = escalate_precision(p, s, v.target_type)
        end
        push!(types, eltype(p))
        @printf("stage %-6s  verdict=%-8s  active=%s  acc=%s\n",
                string(name), string(v.action), eltype(p), v.accumulator_type)
    end
    return types
end

prec_p0 = EscalatingWaveProblem(prec_box32)
prec_s0 = EscalatingWaveState(Float32[0.1f0, -0.1f0])
prec_hist = run_escalation_demo(prec_p0, prec_s0, prec_pol)
prec_warn_pol = PrecisionPolicy(; mode = :warn)
prec_warn_v = assess_precision(prec_p0, prec_warn_pol; condition_number = 1e13)
@assert prec_hist == [Float32, Float64, BigFloat]
@assert prec_warn_v.action === :warn && prec_warn_v.target_type === Float32
##
prec_gpu_pol = PrecisionPolicy(; ladder = (Float32, Float64))
prec_exh = assess_precision(Float64, prec_gpu_pol; condition_number = 1e13)
prec_narrow_msg = try
    escalate_precision(prec_box64, Float32)
    ""
catch err
    err isa ArgumentError ? sprint(showerror, err) : rethrow()
end
prec_basin64 = escalate_precision(
    BoundedBasinDomain(((0.0f0, 10.0f0), (-1.0f0, 0.5f0)); depth = 1.0f0),
    Float64)
prec_coast64 = escalate_precision(
    CoastalGridDomain(((0.0f0, 100.0f0),)), Float64)
@assert prec_exh.action === :exhausted && !isempty(prec_narrow_msg)
@assert eltype(prec_basin64) === Float64 && eltype(prec_coast64) === Float64
@printf("GPU-only ladder at κ=1e13: %s\n", prec_exh.action)
@printf("narrowing refused: %s\n", first(split(prec_narrow_msg, '\n')))
