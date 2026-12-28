# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module OperatorTests

using Test, WaterWaveBase
import WaterWaveBase as W

# Coupled two-field nonlinear wave-like system on a weighted space ⟨a, b⟩_M = ∑ m_j a_j b_j:
#   F_1(u) = α u_2 + β u_1 u_2 + γ u_1^3
#   F_2(u) = -ω² u_1 + δ u_1^2 + κ u_2^3
struct WeightedOscillator{T <: AbstractFloat}
    α::T
    β::T
    γ::T
    ω²::T
    δ::T
    κ::T
    weights::NTuple{2, T}
end

weighted_dot(p::WeightedOscillator, a, b) = p.weights[1] * a[1] * b[1] + p.weights[2] * a[2] * b[2]

function W.residual(p::WeightedOscillator, u)
    u1, u2 = u
    return (p.α * u2 + p.β * u1 * u2 + p.γ * u1^3,
            -p.ω² * u1 + p.δ * u1^2 + p.κ * u2^3)
end

function W.jacobian_action(p::WeightedOscillator, u, v)
    u1, u2 = u
    v1, v2 = v
    j11 = p.β * u2 + 3 * p.γ * u1^2
    j12 = p.α + p.β * u1
    j21 = -p.ω² + 2 * p.δ * u1
    j22 = 3 * p.κ * u2^2
    return (j11 * v1 + j12 * v2, j21 * v1 + j22 * v2)
end

# Adjoint with respect to ⟨a, b⟩_M = m_1 a_1 b_1 + m_2 a_2 b_2 is M⁻¹ Jᵀ M.
function W.adjoint_action(p::WeightedOscillator, u, w)
    u1, u2 = u
    w1, w2 = w
    m1, m2 = p.weights
    j11 = p.β * u2 + 3 * p.γ * u1^2
    j12 = p.α + p.β * u1
    j21 = -p.ω² + 2 * p.δ * u1
    j22 = 3 * p.κ * u2^2
    return (j11 * w1 + (m2 / m1) * j21 * w2,
            (m1 / m2) * j12 * w1 + j22 * w2)
end

# Cauchy product of two truncated scalar Taylor series (a_0, …, a_p) and (b_0, …, b_p).
function series_mul(a::AbstractVector{T}, b::AbstractVector{T}) where {T}
    n = length(a)
    c = zeros(T, n)
    for k in 0:n-1
        s = zero(T)
        for j in 0:k
            s += a[j + 1] * b[k - j + 1]
        end
        c[k + 1] = s
    end
    return c
end

function W.taylor_jet(p::WeightedOscillator{T}, series) where {T}
    n = length(series)
    u1 = T[s[1] for s in series]
    u2 = T[s[2] for s in series]
    u1u2 = series_mul(u1, u2)
    u1sq = series_mul(u1, u1)
    u1cu = series_mul(u1sq, u1)
    u2cu = series_mul(series_mul(u2, u2), u2)
    return [(p.α * u2[k] + p.β * u1u2[k] + p.γ * u1cu[k],
             -p.ω² * u1[k] + p.δ * u1sq[k] + p.κ * u2cu[k]) for k in 1:n]
end

function W.taylor_jet(p::WeightedOscillator{T}, u, v, order::Integer) where {T}
    order >= 0 || throw(ArgumentError("Got order = $order. Give a whole number ⩾ 0."))
    series = [(zero(T), zero(T)) for _ in 0:order]
    series[1] = (T(u[1]), T(u[2]))
    if order >= 1
        series[2] = (T(v[1]), T(v[2]))
    end
    return taylor_jet(p, series)
end

# Complex Hermitian example: F(z) = (a + i b) z + c conj(z) with real inner product Re(conj(a) b).
struct ComplexMode{T <: AbstractFloat}
    a::Complex{T}
    c::Complex{T}
end

W.residual(p::ComplexMode, z) = p.a * z + p.c * conj(z)
W.jacobian_action(p::ComplexMode, _, v) = p.a * v + p.c * conj(v)
# Re(conj(a v + c conj(v)) w) = Re(conj(v) (conj(a) w + c conj(w)))
W.adjoint_action(p::ComplexMode, _, w) = conj(p.a) * w + p.c * conj(w)

struct EmptyOperator end

@testset "Operator fallbacks and validation" begin
    e = EmptyOperator()
    @test_throws ["WaterWaveBase.residual", "EmptyOperator"] residual(e, 1.0)
    @test_throws ["WaterWaveBase.jacobian_action", "EmptyOperator"] jacobian_action(e, 1.0, 2.0)
    @test_throws ["WaterWaveBase.adjoint_action", "EmptyOperator"] adjoint_action(e, 1.0, 2.0)
    @test_throws ["WaterWaveBase.taylor_jet", "EmptyOperator"] taylor_jet(e, (1.0, 2.0))
    @test_throws ["WaterWaveBase.taylor_jet", "EmptyOperator"] taylor_jet(e, 1.0, 2.0, 3)
    @test_throws ["order = -1", "from 0 to"] taylor_jet(e, 1.0, 2.0, -1)
    @test_throws ["order = 1.5", "whole number"] taylor_jet(e, 1.0, 2.0, 1.5)
    @test_throws ["order = true", "whole number"] taylor_jet(e, 1.0, 2.0, true)
    @test_throws ["order = 1000000000000000000000000000000", "from 0 to"] taylor_jet(e, 1.0, 2.0, big(10)^30)
end

@testset "Jacobian, weighted adjoint and Taylor-jet identities" begin
    for T in (Float32, Float64, BigFloat)
        p = WeightedOscillator(T(3)/2, -T(4)/5, T(7)/10, T(11)/5, T(3)/4, -T(2)/5, (T(5)/2, T(7)/4))
        u = (T(6)/5, -T(3)/4)
        v = (T(2)/3, T(1)/2)
        w = (-T(4)/5, T(9)/10)
        z = (T(3)/7, -T(5)/8)
        tol = T === Float32 ? T(1e-5) : T === Float64 ? T(1e-13) : T(1e-60)

        # Linearity of jacobian_action and adjoint_action
        α, β = T(7)/10, -T(13)/10
        v_comb = (α * v[1] + β * z[1], α * v[2] + β * z[2])
        Jv = jacobian_action(p, u, v)
        Jz = jacobian_action(p, u, z)
        @test all(isapprox.(jacobian_action(p, u, v_comb), (α * Jv[1] + β * Jz[1], α * Jv[2] + β * Jz[2]); atol = tol, rtol = tol))

        w_comb = (α * w[1] + β * z[1], α * w[2] + β * z[2])
        Aw = adjoint_action(p, u, w)
        Az = adjoint_action(p, u, z)
        @test all(isapprox.(adjoint_action(p, u, w_comb), (α * Aw[1] + β * Az[1], α * Aw[2] + β * Az[2]); atol = tol, rtol = tol))

        # Exact weighted adjoint pairing ⟨J(u) v, w⟩_M == ⟨v, J(u)* w⟩_M
        lhs = weighted_dot(p, Jv, w)
        rhs = weighted_dot(p, v, Aw)
        @test isapprox(lhs, rhs; atol = tol, rtol = tol)

        # Directional derivative agrees with finite difference
        ε = T === Float32 ? T(1e-3) : T === Float64 ? T(1e-6) : T(1e-20)
        f_plus = residual(p, (u[1] + ε * v[1], u[2] + ε * v[2]))
        f_minus = residual(p, (u[1] - ε * v[1], u[2] - ε * v[2]))
        fd = ((f_plus[1] - f_minus[1]) / (2ε), (f_plus[2] - f_minus[2]) / (2ε))
        fd_tol = T === Float32 ? T(5e-3) : T === Float64 ? T(1e-8) : T(1e-30)
        @test all(isapprox.(Jv, fd; atol = fd_tol, rtol = fd_tol))

        # Exact ray Taylor jet for orders 0, 1 and 3 matches F(u + s v) exactly for any s.
        @test length(taylor_jet(p, u, v, 0)) == 1
        @test all(isapprox.(taylor_jet(p, u, v, 0)[1], residual(p, u); atol = tol, rtol = tol))
        @test length(taylor_jet(p, u, v, 1)) == 2
        @test all(isapprox.(taylor_jet(p, u, v, 1)[2], Jv; atol = tol, rtol = tol))
        jet = taylor_jet(p, u, v, 3)
        @test length(jet) == 4
        @test all(isapprox.(jet[1], residual(p, u); atol = tol, rtol = tol))
        @test all(isapprox.(jet[2], Jv; atol = tol, rtol = tol))
        s = T(7)/10
        exact_shift = residual(p, (u[1] + s * v[1], u[2] + s * v[2]))
        poly_shift = (
            jet[1][1] + s * jet[2][1] + s^2 * jet[3][1] + s^3 * jet[4][1],
            jet[1][2] + s * jet[2][2] + s^2 * jet[3][2] + s^3 * jet[4][2],
        )
        @test all(isapprox.(exact_shift, poly_shift; atol = tol, rtol = tol))

        # General ANM curve jet U(a) = U_0 + a U_1 + a² U_2 + a³ U_3 matches F(U(a)) through O(a^3).
        series = [u, v, w, z]
        cjet = taylor_jet(p, series)
        a = T === Float32 ? T(1e-2) : T === Float64 ? T(1e-4) : T(1e-12)
        Ua = (
            u[1] + a * v[1] + a^2 * w[1] + a^3 * z[1],
            u[2] + a * v[2] + a^2 * w[2] + a^3 * z[2],
        )
        Fa = residual(p, Ua)
        trunc = (
            cjet[1][1] + a * cjet[2][1] + a^2 * cjet[3][1] + a^3 * cjet[4][1],
            cjet[1][2] + a * cjet[2][2] + a^2 * cjet[3][2] + a^3 * cjet[4][2],
        )
        rem_tol = 50 * a^4
        @test abs(Fa[1] - trunc[1]) <= rem_tol && abs(Fa[2] - trunc[2]) <= rem_tol

        # Polarization identities: recover exact bilinear D²F(u)[v, w] and trilinear D³F(u)[v, w, z].
        # Since F_2(d) = (1/2) D²F(u)[d, d], F_2(v + w) - F_2(v - w) = 2 D²F(u)[v, w].
        add2(x, y) = (x[1] + y[1], x[2] + y[2])
        sub2(x, y) = (x[1] - y[1], x[2] - y[2])
        f2_plus = taylor_jet(p, u, add2(v, w), 2)[3]
        f2_minus = taylor_jet(p, u, sub2(v, w), 2)[3]
        B_pol = ((f2_plus[1] - f2_minus[1]) / 2, (f2_plus[2] - f2_minus[2]) / 2)
        B_exact = (
            p.β * (v[1] * w[2] + v[2] * w[1]) + 6 * p.γ * u[1] * v[1] * w[1],
            2 * p.δ * v[1] * w[1] + 6 * p.κ * u[2] * v[2] * w[2],
        )
        @test all(isapprox.(B_pol, B_exact; atol = tol, rtol = tol))

        d_ppp = taylor_jet(p, u, add2(add2(v, w), z), 3)[4]
        d_ppm = taylor_jet(p, u, sub2(add2(v, w), z), 3)[4]
        d_pmp = taylor_jet(p, u, add2(sub2(v, w), z), 3)[4]
        d_mpp = taylor_jet(p, u, add2(sub2(w, v), z), 3)[4]
        C_pol = (
            (d_ppp[1] - d_ppm[1] - d_pmp[1] - d_mpp[1]) / 4,
            (d_ppp[2] - d_ppm[2] - d_pmp[2] - d_mpp[2]) / 4,
        )
        C_exact = (6 * p.γ * v[1] * w[1] * z[1], 6 * p.κ * v[2] * w[2] * z[2])
        @test all(isapprox.(C_pol, C_exact; atol = tol, rtol = tol))
    end
end

@testset "Complex real-linear adjoint pairing" begin
    for T in (Float32, Float64, BigFloat)
        p = ComplexMode(Complex{T}(T(3)/2, -T(4)/5), Complex{T}(-T(1)/3, T(7)/10))
        v = Complex{T}(T(5)/4, -T(2)/3)
        w = Complex{T}(-T(7)/8, T(9)/5)
        tol = T === Float32 ? T(1e-5) : T === Float64 ? T(1e-13) : T(1e-60)
        @test isapprox(residual(p, v), p.a * v + p.c * conj(v); atol = tol, rtol = tol)
        lhs = real(conj(jacobian_action(p, zero(v), v)) * w)
        rhs = real(conj(v) * adjoint_action(p, zero(v), w))
        @test isapprox(lhs, rhs; atol = tol, rtol = tol)
    end
end

end
