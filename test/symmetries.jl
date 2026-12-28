# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module SymmetryTests

using Test, WaterWaveBase
import WaterWaveBase as W

# Concrete 1D periodic focusing cubic envelope equation i A_t + A_xx + 2 |A|² A = 0
# written in physical space on N uniform nodes of [0, L), using an explicit DFT so
# tests stay free of extra dependencies and work in Float32, Float64 and BigFloat.
struct PeriodicNLS{T <: AbstractFloat} <: AbstractWaveProblem{1, T}
    dom::PeriodicBoxDomain{1, T}
end

W.domain(p::PeriodicNLS) = p.dom
W.surface_representation(::PeriodicNLS) = EnvelopeSurface()
W.symmetries(::PeriodicNLS) = (
    Translation1D(),
    PhaseRotation(),
    GalileanBoost(),
    SpatialReflection(),
    ShiftReflect(),
    TimeReversal(),
)

function dft(u::AbstractVector{Complex{T}}) where {T}
    N = length(u)
    û = zeros(Complex{T}, N)
    two_pi = T(2) * T(π)
    for k in 0:N-1
        s = zero(Complex{T})
        for j in 0:N-1
            θ = -two_pi * k * j / N
            s += u[j + 1] * Complex{T}(cos(θ), sin(θ))
        end
        û[k + 1] = s / N
    end
    return û
end

function idft(û::AbstractVector{Complex{T}}) where {T}
    N = length(û)
    u = zeros(Complex{T}, N)
    two_pi = T(2) * T(π)
    for j in 0:N-1
        s = zero(Complex{T})
        for k in 0:N-1
            θ = two_pi * k * j / N
            s += û[k + 1] * Complex{T}(cos(θ), sin(θ))
        end
        u[j + 1] = s
    end
    return u
end

function wavenumbers(p::PeriodicNLS{T}) where {T}
    N = p.dom.sizes[1]
    L = p.dom.lengths[1]
    dk = T(2) * T(π) / L
    return T[j <= N ÷ 2 ? j * dk : (j - N) * dk for j in 0:N-1]
end

function grid_x(p::PeriodicNLS{T}) where {T}
    N = p.dom.sizes[1]
    L = p.dom.lengths[1]
    return T[j * (L / N) for j in 0:N-1]
end

# (g(s) u)(x) = u(x - s) multiplies Fourier mode k by exp(-i k s).
function W.apply_symmetry(p::PeriodicNLS{T}, sym::Translation1D, u::AbstractVector{Complex{T}}, s::Real) where {T}
    sym.axis == 1 || throw(ArgumentError("Only axis 1 exists in a 1D problem."))
    ks = wavenumbers(p)
    û = dft(u)
    sT = T(s)
    shifted = Complex{T}[û[j] * Complex{T}(cos(ks[j] * sT), -sin(ks[j] * sT)) for j in eachindex(ks)]
    return idft(shifted)
end

# T(u) = -∂_x u multiplies Fourier mode k by -i k.
function W.symmetry_generator(p::PeriodicNLS{T}, sym::Translation1D, u::AbstractVector{Complex{T}}) where {T}
    sym.axis == 1 || throw(ArgumentError("Only axis 1 exists in a 1D problem."))
    ks = wavenumbers(p)
    û = dft(u)
    return idft(Complex{T}[-im * ks[j] * û[j] for j in eachindex(ks)])
end

function W.apply_symmetry(::PeriodicNLS{T}, ::PhaseRotation, u::AbstractVector{Complex{T}}, θ::Real) where {T}
    θT = T(θ)
    rot = Complex{T}(cos(θT), sin(θT))
    return rot .* u
end

W.symmetry_generator(::PeriodicNLS{T}, ::PhaseRotation, u::AbstractVector{Complex{T}}) where {T} = im .* u

# Galilean boost on NLS for discrete wavenumber shift c (matching periodic lattice when c*L/(4π) ∈ Z,
# and locally differentiable in c for the boost generator (i/2) x u).
function W.apply_symmetry(p::PeriodicNLS{T}, sym::GalileanBoost, u::AbstractVector{Complex{T}}, c::Real) where {T}
    sym.axis == 1 || throw(ArgumentError("Only axis 1 exists in a 1D problem."))
    xs = grid_x(p)
    cT = T(c)
    return Complex{T}[u[j] * Complex{T}(cos(cT * xs[j] / 2), sin(cT * xs[j] / 2)) for j in eachindex(xs)]
end

function W.symmetry_generator(p::PeriodicNLS{T}, sym::GalileanBoost, u::AbstractVector{Complex{T}}) where {T}
    sym.axis == 1 || throw(ArgumentError("Only axis 1 exists in a 1D problem."))
    xs = grid_x(p)
    return Complex{T}[(im / T(2)) * xs[j] * u[j] for j in eachindex(xs)]
end

# Spatial reflection x -> -x (mod L): index j maps to mod(-j, N).
function W.apply_symmetry(::PeriodicNLS{T}, sym::SpatialReflection, u::AbstractVector{Complex{T}}) where {T}
    sym.axis == 1 || throw(ArgumentError("Only axis 1 exists in a 1D problem."))
    N = length(u)
    return Complex{T}[u[mod(-j, N) + 1] for j in 0:N-1]
end

# Shift-and-reflect on even N: x -> L/2 - x (mod L) with odd sign flip u -> -u(L/2 - x).
function W.apply_symmetry(::PeriodicNLS{T}, sym::ShiftReflect, u::AbstractVector{Complex{T}}) where {T}
    sym.shift_axis == 1 && sym.reflect_axis == 1 || throw(ArgumentError("Only axis 1 exists in a 1D problem."))
    N = length(u)
    half = N ÷ 2
    return Complex{T}[-u[mod(half - j, N) + 1] for j in 0:N-1]
end

# Time reversal for i A_t + A_xx + 2 |A|² A = 0 is complex conjugation A -> conj(A).
W.apply_symmetry(::PeriodicNLS{T}, ::TimeReversal, u::AbstractVector{Complex{T}}) where {T} = conj.(u)

# Right-hand side F(A) = i (A_xx + 2 |A|² A) so A_t = F(A).
function W.residual(p::PeriodicNLS{T}, u::AbstractVector{Complex{T}}) where {T}
    ks = wavenumbers(p)
    û = dft(u)
    uxx = idft(Complex{T}[-(ks[j]^2) * û[j] for j in eachindex(ks)])
    return im .* (uxx .+ T(2) .* abs2.(u) .* u)
end

# Linearized operator J(A) v = i (v_xx + 4 |A|² v + 2 A² conj(v)).
function W.jacobian_action(p::PeriodicNLS{T}, u::AbstractVector{Complex{T}}, v::AbstractVector{Complex{T}}) where {T}
    ks = wavenumbers(p)
    v̂ = dft(v)
    vxx = idft(Complex{T}[-(ks[j]^2) * v̂[j] for j in eachindex(ks)])
    return im .* (vxx .+ T(4) .* abs2.(u) .* v .+ T(2) .* (u .^ 2) .* conj.(v))
end

# Minimal 2D periodic wave mode to exercise Translation2D, axis=2 symmetries and ShiftReflect(1, 2).
struct TwoDMode{T <: AbstractFloat} <: AbstractWaveProblem{2, T}
    dom::PeriodicBoxDomain{2, T}
end

W.domain(p::TwoDMode) = p.dom
W.symmetries(::TwoDMode) = (
    Translation2D(),
    Translation1D(2),
    GalileanBoost(2),
    SpatialReflection(1),
    SpatialReflection(2),
    ShiftReflect(1, 2),
)

# State is a scalar complex amplitude a representing Re(a * exp(i (kx x + ky y))).
function W.apply_symmetry(p::TwoDMode{T}, ::Translation2D, s::Complex{T}, shift::Tuple{Real, Real}) where {T}
    kx = T(2) * T(π) / p.dom.lengths[1]
    ky = T(2) * T(π) / p.dom.lengths[2]
    θ = -(kx * T(shift[1]) + ky * T(shift[2]))
    return s * Complex{T}(cos(θ), sin(θ))
end

function W.symmetry_generator(p::TwoDMode{T}, ::Translation2D, s::Complex{T}) where {T}
    kx = T(2) * T(π) / p.dom.lengths[1]
    ky = T(2) * T(π) / p.dom.lengths[2]
    return (-im * kx * s, -im * ky * s)
end

# On a 2D array indexed by (ix, iy) on an even grid, ShiftReflect(1, 2) shifts x by Lx/2 and reflects y.
function W.apply_symmetry(::TwoDMode, sr::ShiftReflect, u::AbstractMatrix)
    nx, ny = size(u)
    out = similar(u)
    for j in 0:ny-1, i in 0:nx-1
        ii = sr.shift_axis == 1 ? mod(i + nx ÷ 2, nx) : i
        jj = sr.shift_axis == 2 ? mod(j + ny ÷ 2, ny) : j
        ii = sr.reflect_axis == 1 ? mod(-ii, nx) : ii
        jj = sr.reflect_axis == 2 ? mod(-jj, ny) : jj
        out[i + 1, j + 1] = u[ii + 1, jj + 1]
    end
    return out
end

struct CustomContinuous <: ContinuousSymmetry end
struct CustomDiscrete <: DiscreteSymmetry end
struct DirectSym <: AbstractSymmetry end
struct ParamContSym{N} <: ContinuousSymmetry end
struct ParamDiscSym{N} <: DiscreteSymmetry end
struct PlainProblem end

# Mock solvers defining untyped and AbstractSymmetry-typed methods to guard against ambiguities.
struct UntypedSymSolver end
W.apply_symmetry(::UntypedSymSolver, sym, state) = (sym, state)
W.apply_symmetry(::UntypedSymSolver, sym, state, param) = (sym, state, param)
W.symmetry_generator(::UntypedSymSolver, sym, state) = (sym, state)

struct AbstractSymSolver end
W.apply_symmetry(::AbstractSymSolver, sym::AbstractSymmetry, state) = (sym, state)
W.apply_symmetry(::AbstractSymSolver, sym::AbstractSymmetry, state, param) = (sym, state, param)
W.symmetry_generator(::AbstractSymSolver, sym::AbstractSymmetry, state) = (sym, state)

function alloc_bytes(f::F, args::Vararg{Any, N}) where {F, N}
    f(args...)
    return @allocated f(args...)
end

@testset "Symmetry types, traits and errors" begin
    cont = (Translation1D(), Translation1D(2), Translation2D(), PhaseRotation(), GalileanBoost(), GalileanBoost(2))
    disc = (SpatialReflection(), SpatialReflection(2), ShiftReflect(), ShiftReflect(2), ShiftReflect(1, 2), TimeReversal())

    for s in cont
        @test s isa ContinuousSymmetry
        @test s isa AbstractSymmetry
        @test isbitstype(typeof(s))
        @test !is_reversing(s)
        @test !is_reversing(typeof(s))
        @test !occursin('\n', sprint(show, s))
        @test_throws ["continuous symmetry", "symmetry_dimension"] symmetry_order(s)
        @test_throws ["continuous symmetry", "symmetry_dimension"] symmetry_order(typeof(s))
    end

    for s in disc
        @test s isa DiscreteSymmetry
        @test s isa AbstractSymmetry
        @test isbitstype(typeof(s))
        @test symmetry_dimension(s) == 0
        @test symmetry_dimension(typeof(s)) == 0
        @test symmetry_order(s) == 2
        @test symmetry_order(typeof(s)) == 2
        @test !occursin('\n', sprint(show, s))
    end

    @test symmetry_dimension(Translation1D()) == symmetry_dimension(Translation1D) == 1
    @test symmetry_dimension(Translation2D()) == symmetry_dimension(Translation2D) == 2
    @test symmetry_dimension(PhaseRotation()) == symmetry_dimension(PhaseRotation) == 1
    @test symmetry_dimension(GalileanBoost()) == symmetry_dimension(GalileanBoost) == 1
    @test is_reversing(TimeReversal()) && is_reversing(TimeReversal)
    @test !is_reversing(SpatialReflection()) && !is_reversing(ShiftReflect())

    @test Translation1D() == Translation1D(1)
    @test GalileanBoost() == GalileanBoost(1)
    @test SpatialReflection() == SpatialReflection(1)
    @test ShiftReflect() == ShiftReflect(1, 1)
    @test ShiftReflect(2) == ShiftReflect(2, 2)
    @test sprint(show, Translation1D(2)) == "Translation1D(axis=2)"
    @test sprint(show, ShiftReflect(1, 2)) == "ShiftReflect(shift_axis=1, reflect_axis=2)"

    for bad in (0, 3, -1, true, false)
        @test_throws ["axis = $bad", "1 for the first"] Translation1D(bad)
        @test_throws ["axis = $bad", "1 for the first"] GalileanBoost(bad)
        @test_throws ["axis = $bad", "1 for the first"] SpatialReflection(bad)
        @test_throws ["shift_axis = $bad", "1 for the first"] ShiftReflect(bad, 1)
        @test_throws ["reflect_axis = $bad", "1 for the first"] ShiftReflect(1, bad)
    end

    # Custom subtypes (including direct AbstractSymmetry and parametric UnionAll) fall back cleanly.
    @test_throws NotImplementedError symmetry_dimension(CustomContinuous())
    @test_throws NotImplementedError symmetry_order(CustomDiscrete())
    @test_throws NotImplementedError symmetry_dimension(DirectSym())
    @test_throws NotImplementedError symmetry_order(DirectSym())
    @test_throws NotImplementedError symmetry_order(DirectSym)
    @test_throws NotImplementedError symmetry_order(AbstractSymmetry)
    @test_throws NotImplementedError symmetry_dimension(ParamContSym)
    @test_throws NotImplementedError symmetry_order(ParamDiscSym)

    # Zero method ambiguities when solvers define untyped or AbstractSymmetry-typed methods.
    @test isempty(Test.detect_ambiguities(WaterWaveBase, @__MODULE__))
    for solver in (UntypedSymSolver(), AbstractSymSolver())
        @test apply_symmetry(solver, SpatialReflection(), 1.0) == (SpatialReflection(), 1.0)
        @test apply_symmetry(solver, Translation1D(), 1.0, 0.5) == (Translation1D(), 1.0, 0.5)
        @test symmetry_generator(solver, Translation1D(), 1.0) == (Translation1D(), 1.0)
    end

    # Unimplemented solver methods and wrong-arity guards.
    plain = PlainProblem()
    @test_throws ["WaterWaveBase.symmetries", "PlainProblem"] symmetries(plain)
    @test_throws ["WaterWaveBase.apply_symmetry", "PlainProblem"] apply_symmetry(plain, SpatialReflection(), 1.0)
    @test_throws ["WaterWaveBase.apply_symmetry", "PlainProblem"] apply_symmetry(plain, Translation1D(), 1.0, 0.5)
    @test_throws ["WaterWaveBase.symmetry_generator", "PlainProblem"] symmetry_generator(plain, Translation1D(), 1.0)
    @test_throws ["requires a group parameter", "apply_symmetry(problem, sym, state, parameter)"] apply_symmetry(plain, Translation1D(), 1.0)
    @test_throws ["takes no group parameter", "apply_symmetry(problem, sym, state)"] apply_symmetry(plain, SpatialReflection(), 1.0, 0.5)
    @test_throws ["no infinitesimal generator", "apply_symmetry"] symmetry_generator(plain, TimeReversal(), 1.0)

    # Zero-allocation trait queries.
    for s in (Translation1D(), Translation2D(), PhaseRotation(), GalileanBoost(), SpatialReflection(), ShiftReflect(), TimeReversal())
        @test alloc_bytes(symmetry_dimension, s) == 0
        @test alloc_bytes(is_reversing, s) == 0
    end
    for s in (SpatialReflection(), ShiftReflect(), TimeReversal())
        @test alloc_bytes(symmetry_order, s) == 0
    end
end

@testset "Group axioms, generators and equivariance on 1D periodic NLS" begin
    N = 16
    for T in (Float32, Float64, BigFloat)
        L = T(2) * T(π)
        p = PeriodicNLS(PeriodicBoxDomain(L, N))
        @test length(symmetries(p)) == 6
        xs = grid_x(p)
        # Smooth multi-mode wave profile with nonzero mean and asymmetric harmonics.
        u = Complex{T}[
            T(3)/10 + T(2)/5 * Complex{T}(cos(x), sin(x)) +
            T(1)/5 * Complex{T}(cos(2x), -sin(2x)) +
            T(1)/10 * Complex{T}(sin(3x), cos(3x))
            for x in xs
        ]
        u_orig = copy(u)
        tol = T === Float32 ? T(1e-4) : T === Float64 ? T(1e-12) : T(1e-50)

        # Continuous symmetries: identity, composition, inverse, generator and equivariance.
        for (sym, s1, s2, eps_fd) in (
            (Translation1D(), T(7)/10, -T(11)/20, T === Float32 ? T(1e-3) : T === Float64 ? T(1e-6) : T(1e-20)),
            (PhaseRotation(), T(9)/10, T(4)/10, T === Float32 ? T(1e-3) : T === Float64 ? T(1e-6) : T(1e-20)),
            (GalileanBoost(), T(4)/10, -T(3)/10, T === Float32 ? T(1e-3) : T === Float64 ? T(1e-6) : T(1e-20)),
        )
            # Identity
            @test isapprox(apply_symmetry(p, sym, u, zero(T)), u; atol = tol, rtol = tol)
            # Composition g(s1)(g(s2) u) == g(s1 + s2) u
            lhs = apply_symmetry(p, sym, apply_symmetry(p, sym, u, s2), s1)
            rhs = apply_symmetry(p, sym, u, s1 + s2)
            @test isapprox(lhs, rhs; atol = tol, rtol = tol)
            # Inverse g(-s1)(g(s1) u) == u
            inv_u = apply_symmetry(p, sym, apply_symmetry(p, sym, u, s1), -s1)
            @test isapprox(inv_u, u; atol = tol, rtol = tol)
            # Generator matches central finite difference
            gen = symmetry_generator(p, sym, u)
            fd = (apply_symmetry(p, sym, u, eps_fd) .- apply_symmetry(p, sym, u, -eps_fd)) ./ (T(2) * eps_fd)
            fd_tol = T === Float32 ? T(5e-3) : T === Float64 ? T(1e-7) : T(1e-30)
            @test isapprox(gen, fd; atol = fd_tol, rtol = fd_tol)
        end

        # Equivariance of F(A) under Translation1D and PhaseRotation, plus tangent equivariance J(u) T(u) = T(F(u)).
        Fu = residual(p, u)
        for (sym, s) in ((Translation1D(), T(6)/10), (PhaseRotation(), T(8)/10))
            gu = apply_symmetry(p, sym, u, s)
            @test isapprox(residual(p, gu), apply_symmetry(p, sym, Fu, s); atol = tol, rtol = tol)
            Tu = symmetry_generator(p, sym, u)
            @test isapprox(jacobian_action(p, u, Tu), symmetry_generator(p, sym, Fu); atol = tol, rtol = tol)
        end

        # Discrete involutions σ² = I and equivariance / time-reversal anti-equivariance.
        for sym in (SpatialReflection(), ShiftReflect(), TimeReversal())
            su = apply_symmetry(p, sym, u)
            @test isapprox(apply_symmetry(p, sym, su), u; atol = tol, rtol = tol)
            Fsu = residual(p, su)
            sFu = apply_symmetry(p, sym, Fu)
            expected = is_reversing(sym) ? -sFu : sFu
            @test isapprox(Fsu, expected; atol = tol, rtol = tol)
        end

        # Input state is never mutated.
        @test u == u_orig
    end
end

@testset "2D translation and shift-reflect symmetries" begin
    dom = PeriodicBoxDomain((4.0, 6.0), (8, 6))
    p = TwoDMode(dom)
    a = 1.2 - 0.7im
    @test apply_symmetry(p, Translation2D(), a, (0.0, 0.0)) == a
    g1 = apply_symmetry(p, Translation2D(), apply_symmetry(p, Translation2D(), a, (0.3, -0.5)), (-0.7, 1.1))
    g2 = apply_symmetry(p, Translation2D(), a, (-0.4, 0.6))
    @test g1 ≈ g2 rtol = 1e-13

    Tx, Ty = symmetry_generator(p, Translation2D(), a)
    ε = 1e-7
    @test Tx ≈ (apply_symmetry(p, Translation2D(), a, (ε, 0.0)) - apply_symmetry(p, Translation2D(), a, (-ε, 0.0))) / (2ε) rtol = 1e-8
    @test Ty ≈ (apply_symmetry(p, Translation2D(), a, (0.0, ε)) - apply_symmetry(p, Translation2D(), a, (0.0, -ε))) / (2ε) rtol = 1e-8

    grid = [sin(2π * i / 8) + 0.3 * cos(2π * j / 6) + 0.1 * sin(2π * (i / 8 + j / 6)) for i in 0:7, j in 0:5]
    sr = ShiftReflect(1, 2)
    once = apply_symmetry(p, sr, grid)
    twice = apply_symmetry(p, sr, once)
    @test once != grid
    @test twice == grid
end

end
