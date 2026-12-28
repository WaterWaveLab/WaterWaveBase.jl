# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, WaterWaveTestSuite
import WaterWaveBase as W

struct Mode{T} <: AbstractWaveProblem{1,T}
    box::PeriodicBoxDomain{1,T}
end
function make(T)
    box = PeriodicBoxDomain(2T(π), 16; depth=log(T(3))/2, gravity=T(2))
    return Mode(box), T[1, 2] / 64
end
W.domain(p::Mode) = p.box
W.bathymetry(p::Mode) = p.box.depth
W.surface_representation(::Mode) = GraphSurface()
grid(p) = (0:15) .* (p.box.lengths[1]/16)
W.surface_elevation(p::Mode, s) = s[1] .* cos.(grid(p))
W.surface_potential(p::Mode, s) = s[2] .* cos.(grid(p))
W.volume(p::Mode, s) = p.box.depth * p.box.lengths[1]
W.excess_volume(::Mode, s) = zero(eltype(s))
W.kinetic_energy(::Mode, s) = π * s[2]^2 / 4
W.potential_energy(::Mode, s) = π * s[1]^2
W.momentum(::Mode, s) = zero(eltype(s))
W.conserved_quantities(p::Mode, s) =
    (volume=volume(p,s), excess_volume=excess_volume(p,s),
     energy=energy(p,s), momentum=momentum(p,s))
W.capabilities(::Mode) = SolverCapabilities(horizontal_dimension=1,
    domain_type=PeriodicBoxDomain, time_reversible=true,
    conserves_energy=true, conserves_momentum=true, arbitrary_precision=true)
function W.step!(s, ::Mode, dt)
    a, b = s
    u, v = sincos(dt)
    s[1], s[2] = v*a + u*b/2, v*b - 2u*a
    s
end
W.evolve!(s, p::Mode, duration) = step!(s, p, duration)
W.reverse_flow!(s, ::Mode) = (s[2] = -s[2]; s)

exact(T,t) = T[cos(t)+sin(t), 2cos(t)-2sin(t)] / 64
for T in (Float32, Float64, BigFloat)
    p, s = make(T)
    shape = cospi.(T.(0:15) / 8)
    @assert isapprox(surface_elevation(p,s), shape/64; atol=32eps(T), rtol=0)
    @assert isapprox(surface_potential(p,s), shape/32; atol=32eps(T), rtol=0)
    known = (volume=T(π)*log(T(3)), excess_volume=0,
             energy=T(π)/2048, momentum=0)
    r = check_solver(make; T, times=[0.5, 1.25], exact, known,
                     atol=S -> 32eps(S))
    @assert passed(r) r
    println(T, " passed ", length(r), " checks")
end
