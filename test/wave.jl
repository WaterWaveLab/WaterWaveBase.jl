# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module StandingWaveTests

using Test, WaterWaveBase

# Use the solver from the help itself. Add the measurements that do not
# enter the quarter-period demonstration.
text = string(Base.Docs.doc(WaterWaveBase))
example = only(eachmatch(r"```jldoctest\n(.*?)\n# output"s, text))
include_string(@__MODULE__, example[1], "WaterWaveBase help")

W.bathymetry(p::Wave, coords...) = domain(p).depth
W.surface_representation(p::Wave) = surface_representation(domain(p))
W.surface_nodes(p::Wave, s) = (grid(p), surface_elevation(p, s))
# For this deep-water mode the linear surface flux has multiplier |k| = 1.
W.dirichlet_neumann(p::Wave, s) = surface_potential(p, s)
function W.normal_velocity(p::Wave, s)
    slope = -real(s[]) .* sin.(grid(p))
    return dirichlet_neumann(p, s) ./ hypot.(1, slope)
end
W.momentum(::Wave, s) = [0.0]
W.conserved_quantities(p::Wave, s) = (excess_volume = excess_volume(p, s), energy = energy(p, s), momentum = momentum(p, s))
W.diagnostics(p::Wave, s) = (crest = maximum(surface_elevation(p, s)), energy = energy(p, s))
W.capabilities(p::Wave) = SolverCapabilities(horizontal_dimension = 1, domain_type = typeof(domain(p)),
    time_reversible = true, conserves_energy = true, conserves_momentum = true)

# The interior potential is b exp(z) cos(x), with b′ = −a.
function W.subsurface_kinematics(::Wave, s, points)
    a, b = reim(s[])
    return map(points) do (x, z)
        direction = exp(z) .* (-sin(x), cos(x))
        (velocity = b .* direction, acceleration = -a .* direction, pressure = a * exp(z) * cos(x))
    end
end

W.subsurface_velocity(p::Wave, s, points) = [v.velocity for v in subsurface_kinematics(p, s, points)]
W.reverse_flow!(s, ::Wave) = (s[] = conj(s[]); s)

function W.time_reversal_check(s, p::Wave, duration)
    trial = Ref(s[])
    for _ in 1:2
        evolve!(trial, p, duration)
        reverse_flow!(trial, p)
    end
    return abs(trial[] - s[])
end

@testset "One wavelength on a periodic interval" begin
    @test domain(p).sizes == (8,)
    @test horizontal_dimension(domain(p)) == capabilities(p).horizontal_dimension == 1
    @test surface_representation(p) == capabilities(p).surface == GraphSurface()
    @test bathymetry(p) == bathymetry(p, 0) == Inf
    @test volume(p, s) == Inf
    @test excess_volume(p, s) == conserved_quantities(p, s).excess_volume == 0
    @test momentum(p, s) == [0]
    @test initial ≈ π * 0.01^2 / 2
    @test kinetic_energy(p, s) ≈ initial
    @test potential_energy(p, s) < eps()^2
    @test energy(p, s) ≈ initial
    @test maximum(abs, surface_elevation(p, s)) < eps()
    @test surface_potential(p, s)[1] ≈ -0.01
    @test normal_velocity(p, s)[5] ≈ dirichlet_neumann(p, s)[5] ≈ 0.01
    # A quarter of the way to the next trough both the slope and the flux are nonzero.
    trial = Ref(0.1 - 0.2im)
    flux = dirichlet_neumann(p, trial)[2]
    speed = normal_velocity(p, trial)[2]
    @test flux ≈ -0.2 / √2
    @test speed ≈ flux / sqrt(1 + 0.1^2 / 2)
    @test abs(speed) < abs(flux)
    @test surface_nodes(p, s) == (grid(p), surface_elevation(p, s))
    @test only(subsurface_velocity(p, s, [(0, -1)]))[2] ≈ -0.01exp(-1)
    @test reverse_flow!(s, p) === s
    @test surface_potential(p, s)[1] ≈ 0.01
    @test step!(s, p, π/2) === s
    @test diagnostics(p, s).crest ≈ 0.01
    @test conserved_quantities(p, s).energy ≈ initial
    v = only(subsurface_kinematics(p, s, [(0, -1)]))
    @test v.pressure ≈ 0.01exp(-1)
    @test v.acceleration[2] ≈ -v.pressure
    @test time_reversal_check(s, p, 1.3) <= 8eps(abs(s[]))
    @test evolve!(s, p, π) === s
    @test surface_elevation(p, s)[1] ≈ -0.01
end

end
