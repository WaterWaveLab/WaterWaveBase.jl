# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using WaterWaveBase

# The first solver stores elevation and potential. The second follows a folding crest.

struct DummyPeriodicProblem{D, T <: AbstractFloat} <: AbstractWaveProblem{D, T}
    dom::PeriodicBoxDomain{D, T}
end

struct DummyPeriodicState{D, T <: AbstractFloat} <: AbstractWaveState{D, T}
    eta::Vector{T}
    psi::Vector{T}
end

WaterWaveBase.domain(p::DummyPeriodicProblem) = p.dom
WaterWaveBase.bathymetry(p::DummyPeriodicProblem) = p.dom.depth
WaterWaveBase.surface_representation(::DummyPeriodicProblem) = GraphSurface()
WaterWaveBase.surface_elevation(::DummyPeriodicProblem, s::DummyPeriodicState) = s.eta
WaterWaveBase.surface_potential(::DummyPeriodicProblem, s::DummyPeriodicState) = s.psi
WaterWaveBase.excess_volume(p::DummyPeriodicProblem, s::DummyPeriodicState) =
    prod(p.dom.lengths) * sum(s.eta) / length(s.eta)
WaterWaveBase.volume(p::DummyPeriodicProblem, s::DummyPeriodicState) =
    prod(p.dom.lengths) * p.dom.depth + excess_volume(p, s)
WaterWaveBase.kinetic_energy(::DummyPeriodicProblem{D, T}, s::DummyPeriodicState{D, T}) where {D, T} =
    T(0.5) * sum(abs2, s.psi)
WaterWaveBase.potential_energy(p::DummyPeriodicProblem{D, T}, s::DummyPeriodicState{D, T}) where {D, T} =
    T(0.5) * p.dom.gravity * sum(abs2, s.eta)

function WaterWaveBase.reverse_flow!(s::DummyPeriodicState, ::DummyPeriodicProblem)
    s.psi .*= -one(eltype(s.psi))
    return s
end

WaterWaveBase.capabilities(p::DummyPeriodicProblem{D}) where {D} = SolverCapabilities(
    horizontal_dimension = D,
    domain_type = PeriodicBoxDomain,
    surface = GraphSurface(),
    arbitrary_precision = true,
    gpu_capable = true,
    time_reversible = true,
    conserves_energy = true,
    conserves_momentum = true,
)

struct DummyBasinProblem{T <: AbstractFloat} <: AbstractWaveProblem{1, T}
    dom::BoundedBasinDomain{1, T}
end

struct DummyOverturningState{T <: AbstractFloat} <: AbstractWaveState{1, T}
    x::Vector{T}
    z::Vector{T}
    overturning::Bool
end

WaterWaveBase.domain(p::DummyBasinProblem) = p.dom
WaterWaveBase.surface_representation(::DummyBasinProblem) = ParametricSurface()
WaterWaveBase.surface_nodes(::DummyBasinProblem, s::DummyOverturningState) = (s.x, s.z)
function WaterWaveBase.surface_elevation(::DummyBasinProblem, s::DummyOverturningState)
    s.overturning && throw(OverturningSurfaceError())
    return s.z
end
# Integrate the piecewise linear profile in the direction of the nodes.
function WaterWaveBase.excess_volume(::DummyBasinProblem, s::DummyOverturningState)
    sum((s.x[i+1] - s.x[i]) * (s.z[i+1] + s.z[i]) / 2 for i in 1:length(s.x)-1)
end
function WaterWaveBase.volume(p::DummyBasinProblem, s::DummyOverturningState)
    left, right = p.dom.bounds[1]
    (right - left) * p.dom.depth + excess_volume(p, s)
end
WaterWaveBase.capabilities(::DummyBasinProblem) = SolverCapabilities(
    horizontal_dimension = 1,
    domain_type = BoundedBasinDomain,
    surface = ParametricSurface(),
    variable_bed = true,
    overturning = true,
    arbitrary_precision = true,
    time_reversible = true,
    conserves_energy = true,
)

# A one-way wave of speed one on a circle, given by its mean and two Fourier coefficients.
struct OneWay end
WaterWaveBase.evolve!(u, ::OneWay, t) = (u .*= cis.(-[0, 1, -1] .* t))
WaterWaveBase.reverse_flow!(u, ::OneWay) = conj!(u)
struct BareState{T} <: AbstractWaveState{1, T}
    η::Vector{T}
end
WaterWaveBase.surface_elevation(s::BareState) = s.η

# Count the bytes that a second call allocates, inside a function so that the caller adds none.
function bytes(f::F, args::Vararg{Any, N}) where {F, N}
    f(args...)
    return @allocated f(args...)
end

@testset "WaterWaveBase" begin
    @testset "Conventions and generic linear dispersion" begin
        for T in (Float32, Float64, BigFloat)
            g = standard_gravity(T)
            @test g isa T
            @test g == parse(T, "9.80665")
            @test fresh_water_density(T) isa T
            @test fresh_water_density(T) == T(1000)
            @test seawater_density(T) isa T
            @test seawater_density(T) == T(1025)
            @test water_surface_tension(T) isa T
            @test water_surface_tension(T) == parse(T, "0.0728")

            # Deep-water gravity wave: omega = sqrt(g k), c = sqrt(g/k), c_g = c/2
            k = T(2)
            w_deep = linear_dispersion(k, T(Inf), g)
            c_deep = phase_speed(k, T(Inf), g)
            cg_deep = group_speed(k, T(Inf), g)
            @test w_deep isa T
            @test isapprox(w_deep, sqrt(g * k); rtol = 10 * eps(T))
            @test isapprox(c_deep, w_deep / k; rtol = 10 * eps(T))
            @test isapprox(cg_deep, c_deep / T(2); rtol = 10 * eps(T))

            # Shallow-water long-wave limit: c -> sqrt(g d), c_g -> sqrt(g d)
            d = T(1)
            @test isapprox(phase_speed(zero(T), d, g), sqrt(g * d); rtol = 10 * eps(T))
            @test isapprox(group_speed(zero(T), d, g), sqrt(g * d); rtol = 10 * eps(T))
            @test isinf(phase_speed(zero(T), T(Inf), g))
            @test isinf(group_speed(zero(T), T(Inf), g))

            # Check the squared frequency with surface tension.
            sigma = water_surface_tension(T)
            rho = fresh_water_density(T)
            w_cg = linear_dispersion(k, d, g; surface_tension = sigma, density = rho)
            @test w_cg isa T
            @test isapprox(w_cg^2, (g * k + (sigma / rho) * k^3) * tanh(k * d); rtol = 20 * eps(T))
        end

        # Verify analytical group speed against central difference in Float64
        k0 = 1.7
        d0 = 0.85
        g0 = standard_gravity()
        s0 = water_surface_tension()
        r0 = fresh_water_density()
        dk = 1e-6
        cg_num = (
            linear_dispersion(k0 + dk, d0, g0; surface_tension = s0, density = r0) -
            linear_dispersion(k0 - dk, d0, g0; surface_tension = s0, density = r0)
        ) / (2dk)
        @test isapprox(group_speed(k0, d0, g0; surface_tension = s0, density = r0), cg_num; rtol = 1e-9)

        @test_throws ArgumentError linear_dispersion(-1.0, 1.0, 9.81)
        @test_throws ArgumentError linear_dispersion(1.0, 0.0, 9.81)
        @test_throws ArgumentError linear_dispersion(1.0, 1.0, -9.81)
    end

    @testset "Domains and surface descriptions" begin
        d1 = PeriodicBoxDomain(2pi, 65; depth = Inf, gravity = 1.0)
        @test horizontal_dimension(d1) == 1
        @test eltype(d1) === Float64
        @test surface_representation(d1) === GraphSurface()
        @test occursin("PeriodicBoxDomain{1, Float64}", sprint(show, d1))

        d2 = PeriodicBoxDomain((2.0f0, 3.0f0), (32, 48); depth = 1.0f0, gravity = 9.81f0, density = 1000.0f0)
        @test horizontal_dimension(d2) == 2
        @test eltype(d2) === Float32

        tank = BoundedBasinDomain(((0.0, 10.0), (-1.0, 0.5)); depth = 1.0, has_wavemaker = true, has_sponge = true)
        @test horizontal_dimension(tank) == 1
        @test surface_representation(tank) === ParametricSurface()
        @test occursin("BoundedBasinDomain{1, Float64}", sprint(show, tank))
        @test length(tank.bounds) == 2
        basin = BoundedBasinDomain(((0, 8), (0, 4), (-2, 1)); depth = 2)
        @test horizontal_dimension(basin) == horizontal_dimension(typeof(basin)) == 2
        @test length(basin.bounds) == 3
        @test isbitstype(typeof(basin))
        @test_throws ArgumentError SolverCapabilities(horizontal_dimension = 3, domain_type = BoundedBasinDomain)
        @test_throws ArgumentError SolverCapabilities(horizontal_dimension = 1, domain_type = typeof(basin))
        @test_throws ArgumentError BoundedBasinDomain{2, Float64}(tank.bounds, 1.0, 1.0, 1.0, false, false, false)

        c2 = CoastalGridDomain(((120.0, 130.0), (2.0, 10.0)); coordinates = :spherical, nested_levels = 3, datum = :mean_sea_level)
        @test horizontal_dimension(c2) == 2
        @test surface_representation(c2) === GraphSurface()
        @test c2.coordinates === :spherical
        @test occursin("units=degrees", string(c2))
        line = CoastalGridDomain(((120, 130),); coordinates = :spherical)
        @test horizontal_dimension(line) == 1 && line.bounds == ((120, 130),)
        @test c2.nested_levels == 3
        @test occursin("CoastalGridDomain{2, Float64}", sprint(show, c2))

        for T in (Float32, Float64, BigFloat)
            bounds = ((zero(T), one(T)), (-one(T), one(T)))
            @test BoundedBasinDomain(bounds; depth = one(T)).gravity == standard_gravity(T)
            @test CoastalGridDomain(bounds).density isa T
            globe = ((T(-180), T(180)), (T(-90), T(90)))
            @test CoastalGridDomain(globe; coordinates = :spherical).bounds == globe
            for lat in ((prevfloat(T(-90)), zero(T)), (zero(T), nextfloat(T(90))))
                @test_throws ["latitude", "degrees"] CoastalGridDomain((globe[1], lat); coordinates = :spherical)
                @test CoastalGridDomain((globe[1], lat)).bounds[2] == lat
            end
        end
        @test_throws ArgumentError CoastalGridDomain(((0, 1), (0, 90 + 1//10^16)); coordinates = :spherical)
        @test_throws ArgumentError CoastalGridDomain{2, Float64}(
            :spherical, ((0.0, 1.0), (90.0, 91.0)), 1, false, 1.0, 1.0, :still_water)
        bounds = ((0, 1), (-1, 1))
        @test BoundedBasinDomain(bounds; depth = 1, density = big"1000.0").gravity == standard_gravity(BigFloat)
        @test CoastalGridDomain(bounds; density = big"1025.0").gravity == standard_gravity(BigFloat)
        @test_throws ArgumentError PeriodicBoxDomain((), ())
        @test_throws ArgumentError CoastalGridDomain(())
        @test_throws ArgumentError PeriodicBoxDomain((1.0, 2.0, 3.0), (8, 8, 8))
        @test_throws ArgumentError PeriodicBoxDomain((2.0, 3.0), (4,))
        @test_throws ArgumentError PeriodicBoxDomain(true, 16)
        @test_throws ArgumentError PeriodicBoxDomain(1.0, true)
        @test_throws ArgumentError PeriodicBoxDomain(-1.0, 16)
        @test_throws ArgumentError PeriodicBoxDomain(1.0, 1)
        @test_throws ArgumentError BoundedBasinDomain((); depth = 1.0)
        @test_throws ArgumentError BoundedBasinDomain(((0.0, 1.0),); depth = 1.0)
        @test_throws ArgumentError BoundedBasinDomain(((1.0, 0.0), (-1.0, 1.0)); depth = 1.0)
        @test_throws ArgumentError CoastalGridDomain(((0.0, 1.0),); coordinates = :polar)
        @test_throws ArgumentError CoastalGridDomain(((0.0, 1.0),); datum = :unknown)
    end

    @testset "Inputs at the edge of a type" begin
        # A finite depth never becomes deep water, and a small negative number never zero.
        wide = 100000
        for f in (linear_dispersion, phase_speed, group_speed)
            @test_throws ["depth = 100000", "wider type"] f(Float16(0), wide, 1)
            @test_throws ["k = -1//", "⩾ 0"] f(-1//10^12, 1, Float16(1))
            @test_throws ["surface_tension = -1//", "⩾ 0"] f(1, Float16(1), 1; surface_tension = -1//10^12)
            @test_throws ["gravity g = 1//", "wider type"] f(Float16(1), 1, 1//10^12)
            @test isfinite(f(0, wide, Float32(1)))
            @test_throws ["depth = 0", "positive depth"] f(1, 0, 1)
            @test_throws ["depth = NaN", "positive depth"] f(1, NaN, 1)
        end
        # A wave too long for the type is an error, since k = 0 has another speed.
        @test_throws ["k = 1//1000000000", "wider type"] phase_speed(1//10^9, Inf16, 1)
        @test_throws ["surface_tension = 1//", "wider type"] linear_dispersion(10000, Inf16, 1; surface_tension = 1//10^8, density = 1)
        @test phase_speed(Float16(0), Inf, Float16(1)) == Inf
        @test phase_speed(Float16(0), 1//0, 1) === Inf16
        @test linear_dispersion(-0.0, 1, 1) == 0
        @test phase_speed(1, 1, 1; surface_tension = 0) == phase_speed(1, 1, 1)
        @test_throws ["depth = 100000", "wider type"] PeriodicBoxDomain(Float16(5), 16; depth = wide)
        @test PeriodicBoxDomain(Float16(5), 16).depth === Inf16
        @test PeriodicBoxDomain{1, Float32}((5,), (16,), 2, 1, 1000).depth === 2.0f0
        @test_throws ["(lower, upper)", "Float64"] CoastalGridDomain(((1, 1 + 1//10^17),))
        @test_throws "(lower, upper)" CoastalGridDomain(((1 + 1//10^17, 1),))

        # A count outside the range of Int names itself.
        many = UInt128(1) << 70
        @test_throws ["number of points", "from 2 to"] PeriodicBoxDomain(10, many)
        @test_throws ["number of points = 1", "from 2 to"] PeriodicBoxDomain((10, 10), (8, 1))
        @test_throws ["nested_levels", "from 1 to"] CoastalGridDomain(((0, 1),); nested_levels = many)

        # Both forms of the constructor check the dimension, and a union prints.
        flags = ntuple(_ -> false, 12)
        plane = PeriodicBoxDomain{2, Float64}
        @test_throws "horizontal_dimension = 3" SolverCapabilities(3, plane, GraphSurface(), flags...)
        @test_throws "Match" SolverCapabilities(1, plane, GraphSurface(), flags...)
        @test_throws "Match" SolverCapabilities(horizontal_dimension = 1, domain_type = Union{plane, CoastalGridDomain{2}})
        @test_throws ArgumentError SolverCapabilities(horizontal_dimension = 1, domain_type = Union{})
        @test_throws ArgumentError SolverCapabilities(horizontal_dimension = true, domain_type = PeriodicBoxDomain)
        either = SolverCapabilities(horizontal_dimension = 1, domain_type = Union{PeriodicBoxDomain, CoastalGridDomain})
        @test occursin("PeriodicBoxDomain", repr(either)) && occursin("CoastalGridDomain", repr(either))
    end

    @testset "Measurements, flow reversal and overturning" begin
        for T in (Float32, Float64, BigFloat)
            dom = PeriodicBoxDomain(T(2) * T(pi), 16; depth = T(1), gravity = T(9.81))
            prob = DummyPeriodicProblem(dom)
            st = DummyPeriodicState{1, T}(T[0.1, -0.1], T[0.2, -0.2])

            @test domain(prob) === dom
            @test bathymetry(prob) === dom.depth
            @test surface_representation(prob) === GraphSurface()
            @test surface_elevation(prob, st) === st.eta
            @test surface_potential(prob, st) === st.psi
            @test iszero(excess_volume(prob, st))
            @test volume(prob, st) == dom.lengths[1]
            trough = DummyPeriodicState{1, T}(T[-0.5, 0], zeros(T, 2))
            @test excess_volume(prob, trough) == -dom.lengths[1] / 4
            @test volume(prob, trough) == 3 * dom.lengths[1] / 4
            @test energy(prob, st) == kinetic_energy(prob, st) + potential_energy(prob, st)

            psi_before = copy(st.psi)
            reverse_flow!(st, prob)
            @test st.psi == -psi_before
            @test capabilities(prob).time_reversible
            @test occursin("SolverCapabilities", sprint(show, capabilities(prob)))
        end

        # A crest away from the origin of the mirror comes back to its mirrored start.
        start = [0.5, 0.2cis(-0.7), 0.2cis(0.7)]
        mirrored = reverse_flow!(copy(start), OneWay())
        @test mirrored != start && reverse_flow!(copy(mirrored), OneWay()) == start
        there = reverse_flow!(evolve!(copy(start), OneWay(), 1.3), OneWay())
        @test evolve!(there, OneWay(), 1.3) ≈ mirrored rtol = 10eps()

        # A solver may define the form without the problem, and a caller always gives both.
        bare = BareState([0.1, -0.1])
        @test surface_elevation(OneWay(), bare) === bare.η
        for f in (surface_nodes, surface_elevation, surface_potential)
            @test_throws ["WaterWaveBase.$f on Float64", "Define"] f(OneWay(), 1.0)
        end

        # Zero heap allocations on Float64 energy and dispersion hot calls
        dom64 = PeriodicBoxDomain(2pi, 16; depth = 1.0, gravity = 9.81)
        prob64 = DummyPeriodicProblem(dom64)
        st64 = DummyPeriodicState{1, Float64}([0.1, -0.1], [0.2, -0.2])
        @test energy(prob64, st64) > 0.0
        @test bytes(energy, prob64, st64) == 0
        for T in (Float32, Float64), f in (linear_dispersion, phase_speed, group_speed)
            @test bytes(f, T(1.5), T(0.8), T(9.81)) == 0
            @test @inferred(f(T(1.5), 2, 9; surface_tension = 0)) isa T
        end

        # Parametric overturning wave throws OverturningSurfaceError on surface_elevation
        bdom = BoundedBasinDomain(((0.0, 1.0), (-0.5, 0.5)); depth = 0.5)
        bprob = DummyBasinProblem(bdom)
        quiet = DummyOverturningState([0.0, 0.5, 1.0], [0.0, 0.01, 0.0], false)
        plunging = DummyOverturningState([0.0, 0.6, 0.5], [0.0, 0.2, 0.25], true)
        @test horizontal_dimension(bprob) == horizontal_dimension(quiet) == capabilities(bprob).horizontal_dimension == 1
        @test occursin("horizontal_dimension=1", string(capabilities(bprob)))
        @test excess_volume(bprob, quiet) == 0.005
        @test volume(bprob, quiet) == 0.505
        @test surface_elevation(bprob, quiet) == [0.0, 0.01, 0.0]
        @test_throws OverturningSurfaceError surface_elevation(bprob, plunging)
        @test surface_nodes(bprob, plunging) == (plunging.x, plunging.z)

        # The error names the missing solver method.
        @test_throws NotImplementedError normal_velocity(prob64, st64)
        @test_throws ["WaterWaveBase.dirichlet_neumann", "Define"] dirichlet_neumann(prob64, st64)
        @test_throws ["WaterWaveBase.excess_volume", "Define"] excess_volume(nothing, st64)
        @test_throws ["WaterWaveBase.volume", "Define"] volume(nothing, st64)
        err = try
            normal_velocity(prob64, st64)
        catch e
            e
        end
        @test occursin("WaterWaveBase.normal_velocity", sprint(showerror, err))
    end

    @testset "Interchange schemas" begin
        @test MESH_EXPORT_SCHEMA.vertical_axis === :upward
        @test INTERCHANGE_SCHEMA_VERSION == v"1.0.0"
        @test HDF5_SCHEMA.format == "waterwavelab-hdf5"
        @test CF_NETCDF_SCHEMA.conventions == "CF-1.11"
        @test is_supported_mesh_format(:ply)
        @test is_supported_mesh_format(:obj)
        @test !is_supported_mesh_format(:stl)

        @test VTU_SCHEMA.format == "waterwavelab-vtu"
        @test VTU_SCHEMA.version == string(INTERCHANGE_SCHEMA_VERSION)
        @test VTU_SCHEMA.file_extension == ".vtu"
        @test VTU_SCHEMA.vertical_axis === :upward
        @test VTU_SCHEMA.required_arrays == (:points, :connectivity, :offsets, :types)
        @test VTU_SCHEMA.cell_types.vertex == 1
        @test VTU_SCHEMA.cell_types.line == 3
        @test VTU_SCHEMA.cell_types.triangle == 5
        @test VTU_SCHEMA.cell_types.quad == 9
        @test VTU_SCHEMA.cell_types.tetra == 10
        @test VTU_SCHEMA.cell_types.hexahedron == 12
        @test VTU_SCHEMA.cell_types.wedge == 13
        @test VTU_SCHEMA.cell_types.pyramid == 14
        @test VTU_SCHEMA.cell_types.quadratic_edge == 21
        @test VTU_SCHEMA.cell_types.quadratic_triangle == 22
        @test VTU_SCHEMA.cell_types.quadratic_quad == 23
        @test VTU_SCHEMA.cell_types.quadratic_tetra == 24
        @test VTU_SCHEMA.cell_types.quadratic_hexahedron == 25
        @test VTU_SCHEMA.cell_types.lagrange_curve == 68
        @test VTU_SCHEMA.cell_types.lagrange_triangle == 69
        @test VTU_SCHEMA.cell_types.lagrange_quad == 70
        @test VTU_SCHEMA.cell_types.lagrange_tetra == 71
        @test VTU_SCHEMA.cell_types.lagrange_hexahedron == 72
        @test allunique(values(VTU_SCHEMA.cell_types))
        for cell in keys(VTU_SCHEMA.cell_types)
            @test is_supported_vtu_cell(cell)
            @test vtu_cell_code(cell) == getfield(VTU_SCHEMA.cell_types, cell)
        end
        @test !is_supported_vtu_cell(:polygon)
        @test_throws ["VTU cell = :polygon", "triangle"] vtu_cell_code(:polygon)
        @test bytes(is_supported_vtu_cell, :lagrange_quad) == 0
        @test bytes(vtu_cell_code, :lagrange_quad) == 0

        @test MULTIBLOCK_HDF5_SCHEMA.format == "waterwavelab-multiblock-hdf5"
        @test MULTIBLOCK_HDF5_SCHEMA.version == string(INTERCHANGE_SCHEMA_VERSION)
        @test MULTIBLOCK_HDF5_SCHEMA.root_attrs[1:6] == HDF5_SCHEMA.root_attrs
        @test MULTIBLOCK_HDF5_SCHEMA.groups.blocks == "blocks"
        @test MULTIBLOCK_HDF5_SCHEMA.groups.connectivity == "connectivity"
        @test MULTIBLOCK_HDF5_SCHEMA.block_groups == (geometry = "geometry", state = "state")
    end

    include("dispersion.jl")
    include("wavenumber.jl")
    include("regime.jl")
    include("symmetries.jl")
    include("operators.jl")
    include("checkpointing.jl")
    include("precision.jl")
    include("breaking.jl")
    include("readers.jl")
    include("wave.jl")
    include("manual.jl")
end
