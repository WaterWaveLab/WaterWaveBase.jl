# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module WavenumberTests

using Test, WaterWaveBase
include("../docs/inverse.jl")

@testset "From a period to a wavelength" begin
    k = wavenumber(2π/12, 15, standard_gravity())
    @test 2π/k ≈ 135.3255647253044
    @test linear_dispersion(k, 15, standard_gravity()) ≈ 2π/12
    @test wave_regime(k, 15).regime == :intermediate
    @test wavenumber(4, Inf, 4; surface_tension = 2, density = 2) == 2
    @test wavenumber(2, 1//0, 1) == 4
    @test wavenumber(1f0, 1, 1; density = big"1000.0") isa BigFloat
    @test standard_gravity(Float16) == Float16(9.80665)
    for T in (Float16, Float32, Float64, BigFloat)
        @test @inferred(wavenumber(one(T), 1, 1)) isa T
        @test isequal(wavenumber(-zero(T), T(Inf), one(T)), zero(T))
        for ω in T[1/128, 1/2, 1, 2, 10, 64], d in T[1/16, 1, 10, Inf], σ in T[0, 1/16, 16]
            g, ρ = standard_gravity(T), fresh_water_density(T)
            k = @inferred wavenumber(ω, d, g; surface_tension = σ, density = ρ)
            @test k isa T
            # Allow four spacings for products, tanh and the last bisection.
            @test inverse_error(k, (ω, d, g, σ, ρ)) < 4
        end
    end
end

@testset "The scale of k is independent of the scale of ω²" begin
    for T in (Float16, Float32, Float64, BigFloat)
        low, high = nextfloat(zero(T)), floatmax(T)
        for q in (low, high)
            @test wavenumber(q, T(Inf), q) == q
            @test_throws ["ω =", "units"] wavenumber(q, T(Inf), one(T))
        end
        @test wavenumber(low, one(T), one(T)) == low
        @test wavenumber(low, low, low) == one(T)
        @test wavenumber(high, high, high; surface_tension = high, density = low) ≈ cbrt(high*low) rtol = 3eps(T)
        @test wavenumber(one(T), high, low; surface_tension = high, density = high) ≈ one(T)
        @test wavenumber(one(T), low, high; surface_tension = low, density = high) ≈ inv(sqrt(high*low)) rtol = 3eps(T)
    end
end

@testset "Check all parameters even at zero frequency" begin
    for bad in (-1, Inf, -Inf, NaN)
        @test_throws ["ω =", "finite"] wavenumber(bad, 1, 1)
        @test_throws ["surface_tension =", "finite"] wavenumber(0, 1, 1; surface_tension = bad, density = 1)
    end
    for bad in (0, -1, Inf, -Inf, NaN)
        bad == Inf || @test_throws ["depth =", "positive"] wavenumber(0, bad, 1)
        @test_throws ["gravity g =", "finite"] wavenumber(0, 1, bad)
        @test_throws ["density =", "finite"] wavenumber(0, 1, 1; density = bad)
    end
    @test_throws ["ω =", "wider"] wavenumber(1//10^9, Inf16, 1)
end

function allocations(ω)
    f(x) = wavenumber(x, one(x), one(x); surface_tension = x, density = one(x))
    f(ω)
    return @allocated f(ω)
end

@testset "No heap storage for the inverse" begin
    for T in (Float16, Float32, Float64), ω in T[0, 1, 70]
        @test allocations(ω) == 0
    end
end

end
