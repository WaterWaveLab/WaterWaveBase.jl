# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module DispersionTests

using Test, JLArrays, WaterWaveBase

const functions = (linear_dispersion, phase_speed, group_speed)

@testset "Frequency and speeds on a device" begin
    JLArrays.allowscalar(false)
    for T in (Float32, Float64), f in functions
        k, d, g = T[0, 1, 2], T(2), T(9)
        @test Array(f.(JLArray(k), d, g)) ≈ f.(k, d, g)
    end
end

# Use the original squared frequency and differentiate numerically. With
# h/k = 2⁻³²⁰ the central difference costs about 320 of the 1024 bits,
# and its second-order truncation error is of order 2⁻⁶⁴⁰.
function reference(inputs)
    setprecision(BigFloat, 1024) do
        k, d, g, σ, ρ = BigFloat.(inputs)
        ω(u) = sqrt((g*u + σ*u^3/ρ) * tanh(u*d))
        h = ldexp(k, -320)
        (ω(k), ω(k)/k, (ω(k + h) - ω(k - h)) / (2h))
    end
end

function evaluate(inputs)
    k, d, g, σ, ρ = inputs
    map(f -> f(k, d, g; surface_tension = σ, density = ρ), functions)
end

function cases(T)
    # Include very long and very short waves, and the depths where tanh(kd) rounds to one in each precision.
    wavenumbers = T[T(10)^-15, 1//10000, 1//2, 1, 2, 9, 19, 90, T(10)^9]
    append!(wavenumbers, T(2) .^ (-24:24))
    unique!(wavenumbers)
    [(k, d, standard_gravity(T), σ, fresh_water_density(T))
        for k in wavenumbers for d in (T(3)/4, one(T), T(Inf))
        for σ in (zero(T), water_surface_tension(T))]
end

@testset "Frequency and speeds against a 1024-bit difference" begin
    setprecision(BigFloat, 256) do
        for T in (Float32, Float64, BigFloat)
            for inputs in cases(T)
                actual, expected = evaluate(inputs), reference(inputs)
                @test actual isa NTuple{3, T}
                # Allow eight spacings at one for products, ratios, the root
                # and the two hyperbolic functions. No absolute error floor.
                tolerance = 8eps(T)
                setprecision(BigFloat, 1024) do
                    @test all(abs.(actual .- expected) .<= tolerance .* expected)
                end
            end
        end
    end
end

@testset "Representable values with extreme scales" begin
    for inputs in ((1e-200, 1e-200, 1e-200, 0., 1.),
                   (1e160, Inf, 1., 1., 1.),
                   (1e200, Inf, 1., 1e-300, 1e100),
                   (1f25, Inf32, 1f0, 1f-30, 1f20))
        # Round the independent difference once to include subnormal and zero answers.
        T = eltype(inputs)
        @test all(isapprox.(evaluate(inputs), T.(reference(inputs)); rtol = 8eps(T)))
    end
    @test phase_speed(0., 1e300, 1e300) ≈ 1e300 rtol = 8eps()
    # Extreme BigFloat exponents must not overflow internal exponent arithmetic (32-bit Clong on Windows, 64-bit on Unix).
    k_big = ldexp(BigFloat(1), Clong(fld(3 * exponent(floatmax(BigFloat)), 4)))
    c_big = phase_speed(k_big, BigFloat(Inf), BigFloat(1))
    cg_big = group_speed(k_big, BigFloat(Inf), BigFloat(1))
    @test isfinite(c_big) && c_big > 0
    @test isfinite(cg_big) && isapprox(cg_big, c_big / 2; rtol = 8 * eps(BigFloat))
end

# The group speeds below come from the 1024-bit difference with g = d = 1.
# Near these depths subtracting tanh(kd)² from one loses the depth correction.
@testset "Group speed as the water becomes deep" begin
    @test group_speed(9f0, 1f0, 1f0) ≈ 0.1666667555082138f0 rtol = 2eps(Float32)
    @test group_speed(19, 1, 1) ≈ 0.114707866935281153 rtol = 2eps(Float64)
    setprecision(BigFloat, 256) do
        expected = parse(BigFloat, "0.0527046276694729888666482257405453088953259189887536137809584142132099073106666742378")
        @test group_speed(BigFloat(90), 1, 1) ≈ expected rtol = 2eps(BigFloat)
    end
end

@testset "The same inputs are required even at zero wavenumber" begin
    for f in functions
        for k in (-1.0, Inf, -Inf, NaN)
            @test_throws ArgumentError f(k, 1, 1)
        end
        for k in (0, 1), bad in (-1.0, 0.0, Inf, -Inf, NaN)
            bad == Inf || @test_throws ArgumentError f(k, bad, 1)
            @test_throws ArgumentError f(k, 1, bad)
            @test_throws ArgumentError f(k, 1, 1; density = bad)
            iszero(bad) || @test_throws ArgumentError f(k, Inf, 1; surface_tension = bad, density = 1)
        end
        @test f(1f0, 2, 1f0) isa Float32
        @test f(1f0, 2, 1f0; density = big"1000.0") isa BigFloat
        @test_throws ArgumentError f(true, 1, 1)
        @test_throws ArgumentError f(1, true, 1)
        @test_throws ArgumentError f(1, 1, true)
        @test_throws ArgumentError f(1, 1, 1; surface_tension = true, density = 1)
        @test_throws ArgumentError f(1, 1, 1; surface_tension = 1, density = true)
        @test_throws ["surface_tension = 0.0728", "density"] f(1, 1, 1; surface_tension = 0.0728)
    end
end

function allocations(T, k)
    inputs = (k, one(T), standard_gravity(T), water_surface_tension(T), fresh_water_density(T))
    # Subtract the fixed cost of measuring a loop on Julia 1.10.
    repeated(m) = (for i in 1:m; evaluate(inputs); end)
    n = 10
    repeated(n)
    return (@allocated repeated(2n)) - (@allocated repeated(n))
end

@testset "No heap storage for frequency or speeds" begin
    for T in (Float32, Float64), k in (zero(T), T(3)/2)
        @test allocations(T, k) == 0
    end
end

end
