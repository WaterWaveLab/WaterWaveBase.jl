# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module ManualTests
using Test, WaterWaveBase
include("../docs/measure.jl")

@testset "Breaking tutorial, fixed gauges and event times" begin
    b = BreakingTutorial
    s = b.shore
    # Differentiate the prescribed pulse at a fixed point, even though
    # the station at which we read the derivative changes between samples.
    pulse(x, t) = (0.32 + 0.1t) * exp(-0.5 * ((x - (3 + 4t - t^2/4)) / (1.1 - 0.18t))^2)
    for i in (1, 32, 53, 68, 76, 81)
        x, t, h = s.X[i] + s.w[i], s.t[i], 1e-6
        @test s.H[i] ≈ 2.3 - x/10 + pulse(x, t)
        @test s.rate[i] ≈ (pulse(x, t+h) - pulse(x, t-h))/(2h) rtol=1e-8
        @test s.slope[i] ≈ (pulse(x-h, t) - pulse(x+h, t))/(2h) rtol=1e-8
    end
    @test b.lead == 0.2
    @test b.ending.loss == [0.01, 0, 0]
    @test (s.t[b.start], s.t[b.joined]) == (1.55, 2.6)
    @test all(iszero, b.age_s[1:b.start])
    @test all(b.tracked.rate_triggered[b.joined:end])
    @test (count(b.line.breaking), count(b.following.breaking), count(b.opposing.breaking)) == (14, 6, 0)
end

@testset "The two velocities, flux and pressure jump at one point" begin
    slope, second, V, W = 3//4, -125//64, 1, 2
    J = 5//4
    @test J^2 == 1+slope^2
    trace, flux = V+W*slope, W-V*slope
    @test (trace, flux/J) == (5//2, 1)
    @test (flux+slope*trace)/J^2 == W
    @test trace-W*slope == V
    @test -second/J^3 == 1
end

@testset "The numbers in the book" begin
    @test Float64(standard_gravity(Float16)) == 1255//128
    for (i,j) in ((400,300), (600,-100), (800,400))
        k, σ = exp2(Float64(i)), exp2(Float64(j))
        @test isinf(σ*k*k)
        @test speeds(k,Inf,σ) == Float64.(reference(k, Inf, σ))
    end
    @test wave_regime(1e-200,1; amplitude=1e-300).ursell ≈ 1e100
    @test wave_regime(1e200,1).speed_errors.improved_serre ≈ sqrt(1e200/6)
    for e in (1/40,1/10)
        r = check_regime(x -> e, [0,1], [1,1], 1; regime_check=:off)
        @test r.stop_share == 0
        @test r.warn_share == (e > 1/40)
    end
    @test_logs check_regime(x -> 1, [0,1,2], [1,0,0], 1)
    @test_logs (:warn, r"kd = 3.0.*improved_serre"s) check_regime(x -> 0.2, [3,1], [1,1], 1; regime_check=:warn)
    @test_logs (:warn, r"any depth") check_regime(:serre, [0.1,2,8], ones(3), 1; regime_check=:warn)
    @test_logs (:warn, r"hydrostatic.*korteweg_de_vries.*serre.*improved_serre") check_regime(x -> 0.2, [0.1], [1], 1; regime_check=:warn)
    @test CF_NETCDF_SCHEMA.variables.elevation == "sea_surface_height_above_datum"
    @test HDF5_SCHEMA.root_attrs == (:schema_format, :schema_version, :library, :domain_type, :surface_representation, :scalar_type)
    @test MESH_EXPORT_SCHEMA.required_attributes == (:position,:normal)
end

@testset "Half-height and refinement" begin
    setprecision(256) do
        s = asinh(BigFloat(1))
        for j in (1,5,7)
            a = BigFloat(j)/10
            # Constant slope in s at β = 0. Allow rounding in the panel sum.
            @test improved_place(a,s; β=zero(a)) ≈ 2s*sqrt((1+a)/(3a)) rtol=500eps(a)
            x(n) = improved_place(a,s; β=BigFloat(2)/15, steps=n)
            @test 15 < (x(400)-x(800))/(x(800)-x(1600)) < 17
        end
    end
    # A separate even Fourier sum at 256 bits fixes the digits printed at half depth.
    w = solitary(0.5)
    @test w.c ≈ 1.21577945081736 atol=1e-11
    @test w.shear ≈ 1.48400319672967 atol=1e-10
    @test w.place(0.25) ≈ 1.51543019222150 atol=1e-10
    @test w.residual < 1e-10
end

@testset "The two tails of a wind sea" begin
    setprecision(256) do
        for model in models, e in (1//40, 1//10)
            x, y = BigFloat(limit(model, e)), BigFloat(peak(model, e))
            below = exp(-5*(y*tanh(y)/(x*tanh(x)))^2/4)
            # The depths and the frequency ratio have each been rounded to Float64.
            @test below ≈ (model == :deep ? 1//10 : 9//10) atol=16eps(Float64)
            @test abs(wave_regime(x,1).speed_errors[model]) ≈ e atol=16eps(Float64)
        end
    end
end

@testset "Energy drift with one harmonic" begin
    # Coefficients in ascending powers of exp(ix), centred on the mean.
    function product(a, b)
        p = zeros(eltype(a), length(a)+length(b)-1)
        for i in eachindex(a), j in eachindex(b)
            p[i+j-1] += a[i]*b[j]
        end
        return p
    end
    function project(args...)
        p = reduce(product, args)
        m = (length(p)+1) ÷ 2
        return p[m-1:m+1]
    end
    D(f) = [-im,0,im] .* f
    H = Complex{Rational{Int}}[1//4,1,1//4]
    for sign in (-1,1)
        u = sign .* [(3+im)//6,0,(3-im)//6]
        G = project(H,u) - D(project(H,H,H,D(u))) .// 3
        Ht = -D(project(H,u))
        B = H - [0,1,0] - (project(u,u) + project(H,H,D(u),D(u))) .// 2
        Gt = -D(project(u,G) + project(H,H) .// 2 - 2project(H,H,H,D(u),D(u)) .// 3)
        @test (project(u,Gt) + project(B,Ht))[2] == -sign*49//648
    end
end
end
