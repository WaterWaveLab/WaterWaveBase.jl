# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module RegimeTests

using Test, WaterWaveBase

# The squared speeds of the five models over gd, written as in their textbooks, with 1024 bits.
function reference(x)
    exact = sqrt(tanh(x) / x)
    models = (one(x), 1 - x^2/6, 1 / sqrt(1 + x^2/3), sqrt((1 + x^2/15) / (1 + 2x^2/5)), 1 / sqrt(x))
    return models ./ exact .- 1
end

@testset "Speed errors of five models against 1024 bits" begin
    # Beyond kd = 64 the error of Korteweg and de Vries leaves the range of Float16.
    for T in (Float16, Float32, Float64, BigFloat), n in -40:(T == Float16 ? 24 : 40)
        x = exp2(T(n) / 4)
        actual, tolerance = Tuple(wave_regime(x, 1).speed_errors), 6eps(promote_type(T, Float64))
        @test actual isa NTuple{5, T}
        setprecision(BigFloat, 1024) do
            expected = reference(BigFloat(x))
            # An error close to zero is a difference of two speeds, so compare on the scale of the speeds. The last
            # step rounds it to the type T, which keeps the digits of a small error.
            last_step = max.(eps(T) .* abs.(expected), nextfloat(zero(T)))
            @test all(abs.(actual .- expected) .<= tolerance .* (1 .+ abs.(expected)) .+ last_step)
        end
    end
end

@testset "The errors agree with the speeds of the library" begin
    g = standard_gravity()
    for (k, d) in ((0.02, 4000.0), (0.6, 2.0), (3.0, 1.5))
        c, e = phase_speed(k, d, g), wave_regime(k, d).speed_errors
        @test e.hydrostatic ≈ sqrt(g*d)/c - 1 rtol = 1e-12
        @test e.deep ≈ phase_speed(k, Inf, g)/c - 1 atol = 1e-15
    end
end

# The book proves that each error keeps its sign and grows with kd, and that the last one decays.
@testset "The errors keep their signs and their order" begin
    all_errors = [Tuple(wave_regime(x, big(1)).speed_errors) for x in big(1)/20:big(1)/20:12]
    column(j) = getindex.(all_errors, j)
    for (j, sign) in ((1, 1), (2, -1), (3, -1), (4, 1))
        @test sign * column(j)[1] > 0 && all(>(0), sign .* diff(column(j)))
    end
    @test all(>(0), column(5)) && all(<(0), diff(column(5)))
end

@testset "Shallow, intermediate and deep" begin
    for T in (Float32, Float64, BigFloat)
        regime(x) = wave_regime(x, one(T)).regime
        low, high = T(π)/10, T(π)
        # In Float32 the numbers π/10 and π are rounded up, to values just beyond the two limits.
        @test (regime(prevfloat(low)), regime(nextfloat(low))) == (:shallow, :intermediate)
        @test (regime(prevfloat(high)), regime(nextfloat(high))) == (:intermediate, :deep)
    end
    for T in (Float64, BigFloat)
        @test wave_regime(T(π)/10, 1).regime == :shallow && wave_regime(T(π), 1).regime == :deep
    end
    @test wave_regime(2π/30, 1.5).regime == :shallow && wave_regime(2π/30, 15).regime == :deep
    @test wave_regime(2π/30, 15).depth_ratio ≈ 1/2
end

@testset "Limits of still water and of deep water" begin
    for T in (Float32, Float64, BigFloat)
        long, deep = wave_regime(zero(T), one(T); amplitude = one(T)/8), wave_regime(one(T), T(Inf); amplitude = one(T)/8)
        @test Tuple(long.speed_errors) == (0, 0, 0, 0, Inf) && Tuple(deep.speed_errors) == (Inf, -Inf, -1, Inf, 0)
        @test (long.regime, long.kd, long.tanh_kd) == (:shallow, 0, 0) && long.ursell == Inf
        @test (deep.regime, deep.kd, deep.tanh_kd) == (:deep, Inf, 1)
        @test (deep.steepness, deep.nonlinearity, deep.ursell) == (one(T)/8, 0, 0)
        @test wave_regime(zero(T), T(Inf)).regime == :deep
        @test wave_regime(zero(T), one(T); amplitude = 0).ursell == 0
        # The square of kd leaves the range of the type, the errors do not.
        huge = wave_regime(floatmax(T)/4, one(T)).speed_errors
        @test huge.serre == -1 && isfinite(huge.hydrostatic) && isfinite(huge.improved_serre)
    end
end

@testset "Steepness, relative height and the number of Ursell" begin
    wave = wave_regime(0.5, 2.0; amplitude = 0.25)
    @test (wave.steepness, wave.nonlinearity, wave.ursell) == (0.125, 0.125, 0.125)
    calm = wave_regime(0.5, 2.0)
    @test isnothing(calm.steepness) && isnothing(calm.nonlinearity) && isnothing(calm.ursell)
    @test calm.speed_errors == wave.speed_errors
    @test (@inferred wave_regime(0.5, 2.0)) == calm
    @test (@inferred wave_regime(0.5, 2; amplitude = 0.25)) == wave
    @test wave_regime(0.5f0, 2; amplitude = 1).ursell isa Float32
    # A short number type keeps the digits, and the type of the amplitude does not move the limits.
    @test wave_regime(Float16(1e-4), 1000; amplitude = Float16(1e-5)).ursell ≈ 1e-6 rtol = 0.05
    @test wave_regime(Float16(100), 1000).speed_errors.hydrostatic ≈ 315.2 rtol = 1e-3
    @test wave_regime(Float32(π)/10, 1).regime == wave_regime(Float32(π)/10, 1; amplitude = 0.0).regime
    @test wave_regime(-0.0, 1).speed_errors.deep == Inf
    # Extreme finite scales must not falsely underflow or overflow ursell or speed_errors.
    @test wave_regime(2.0^-1000, 2.0^400; amplitude = 2.0^-800).ursell == 1.0
    @test wave_regime(0.0, 1e308; amplitude = 1e-308).ursell == Inf
    @test wave_regime(2.0^-600, 2.0^-600).speed_errors.deep ≈ 2.0^600
    @test wave_regime(2.0^600, 2.0^600).speed_errors.hydrostatic ≈ 2.0^600
end

@testset "A whole sea" begin
    k, variance = [1, 4], [16, 9]
    @test check_regime(:serre, [0.1, 0.5], variance, 1) == (; regime_check = :strict, warn_share = 0.0, stop_share = 0.0)
    @test check_regime(:serre, k, variance, 1; regime_check = :off) ==
          (; regime_check = :off, warn_share = 0.36, stop_share = 0.36)
    @test_throws ["RegimeValidityError", "The model serre moves 36.0 per cent", "more than 10 per cent", "kd = 4.0",
                  "-20.5 per cent", "Better for this sea: improved_serre.", "regime_check = :warn"] check_regime(:serre, k, variance, 1)
    @test_logs (:warn, r"more than 10 per cent") check_regime(:serre, k, variance, 1; regime_check = :warn)
    # The second wave is 5.7 per cent too slow. Such a sea runs with a warning, unless the caller wants silence.
    slow = @test_logs (:warn, r"more than 2.5 per cent.*kd = 2.0.*-5.71 per cent"s) check_regime(:serre, [1, 2], variance, 1)
    @test (slow.warn_share, slow.stop_share) == (0.36, 0)
    @test_logs check_regime(:serre, [1, 2], variance, 1; regime_check = :off)
    @test_throws "Better for this sea: deep." check_regime(:serre, k, variance, Inf)
    @test_throws "Take equations for water of any depth." check_regime(:hydrostatic, [0.1, 9], [1, 1], 1)
end

# The book states these peaks for the spectrum of Pierson and Moskowitz.
@testset "A wind sea at its limit" begin
    k = 0.002:0.002:200
    ω, speed = linear_dispersion.(k, 1, 1), group_speed.(k, 1, 1)
    function shares(model, x)
        peak = linear_dispersion(x, 1, 1)
        return check_regime(model, k, @.(ω^-5 * exp(-5/4 * (peak/ω)^4) * speed), 1; regime_check = :off)
    end
    for (model, calm, limit) in ((:hydrostatic, 0.20737, 0.40781), (:korteweg_de_vries, 0.42704, 0.58219),
                                 (:serre, 0.65959, 0.98360), (:improved_serre, 1.09729, 1.57475),
                                 (:deep, 2.42830, 1.46799))
        @test shares(model, calm).warn_share ≈ 0.1 atol = 1e-3
        @test shares(model, limit).stop_share ≈ 0.1 atol = 1e-3
    end
end

@testset "What counts in a sea" begin
    k = [0 1; 4 9]
    # A tenth of the variance may be wrong. The mean level, the scale and the order do not matter.
    @test check_regime(:serre, k, [500 18; 2 0], 1).stop_share == 1/10
    @test_throws RegimeValidityError check_regime(:serre, k, [500 17.99; 2 0], 1)
    k10 = [4.0; fill(0.1, 9)]
    for scale in (0.1, 0.3, 1.0, 1e-300, 1e300)
        @test check_regime(:serre, k10, fill(scale, 10), 1).stop_share ≈ 0.1
    end
    # Exact tie and permutation invariance right on the 1/10 boundary.
    k_perm = [4.0, 0.1, 0.1, 0.1]
    v_perm1 = [1.0, 9.0, 2.0^-53, 2.0^-53]
    v_perm2 = [1.0, 2.0^-53, 2.0^-53, 9.0]
    @test check_regime(:serre, k_perm, v_perm1, 1).stop_share <= 0.1
    @test check_regime(:serre, k_perm, v_perm2, 1).stop_share <= 0.1
    for T in (Float32, Float64, BigFloat), scale in (T(2)^-80, T(2)^80)
        @test (@inferred check_regime(:serre, T.(k), scale .* T[500 18; 2 0], one(T))).stop_share ≈ 1//10
    end
    # Weights whose sum leaves the range of the type hide no wave.
    huge = floatmax(Float64)
    @test_throws RegimeValidityError check_regime(:serre, [1.0, 4.0], [huge, huge], 1)
    @test (@inferred check_regime(:serre, [1.0, 4.0], [huge, huge], 1; regime_check = :off)).stop_share == 1/2
    @test check_regime(:serre, [3.0, 4.0, 0.0], fill(huge, 3), 1; regime_check = :off).stop_share == 1
    # A fine grid holds short waves with rounding errors in them. Only the waves that carry the sea count.
    fine = 0.01:0.01:100
    ripple = [exp(-abs2((q - 0.5)/0.1)) + 1e-32 for q in fine]
    @test check_regime(:serre, fine, ripple, 1).warn_share < 1e-28
    @test check_regime(:serre, fine, zero(ripple), 1) == (; regime_check = :strict, warn_share = 0.0, stop_share = 0.0)
    # Other models bring their own error. It is asked for the waves of the sea alone.
    late(x) = x/20
    @test check_regime(late, [1, 4], [16, 9], 1; regime_check = :off) == (; regime_check = :off, warn_share = 1.0, stop_share = 0.36)
    @test_throws "This model moves 36.0 per cent" check_regime(late, [1, 4], [16, 9], 1)
    @test check_regime(x -> x > 0 ? 0 : error("still water"), [0, 1], [1, 1], 1).warn_share == 0
end

@testset "A wrong wave is named" begin
    @test_throws ["model = :sere", "improved_serre"] check_regime(:sere, [1], [1], 1)
    @test_throws ArgumentError check_regime(42, [1], [1], 1)
    @test_throws ["regime_check = :no", ":strict, :warn or :off"] check_regime(:serre, [1], [1], 1; regime_check = :no)
    @test_throws DimensionMismatch check_regime(:serre, [1, 2], [1], 1)
    @test_throws ["variance = NaN", "⩾ 0"] check_regime(:serre, [1, 2], [1, NaN], 1)
    @test_throws ["wavenumber magnitude k = -1", "⩾ 0"] check_regime(:serre, [-1, 2], [1, 1], 1)
    @test_throws "Inf for deep water" check_regime(:serre, [1], [1], 0)
    @test_throws ["error NaN", "kd = 2.0"] check_regime(x -> NaN, [1], [1], 2; regime_check = :off)
    @test_throws ["wavenumber magnitude k = -1", "⩾ 0"] wave_regime(-1, 1)
    @test_throws ["depth = 0", "Inf for deep water"] wave_regime(1, 0)
    @test_throws ["amplitude = -0.1", "⩾ 0"] wave_regime(1, 1; amplitude = -0.1)
    @test_throws ArgumentError wave_regime(NaN, 1)
    @test_throws ArgumentError wave_regime(1, NaN)
    message = "Got kd = 4.0. These equations hold up to kd = 3."
    @test_throws ["RegimeValidityError: ", message] throw(RegimeValidityError(message))
end

end
