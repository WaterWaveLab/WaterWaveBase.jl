# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Run with julia --project=. docs/inverse.jl
using WaterWaveBase

# Newton's method on the unscaled equation, starting with the computed
# value. Check the residual independently. Since F(k)/k never decreases, a
# relative residual below δ bounds the relative error in k by δ.
function inverse_error(k, inputs)
    spacing = eps(k)
    setprecision(BigFloat, 1024) do
        ω, d, g, σ, ρ = BigFloat.(inputs)
        u = BigFloat(k)
        for _ in 1:14
            t = tanh(u*d)
            q = σ*u^2/ρ
            r = u*(g+q)*t - ω^2
            if abs(r) <= ldexp(ω^2, -950)
                return Float64(abs(k-u) / spacing)
            end
            dt = isinf(d) ? zero(u) : d*(1-t^2)
            u -= r / ((g+3q)*t + u*(g+q)*dt)
        end
        error("Check the reference for $inputs.")
    end
end

function inverse_survey(T, lo, hi)
    peak, count = 0.0, 0
    for n in 8lo:8hi, d in (one(T), T(Inf)), σ in (zero(T), T(1)/16, T(16))
        ω = exp2(T(n)/8)
        inputs = (ω, d, one(T), σ, one(T))
        k = wavenumber(ω, d, one(T); surface_tension = σ, density = one(T))
        peak = max(peak, inverse_error(k, inputs))
        count += 1
    end
    return count, peak
end

const inverse_ranges = ((Float16, -12, 7), (Float32, -74, 63), (Float64, -537, 511), (BigFloat, -24, 24))

if abspath(PROGRAM_FILE) == @__FILE__
    setprecision(BigFloat, 256) do
        for (T, lo, hi) in inverse_ranges
            n, peak = inverse_survey(T, lo, hi)
            println(T, "  ", n, " cases, peak error in spacings: ", peak)
        end
    end
end
