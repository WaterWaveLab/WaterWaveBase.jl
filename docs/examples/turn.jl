# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
function minimum_speed(d)
    g, ρ = standard_gravity(), fresh_water_density()
    σ = water_surface_tension()
    f(m,k) = m(k,d,g; density=ρ, surface_tension=σ)
    d <= sqrt(3σ/(ρ*g)) && return (0.0, f(phase_speed,0.0))
    lo, hi = 0.0, sqrt(ρ*g/σ)
    isinf(d) && return (hi, f(phase_speed,hi))
    for _ in 1:60
        k = (lo+hi)/2
        if f(group_speed,k) < f(phase_speed,k)
            lo = k
        else
            hi = k
        end
    end
    hi, f(phase_speed,hi)
end
let
    for d in (0.002, 0.006, Inf)
        k_min, c_min = minimum_speed(d)
        @printf("depth %g m   k = %.5g rad/m   minimum %.6f m/s\n", d, k_min, c_min)
    end
end
