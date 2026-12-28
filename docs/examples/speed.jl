# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
g, ρ, σ = standard_gravity(), fresh_water_density(), water_surface_tension()
for (λ,d) in ((20.0, 2.0), (0.01, Inf), (0.004, 0.0005))
    k = 2π/λ
    f(m) = m(k,d,g; density=ρ, surface_tension=σ)
    ω, c, v = f(linear_dispersion), f(phase_speed), f(group_speed)
    @printf("λ = %g m   ω = %.5g   c = %.5g   group = %.5g   ratio = %.4f\n",
            λ, ω, c, v, v/c)
end
