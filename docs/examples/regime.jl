# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
let
    waves = (("tsunami", 200e3, 4000, 1.0), ("swell", 100, 10, 1.0),
             ("wind wave", 20, 50, 0.5))
    for (name, λ, d, a) in waves
        reg = wave_regime(2π/λ, d; amplitude = a)
        @printf("%-9s  %-12s  kd = %-5.3g", name, reg.regime, reg.kd)
        @printf("  Ur = %.2g\n", reg.ursell)
        good = [model for (model, e) in pairs(reg.speed_errors) if abs(e) < 0.01]
        println("  within 1 per cent: ", join(good, ", "))
    end
end
