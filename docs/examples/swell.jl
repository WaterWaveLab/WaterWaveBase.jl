# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
period, d = 12, 15
k = wavenumber(2π/period, d, standard_gravity())
w = wave_regime(k, d)
@printf("λ = %.2f m   kd = %.3f   %s\n", 2π/k, w.kd, w.regime)
@printf("KdV speed error = %.2f%%\n", 100w.speed_errors.korteweg_de_vries)
