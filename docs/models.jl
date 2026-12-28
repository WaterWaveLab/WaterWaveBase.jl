# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase
println(nameof(AbstractWaveProblem))
println(nameof(linear_dispersion))
foreach(println, keys(wave_regime(1, 1).speed_errors))
