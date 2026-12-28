# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase
k = [1, 4]                            # wavenumbers in rad/m
variance = [0.010, 0.009] .^ 2 ./ 2   # from the amplitudes in metres
at_peak = wave_regime(1, 1).speed_errors.serre
println("At the peak $(round(100at_peak; digits = 1)) per cent.")
try
    check_regime(:serre, k, variance, 1)
catch refusal
    println(refusal.message)
end
