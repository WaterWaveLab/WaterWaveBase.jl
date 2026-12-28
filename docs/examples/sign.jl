# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase
ω = linear_dispersion(1, Inf, 1)
t = π/(2ω)
for (label, sign) in (("sent", -1), ("received", 1))
    c = cis(sign*ω*t)/2
    η(x) = 2real(c * cis(x))
    println(label, " at the right gauge: ", η(π/2))
end
