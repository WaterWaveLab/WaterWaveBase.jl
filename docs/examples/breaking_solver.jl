# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase
import WaterWaveBase as W
struct GaugeEddy <: AbstractBreakingModel end
struct SurfGauge <: AbstractWaveProblem{1, Float64} end
W.breaking_model(::SurfGauge) = GaugeEddy()
W.breaking_criterion(::GaugeEddy) = KazoleaRicchiutoCriterion()
function W.breaking_onset(m::GaugeEddy, slope, rate, H, g; age = 0)
    q = breaking_onset(breaking_criterion(m), slope, rate, H, g; age)
    ramp = clamp(rate / q.rate_threshold - 1, 0, 1)
    return (; breaking = q.breaking, viscosity = ramp * H * rate)
end
for age in (2.5, 5.0)
    r = breaking_onset(breaking_model(SurfGauge()), 0.2, 0.4, 1, 1; age)
    @assert r.breaking && r.viscosity == (age == 2.5 ? 0.0 : 0.4)
    println(r)
end
