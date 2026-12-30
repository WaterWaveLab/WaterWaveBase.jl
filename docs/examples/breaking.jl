# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
crests = breaking_onset(BarthelemyBannerCriterion(), 0.8, [1.0, 0.9])
@assert crests.breaking == [false, true]
@printf("Crest indices     %.3f  %.3f\n", crests.index...)

rate, H, u_ref, g = 0.4, 1, 0.5, 1
front = breaking_onset(DAlessandroCriterion(), rate, H, u_ref, g; depth = 0.81)
@assert front.breaking && front.equivalent_slope ≈ front.bci / 0.9
@printf("BCI and slope     %.3f  %.3f\n", front.bci, front.equivalent_slope)

rates, age = [0.65, 0.4, 0.4, 0.4], [0, 2.5, 5, 0]
zone = breaking_onset(KazoleaRicchiutoCriterion(), 0.2, rates, H, g; age)
@assert zone.breaking == [true, true, true, false]
@assert zone.rate_threshold[2] == zone.rate[2]
@printf("Rate thresholds   %.3f  %.3f  %.3f  %.3f\n", zone.rate_threshold...)
