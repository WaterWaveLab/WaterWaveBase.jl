# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
rate, H, u_ref, g, d = 2.1, 1.5, 0.9, 9.81, 1.25
q = breaking_onset(DAlessandroCriterion(), rate, H, u_ref, g; depth = d)
@assert q.breaking && q.bci ≈ (sqrt(g * H) - u_ref) / 1.47
@printf("BCI %.3f m/s, margin %.3f m/s\n", q.bci, q.margin)
