# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
k, d, g = 2π/20, 2.0, standard_gravity()
ρ, σ = seawater_density(), water_surface_tension()
L, U = d, sqrt(g*d)
dim = group_speed(k,d,g; density=ρ, surface_tension=σ)
scaled = group_speed(k*L,1,1; surface_tension=σ/(ρ*U^2*L), density=1)
@assert U*scaled ≈ dim
@printf("group speed %.7f m/s or %.7f depth speeds\n", dim, scaled)
