# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf

shoal_coast = CoastalGridDomain(((52, 56), (23, 26));
                                coordinates = :spherical)
shoal_g = shoal_coast.gravity
shoal_rho = shoal_coast.density
shoal_period = 12.0
shoal_omega = 2π / shoal_period
shoal_k_deep = wavenumber(shoal_omega, 200.0, shoal_g)
shoal_c_deep = phase_speed(shoal_k_deep, 200.0, shoal_g)
shoal_cg_deep = group_speed(shoal_k_deep, 200.0, shoal_g)
@assert horizontal_dimension(shoal_coast) == 2
@assert surface_representation(shoal_coast) === GraphSurface()
@assert isapprox(linear_dispersion(shoal_k_deep, 200.0, shoal_g),
                 shoal_omega; rtol = 1e-13)
@assert abs(shoal_cg_deep / shoal_c_deep - 0.5) < 1e-3
@printf("200 m buoy: λ = %.2f m  kd = %.3f  c = %.3f m/s  c_g = %.3f m/s\n",
        2π / shoal_k_deep, 200.0 * shoal_k_deep, shoal_c_deep, shoal_cg_deep)
##
function shoaling_row(depth, ω, g)
    k = wavenumber(ω, depth, g)
    c = phase_speed(k, depth, g)
    cg = group_speed(k, depth, g)
    return (depth = depth, λ = 2π / k, kd = k * depth,
            c = c, cg = cg, ratio = cg / c)
end

shoal_rows = map(d -> shoaling_row(d, shoal_omega, shoal_g),
                 (200.0, 40.0, 15.0, 2.0))
for r in shoal_rows
    @printf("d=%5.1f m  λ=%6.2f m  kd=%.3f  c=%6.3f  c_g=%6.3f  c_g/c=%.4f\n",
            r.depth, r.λ, r.kd, r.c, r.cg, r.ratio)
end
shoal_shallow15 = shoal_period * sqrt(shoal_g * 15.0)
shoal_rel15 = (shoal_shallow15 - shoal_rows[3].λ) / shoal_rows[3].λ
@assert shoal_rows[2].cg > shoal_rows[1].cg
@assert abs(shoal_rel15) > 0.07
@printf("40 m group-speed gain: +%.1f%%   15 m shallow-λ error: +%.1f%%\n",
        100 * (shoal_rows[2].cg / shoal_rows[1].cg - 1), 100 * shoal_rel15)
##
ripple_d = 0.05
ripple_k = 2π / 0.01
ripple_sigma = water_surface_tension()
ripple_rho = fresh_water_density()
ripple_err = try
    linear_dispersion(ripple_k, ripple_d, shoal_g;
                      surface_tension = ripple_sigma)
    ""
catch err
    err isa ArgumentError ? sprint(showerror, err) : rethrow()
end
@assert !isempty(ripple_err)
ripple_omega = linear_dispersion(ripple_k, ripple_d, shoal_g;
                                 surface_tension = ripple_sigma,
                                 density = ripple_rho)
ripple_wrong = linear_dispersion(ripple_k, ripple_d, shoal_g;
                                 surface_tension = ripple_sigma,
                                 density = 1.0)
@assert ripple_wrong / ripple_omega > 25.0
@printf("missing density caught: %s\n", first(split(ripple_err, '\n')))
@printf("1 cm ripple ω: true = %.2f rad/s  with ρ=1: %.2f rad/s (%.1f×)\n",
        ripple_omega, ripple_wrong, ripple_wrong / ripple_omega)
##
scale_L = ripple_d
scale_U = sqrt(shoal_g * scale_L)
scale_bond = ripple_sigma / (ripple_rho * scale_U^2 * scale_L)
scale_box = PeriodicBoxDomain(2π / (ripple_k * scale_L), 64; depth = 1.0)
scale_cg_dim = group_speed(ripple_k, ripple_d, shoal_g;
                           surface_tension = ripple_sigma,
                           density = ripple_rho)
scale_cg_nondim = scale_U * group_speed(ripple_k * scale_L, 1.0, 1.0;
                                        surface_tension = scale_bond,
                                        density = 1.0)
@assert isapprox(scale_cg_nondim, scale_cg_dim; rtol = 1e-13)
@printf("inverse Bond B = %.5f  domain L/d = %.4f  c_g match = %.2e\n",
        scale_bond, only(scale_box.lengths),
        abs(scale_cg_nondim - scale_cg_dim) / scale_cg_dim)
##
shoal_zero_c = phase_speed(0.0, 15.0, shoal_g)
shoal_zero_cg = group_speed(0.0, 15.0, shoal_g)
shoal_inf_c = phase_speed(0.0, Inf, shoal_g)
@assert shoal_zero_c == shoal_zero_cg == sqrt(15.0 * shoal_g)
@assert isinf(shoal_inf_c)
function shoal_roundtrip(::Type{T}, ω, d, g) where {T <: AbstractFloat}
    ωT, dT, gT = T(ω), T(d), T(g)
    kT = wavenumber(ωT, dT, gT)
    return abs(linear_dispersion(kT, dT, gT) - ωT) / ωT
end
shoal_r32 = shoal_roundtrip(Float32, shoal_omega, 15.0, shoal_g)
shoal_r64 = shoal_roundtrip(Float64, shoal_omega, 15.0, shoal_g)
shoal_rbig = shoal_roundtrip(BigFloat, shoal_omega, 15.0, shoal_g)
@assert shoal_r32 < 1e-6 && shoal_r64 < 1e-14 && shoal_rbig < 1e-70
@printf("k=0: finite c=%.3f m/s  deep c=%s\n", shoal_zero_c, shoal_inf_c)
@printf("roundtrip err: Float32=%.1e  Float64=%.1e  BigFloat=%.1e\n",
        shoal_r32, shoal_r64, Float64(shoal_rbig))
