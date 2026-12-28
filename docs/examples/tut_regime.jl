# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf

sea_g = standard_gravity()
sea_depth = 10.0
sea_Tp = 7.0
sea_Hs = 1.6
sea_wp = 2π / sea_Tp
sea_kp = wavenumber(sea_wp, sea_depth, sea_g)
sea_peak = wave_regime(sea_kp, sea_depth; amplitude = sea_Hs / 2)
@assert abs(sea_peak.speed_errors.serre) < 0.01
@assert abs(sea_peak.speed_errors.improved_serre) < 1e-3
@printf("peak: kd=%.4f  Ur=%.4f  Serre=%+.2f%%  Improved=%+.3f%%\n",
        sea_peak.kd, sea_peak.ursell,
        100 * sea_peak.speed_errors.serre,
        100 * sea_peak.speed_errors.improved_serre)
##
function pm_sea_spectrum(Tp, depth, g; n = 80)
    ωp = 2π / Tp
    ωs = range(0.5 * ωp, 4.0 * ωp; length = n)
    ks = [wavenumber(ω, depth, g) for ω in ωs]
    raw = [ω^(-5) * exp(-1.25 * (ωp / ω)^4) for ω in ωs]
    vars = raw ./ sum(raw)
    return ks, vars
end

sea_ks, sea_vars = pm_sea_spectrum(sea_Tp, sea_depth, sea_g)
sea_serre_msg = try
    check_regime(:serre, sea_ks, sea_vars, sea_depth)
    ""
catch err
    err isa RegimeValidityError ? sprint(showerror, err) : rethrow()
end
@assert occursin("improved_serre", sea_serre_msg)
println(sea_serre_msg)
##
sea_models = (:hydrostatic, :korteweg_de_vries, :serre,
              :improved_serre, :deep)
for m in sea_models
    r = check_regime(m, sea_ks, sea_vars, sea_depth; regime_check = :off)
    verdict = r.stop_share > 0.10 ? "refuse" :
              (r.warn_share > 0.10 ? "warn" : "accept")
    @printf("%-18s  warn = %5.1f%%  stop = %5.1f%%  strict: %s\n",
            string(m), 100 * r.warn_share, 100 * r.stop_share, verdict)
end
sea_imp_ok = check_regime(:improved_serre, sea_ks, sea_vars, sea_depth)
@assert sea_imp_ok.stop_share <= 0.10
@printf("strict :improved_serre passed with stop_share = %.1f%%\n",
        100 * sea_imp_ok.stop_share)
##
bbm_speed_error(x) =
    iszero(x) ? 0.0 : sqrt(x / tanh(x)) / (1 + x^2 / 6) - 1
@assert isapprox(bbm_speed_error(0.1), -0.1^4 / 40; rtol = 0.02)
sea_bbm = check_regime(bbm_speed_error, sea_ks, sea_vars, sea_depth;
                       regime_check = :off)
sea_kdv = check_regime(:korteweg_de_vries, sea_ks, sea_vars, sea_depth;
                       regime_check = :off)
@assert sea_bbm.stop_share < sea_kdv.stop_share
@assert sea_bbm.stop_share > 0.10
sea_miche = 0.141063 * (2π / sea_kp) * tanh(sea_kp * sea_depth)
@assert sea_Hs < sea_miche
sea_tank = BoundedBasinDomain(((0.0, 40.0), (-2.0, 1.0));
                              depth = 2.0, has_wavemaker = true)
sea_overturn = try
    throw(OverturningSurfaceError(
        "Crest folded past vertical; switch to surface_nodes."))
catch err
    err isa OverturningSurfaceError ? sprint(showerror, err) : rethrow()
end
@assert surface_representation(sea_tank) === ParametricSurface()
@assert occursin("surface_nodes", sea_overturn)
@printf("custom BBM stop = %.1f%% (KdV %.1f%%)  Miche H_max = %.2f m\n",
        100 * sea_bbm.stop_share, 100 * sea_kdv.stop_share, sea_miche)
@printf("tank surface: %s   guard: %s\n",
        surface_representation(sea_tank), sea_overturn)
##
sea_ks_mean = vcat(0.0, sea_ks)
sea_vars_mean = vcat(100.0, sea_vars)
sea_with_mean = check_regime(:improved_serre, sea_ks_mean, sea_vars_mean,
                             sea_depth; regime_check = :off)
@assert sea_with_mean.warn_share == sea_imp_ok.warn_share
@assert sea_with_mean.stop_share == sea_imp_ok.stop_share
sea_bimodal_ks = [wavenumber(2π / 7.0, sea_depth, sea_g),
                  wavenumber(2π / 2.5, sea_depth, sea_g)]
sea_bimodal_vars = [0.5, 0.5]
sea_bimodal_msg = try
    check_regime(:improved_serre, sea_bimodal_ks, sea_bimodal_vars, sea_depth)
    ""
catch err
    err isa RegimeValidityError ? sprint(showerror, err) : rethrow()
end
@assert occursin("any depth", sea_bimodal_msg)
@printf("k=0 invariance: Δstop = %.1e\n",
        abs(sea_with_mean.stop_share - sea_imp_ok.stop_share))
println(sea_bimodal_msg)
