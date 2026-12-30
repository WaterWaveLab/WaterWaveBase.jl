# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Deterministic datasets for the five WaterWaveBase tutorial figures.
function measure_tutorials(credit::AbstractString)
    g = standard_gravity()

    # Tutorial 1: 12 s swell shoaling across d in [1, 250] m.
    open(joinpath(@__DIR__, "data", "tut_shoaling.csv"), "w") do io
        println(io, credit)
        println(io, "depth,kd,c,cg,lambda,err_shallow_pct,err_deep_pct")
        T_swell = 12.0
        ω = 2π / T_swell
        λ_deep = g * T_swell^2 / (2π)
        for i in 0:160
            d = 10.0^(2.4 - 2.4 * i / 160)
            k = wavenumber(ω, d, g)
            λ = 2π / k
            c = phase_speed(k, d, g)
            cg = group_speed(k, d, g)
            λ_sh = T_swell * sqrt(g * d)
            err_sh = 100.0 * (λ_sh - λ) / λ
            err_dp = 100.0 * (λ_deep - λ) / λ
            @printf(io, "%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n",
                    d, k * d, c, cg, λ, err_sh, err_dp)
        end
    end

    # Tutorial 2: 7 s Pierson-Moskowitz sea in d = 10 m and model shares.
    open(joinpath(@__DIR__, "data", "tut_regime.csv"), "w") do io
        println(io, credit)
        println(io, "section,name_or_kd,val1,val2")
        depth = 10.0
        ωp = 2π / 7.0
        # Use the exact 80-mode spectrum from tut_regime.jl for both panels.
        ωs = range(0.5 * ωp, 4.0 * ωp; length = 80)
        ks = [wavenumber(ω, depth, g) for ω in ωs]
        raw = [ω^(-5) * exp(-1.25 * (ωp / ω)^4) for ω in ωs]
        vars = raw ./ sum(raw)
        for (k, v) in zip(ks, vars)
            kd = k * depth
            err_serre = abs(wave_regime(k, depth).speed_errors.serre)
            @printf(io, "spectrum,%.8g,%.8g,%.8g\n", kd, v, err_serre)
        end
        bbm_err(x) = iszero(x) ? 0.0 : sqrt(x / tanh(x)) / (1 + x^2 / 6) - 1
        models = (("hydrostatic", :hydrostatic),
                  ("kdv", :korteweg_de_vries),
                  ("bbm", bbm_err),
                  ("serre", :serre),
                  ("improved_serre", :improved_serre),
                  ("deep", :deep))
        for (label, m) in models
            r = check_regime(m, ks, vars, depth; regime_check = :off)
            @printf(io, "bar,%s,%.8g,%.8g\n",
                    label, 100.0 * r.warn_share, 100.0 * r.stop_share)
        end
    end

    # Tutorial 3: FD V-curve (exact vs holomorphic adjoint) and 10k-step Pareto frontier.
    open(joinpath(@__DIR__, "data", "tut_solver.csv"), "w") do io
        println(io, credit)
        println(io, "section,x,y1,y2")
        n = 16
        h = 2π / n
        inv_h2 = inv(h^2)
        γ = 1.5
        dt = 0.01
        lap(u) = [inv_h2 * (u[mod1(j + 1, n)] - 2 * u[j] + u[mod1(j - 1, n)]) for j in 1:n]
        res(u) = im .* (lap(u) .+ γ .* abs2.(u) .* u)
        adj_ex(u, w) = -im .* lap(w) .+ im .* γ .* (-2 .* abs2.(u) .* w .+ (u .^ 2) .* conj.(w))
        adj_bug(u, w) = -im .* lap(w) .- 3 .* im .* γ .* abs2.(u) .* w
        rpair(a, b) = sum(real(conj(aj) * bj) for (aj, bj) in zip(a, b))
        u0 = [ComplexF64(0.4 * cos(2π * (j - 1) / n) + 0.15,
                         0.25 * sin(4π * (j - 1) / n) - 0.1) for j in 1:n]
        v = [ComplexF64(sin(2π * j / n), cos(6π * j / n)) for j in 1:n]
        target = 0.9 .* u0
        function run_adj(adj_fn)
            plan = CheckpointingPlan(64, 4)
            fwd(u) = u .+ dt .* res(u)
            slots = Vector{typeof(u0)}(undef, plan.checkpoints)
            cur, w, first_rev = u0, zero(u0), true
            for act in checkpoint_schedule(plan)
                if act.kind === :advance
                    for _ in act.step:(act.target - 1); cur = fwd(cur); end
                elseif act.kind === :store
                    slots[act.slot] = cur
                elseif act.kind === :restore
                    cur = slots[act.slot]
                else
                    nxt = fwd(cur)
                    first_rev && ((w, first_rev) = (nxt .- target, false))
                    w = w .+ dt .* adj_fn(cur, w)
                end
            end
            return w
        end
        function loss(u)
            cur = u
            for _ in 1:64; cur = cur .+ dt .* res(cur); end
            return 0.5 * sum(abs2, cur .- target)
        end
        d_ex = rpair(run_adj(adj_ex), v)
        d_bug = rpair(run_adj(adj_bug), v)
        for e in range(-12.0, -1.0; length = 45)
            ε = 10.0^e
            fd = (loss(u0 .+ ε .* v) - loss(u0 .- ε .* v)) / (2 * ε)
            @printf(io, "vcurve,%.8g,%.8g,%.8g\n",
                    ε, max(abs(fd - d_ex) / abs(d_ex), 1e-16),
                    max(abs(fd - d_bug) / abs(d_ex), 1e-16))
        end
        for s in (2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 20, 24, 32, 48, 64)
            pl = CheckpointingPlan(10_000, s)
            @printf(io, "pareto,%d,%.8g,%d\n",
                    s, pl.forward_steps / pl.steps, pl.writes)
        end
    end

    # Tutorial 4: Float32 summation drift vs N and ill-conditioned 2x2 solve vs Higham bound.
    open(joinpath(@__DIR__, "data", "tut_precision.csv"), "w") do io
        println(io, credit)
        println(io, "section,x,y1,y2,y3")
        for n in (100, 300, 1_000, 3_000, 10_000, 30_000, 100_000, 300_000, 500_000, 1_000_000)
            s32 = zero(Float32)
            s64 = zero(Float64)
            sbig = BigFloat(0)
            for j in 0:(n - 1)
                x = Float32(0.1f0 + 0.02f0 * sin(2.0f0 * Float32(π) * j / 1024.0f0))
                s32 += x * x
                s64 += Float64(x) * Float64(x)
                xb = BigFloat(x)
                sbig += xb * xb
            end
            e32 = max(Float64(abs(BigFloat(s32) - sbig) / sbig), 1e-17)
            e64 = max(Float64(abs(BigFloat(s64) - sbig) / sbig), 1e-17)
            @printf(io, "sum,%d,%.8g,%.8g,%.8g\n", n, e32, e64, n * Float64(unit_roundoff(Float32)))
        end
        function solve_err(::Type{T}, δ) where {T <: AbstractFloat}
            d = T(δ)
            b1 = T(4) / T(3)
            b2 = T(4) / T(3) + d / T(3)
            x2 = (b2 - b1) / d
            x1 = b1 - x2
            return max(hypot(Float64(x1) - 1.0, Float64(x2) - 1.0 / 3.0) /
                       hypot(1.0, 1.0 / 3.0), 1e-17)
        end
        for e in range(-1.0, -13.0; length = 49)
            δ = 10.0^e
            κ = 4.0 / δ
            e32 = δ >= 1e-7 ? solve_err(Float32, δ) : NaN
            e64 = solve_err(Float64, δ)
            b32 = conditioning_error_bound(Float32, κ)
            @printf(io, "cond,%.8g,%.8g,%.8g,%.8g\n",
                    κ, isfinite(e32) ? e32 : -1.0, e64, isfinite(b32) ? b32 : -1.0)
        end
    end

    # Tutorial 5 reads the very same arrays as the five worked examples.
    BreakingTutorial.write_record(joinpath(@__DIR__, "data", "tut_breaking.csv"), credit)
end

module BreakingTutorial
redirect_stdout(devnull) do
    include("examples/tut_breaking.jl")
end

function write_record(path, credit)
    s = shore
    open(path, "w") do io
        println(io, credit)
        println(io, "t,X,c,A,w,d,H,g,u,u_ref,slope,rate,Bx,bci,undertow_bci,age,gamma,limit,crest_flag,bci_flag,slope_flag,rate_flag,active")
        for i in eachindex(s.t)
            row = (s.t[i], s.X[i], s.c[i], s.A[i], s.w[i], s.d[i], s.H[i],
                   s.g, s.u, s.ref, s.slope[i], s.rate[i], line.index[i],
                   following.bci[i], opposing.bci[i], age_s[i], tracked.gamma[i],
                   tracked.rate_threshold[i], Int(line.breaking[i]), Int(following.breaking[i]),
                   Int(tracked.slope_triggered[i]), Int(tracked.rate_triggered[i]),
                   Int(tracked.breaking[i]))
            println(io, join(row, ','))
        end
    end
end
end
