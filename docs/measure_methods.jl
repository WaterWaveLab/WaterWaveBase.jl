# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Measurements shared by the book and the pages. Keep the spacing of the original
# type when comparing a root with the Newton value.
function method_tables(io)
    println(io, "\"inverse\":{\"header\":[\"Type\",\"From\",\"To\",\"Cases\",\"Largest error\"],")
    println(io, "\"digits\":[0,0,0,0,4],\"rows\":[")
    for (T, lo, hi) in inverse_ranges
        count, peak = inverse_survey(T, lo, hi)
        @assert peak < 2
        println(io, "[\"$T\",$lo,$hi,$count,$peak]", T === BigFloat ? "" : ",")
    end
    println(io, "]},")
    println(io, "\"scaled\":{\"header\":[\"log₂ k\",\"log₂ σ\",\"Crest\",\"Packet\",\"Frequency\"],")
    println(io, "\"digits\":[0,0,0,0,0],\"rows\":[")
    fmt(x) = isinf(x) ? "∞" : @sprintf("%.4e", x)
    for (i, j) in ((400,300), (600,-100), (800,400))
        ω, c, v = speeds(exp2(Float64(i)), Inf, exp2(Float64(j)))
        println(io, "[$i,$j,\"$(fmt(c))\",\"$(fmt(v))\",\"$(fmt(ω))\"]", i == 800 ? "" : ",")
    end
    println(io, "]},")
    println(io, "\"refine\":{\"header\":[\"Height\",\"Outer\",\"Final inner\",\"Residual\",\"Change of width\",\"Simpson change\"],")
    println(io, "\"digits\":[1,0,0,0,0,0],\"rows\":[")
    for j in (1,5,7)
        a = j/10
        w = solitary(a)
        fine = solitary(a; L = 31.25/sqrt(3a), N = 1050)
        change = abs(w.place(a/2) - fine.place(a/2))
        @assert abs(w.c - fine.c) < 1e-6 && change < 1e-5
        s = acosh(sqrt(BigFloat(2)))
        x(m) = improved_place(BigFloat(j)/10, s; β = BigFloat(2)/15, steps = m)
        delta = abs(x(400) - x(800))
        @assert 15 < delta / abs(x(800) - x(1600)) < 17
        @printf(io, "[%g,%d,%d,\"%.2e\",\"%.2e\",\"%.2e\"]", a, w.outer, w.inner, w.residual, change, delta)
        println(io, j == 7 ? "" : ",")
    end
    println(io, "]},")
    println(io, "\"constants\":{\"header\":[\"Quantity\",\"Input\",\"Value\",\"Unit\"],")
    println(io, "\"digits\":[0,0,0,0],\"rows\":[")
    for (name, f, units) in (("Gravity", standard_gravity, "m/s²"), ("Fresh water", fresh_water_density, "kg/m³"),
                             ("Seawater", seawater_density, "kg/m³"), ("Surface tension", water_surface_tension, "N/m"))
        q = rationalize(f(BigFloat))
        value = @sprintf("%.8g", f(BigFloat))
        println(io, "[\"$name\",\"$(numerator(q))/$(denominator(q))\",\"$value\",\"$units\"]", f === water_surface_tension ? "" : ",")
    end
    println(io, "]},")
    println(io, "\"gravityHalf\":{\"value\":$(Float64(standard_gravity(Float16))),\"digits\":7},")
    for (name, tail) in (("upper",10//9), ("lower",10//1))
        r = sqrt(sqrt(5/(4log(BigFloat(tail)))))
        @printf(io, "\"%s\":{\"value\":%.14g,\"digits\":6},\n", name, r)
    end
    println(io, "\"checkpointing\":{\"header\":[\"Steps\",\"Snapshots\",\"Repetitions\",\"Forward steps\",\"Writes\",\"Ratio\"],")
    println(io, "\"digits\":[0,0,0,0,0,2],\"rows\":[")
    cases = ((10, 3), (100, 5), (1_000, 8), (10_000, 12), (100_000, 16), (1_000_000, 32))
    for (idx, (steps, snaps)) in enumerate(cases)
        plan = CheckpointingPlan(steps, snaps)
        ratio = plan.forward_steps / plan.steps
        @printf(io, "[%d,%d,%d,%d,%d,%.10g]%s\n",
                plan.steps, plan.checkpoints, plan.repetitions,
                plan.forward_steps, plan.writes, ratio,
                idx == length(cases) ? "" : ",")
    end
    println(io, "]},")
    p_mil = CheckpointingPlan(1_000_000, 32)
    @printf(io, "\"millionRatio\":{\"value\":%.10g,\"digits\":2},\n", p_mil.forward_steps / p_mil.steps)
    println(io, "\"precision\":{\"header\":[\"Type\",\"Bits\",\"Unit roundoff\",\"Max κ (τ = 10⁻⁴)\",\"Max κ (τ = 10⁻⁸)\",\"Accumulator\"],")
    println(io, "\"digits\":[0,0,0,0,0,0],\"rows\":[")
    max_k(u, τ) = (v = τ / ((2 + τ) * u); v < 1 ? "none" : @sprintf("%.2e", Float64(v)))
    fmt_u(u) = @sprintf("%.2e", Float64(u))
    u_d64 = ldexp(BigFloat(1), -105)
    prec_rows = (
        ("Float16", 11, BigFloat(unit_roundoff(Float16)), string(accumulator_precision(Float16))),
        ("Float32", 24, BigFloat(unit_roundoff(Float32)), string(accumulator_precision(Float32))),
        ("Float64", 53, BigFloat(unit_roundoff(Float64)), string(accumulator_precision(Float64))),
        ("Double64", 106, u_d64, "Double64"),
        ("BigFloat (256)", 256, ldexp(BigFloat(1), -256), string(accumulator_precision(BigFloat))),
    )
    for (idx, (label, bits, u, acc)) in enumerate(prec_rows)
        println(io, "[\"$label\",$bits,\"$(fmt_u(u))\",\"$(max_k(u, BigFloat(1)/10_000))\",\"$(max_k(u, BigFloat(1)/100_000_000))\",\"$acc\"]",
                idx == length(prec_rows) ? "" : ",")
    end
    println(io, "]},")
    τ4 = BigFloat(1) / 10_000
    k32 = Float64(τ4 / ((2 + τ4) * BigFloat(unit_roundoff(Float32))))
    k64 = Float64(τ4 / ((2 + τ4) * BigFloat(unit_roundoff(Float64))))
    @printf(io, "\"float32MaxKappa\":{\"value\":%.10g,\"digits\":1},\n", k32)
    @printf(io, "\"float64MaxKappa\":{\"value\":\"%.2e\",\"digits\":0},\n", k64)
    @printf(io, "\"rindBits\":{\"value\":%d,\"digits\":0},\n", required_precision_bits(1e13, 1e-4))
    @printf(io, "\"accumRatio\":{\"value\":%.10g,\"digits\":0},\n", Float64(unit_roundoff(Float32)) / Float64(unit_roundoff(Float64)))
end
