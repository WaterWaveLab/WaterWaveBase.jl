<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Running fast in single precision safely

Protect `Float32` wave simulations with widened `Float64` invariant accumulators, detect spectral-tail and conditioning cliffs, and escalate domains and solvers automatically along a precision ladder.

## The decision and hand prediction

You want to run a large 500,000-cell wave grid in `Float32` for graphics-card throughput without silently losing accuracy in global invariants, steepening crests or ill-conditioned linear solves.

Three numbers set expectations before running code. First, `unit_roundoff(Float32) = 2⁻²⁴ ≈ 5.96 × 10⁻⁸` is `2²⁹ = 536,870,912` times larger than `unit_roundoff(Float64)`, so summing half a million positive `Float32` values risks `O(N u)` drift on the order of `10⁻⁴`–`10⁻²` unless accumulated in `Float64`, as established in [Higham2002](@cite), pp. 37–38 and 63–64 (see [roundoff](@manual)). Second, the normwise conditioning bound `2 u κ / (1 − u κ) ⩽ 10⁻⁴` of [Higham2002](@cite), pp. 120–121, Theorem 7.2, limits `Float32` to `κ ⩽ 838.8` and `Float64` to `κ ⩽ 4.50 × 10¹¹` (see [conditioning](@manual)). Third, at `κ = 10¹³`, `p_min = ⌈log₂((2 + 10⁻⁴) × 10¹⁷)⌉ = 58` bits, exceeding `Float64` and forcing an immediate jump to `BigFloat` (or external `Double64`). All five steps below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_precision.jl`).

## Step 1: Catch `Float32` summation drift before step 1

Sum `500,000` squared `Float32` wave elevations in `Float32` versus [`accumulator_precision`](@ref)`(Float32)` (`Float64`). Naive `Float32` accumulation incurs a relative error of `4.04 × 10⁻⁴`, already crossing the default warning threshold of [`assess_precision`](@ref) before time stepping even starts, whereas accumulating in `Float64` eliminates summation drift cleanly, mirroring the mixed-precision accumulation and prognostic-state strategy of [Klower2020](@cite), pp. 1 and 12–15.

[tut_precision-1](@example)

## Step 2: Escalate on spectral steepening without mutation

Build a `Float32` [`PeriodicBoxDomain`](@ref) and default [`PrecisionPolicy`](@ref), then evaluate [`spectral_tail_ratio`](@ref) on a smooth analytic spectrum (`α = 0.25`) versus a steepening wave (`α = 0.04`). The calm spectrum stays in `Float32` (`:keep`), while the steep spectrum's upper-third share (`0.1182 > 0.01`) triggers `:escalate` to `Float64`. Calling [`escalate_precision`](@ref) returns a promoted `Float64` domain while leaving the original `Float32` domain untouched. See [spectral-tail](@manual) and [escalation-policy](@manual).

[tut_precision-2](@example)

[Animated steepening of a periodic analytic wave as the decay parameter falls from 0.25 to 0.035: once the shaded upper-third spectral tail crosses 1 per cent, automatic escalation promotes Float32 to Float64 without mutating the original domain.](@animation:tut_precision_anim)

## Step 3: Cross the conditioning cliff and jump two rungs

Solve the ill-conditioned `2 × 2` system `[1 1; 1 1 + δ] x = [4/3, 4/3 + δ/3]` (exact solution `(1, 1/3)`, `κ ≈ 4 / δ`) across `δ = 10⁻², 10⁻⁴, 10⁻⁶` in `Float32` and `Float64`. Single precision holds at `κ = 400`, breaches `10⁻⁴` at `κ = 4 × 10⁴`, and loses over 3 per cent at `κ = 4 × 10⁶`, tracked cleanly by [`conditioning_error_bound`](@ref). At `κ = 10¹³`, [`required_precision_bits`](@ref) returns `58` and [`assess_precision`](@ref) jumps directly from `Float32` to `BigFloat` in one step.

[tut_precision-3](@example)

[Left: relative error of summing Float32 wave energies over up to one million grid points in Float32 versus a widened Float64 accumulator. Right: measured forward error of an ill-conditioned 2 × 2 linear solve in Float32 and Float64 compared against the Higham bound and the escalation cliffs at condition numbers 839 and 4.5 × 10¹¹.](@drawing:tut_precision)

## Step 4: Wire `escalate_precision` into a custom solver

Extend `WaterWaveBase.escalate_precision(problem, state, T)` on a minimal solver pair and drive it through calm, steep and ill-conditioned stages (`Float32 → Float64 → BigFloat`), confirming that `mode = :warn` returns `:warn` without promoting. See [ladder-termination](@manual) for the finite-termination guarantee.

[tut_precision-4](@example)

[Left: required significand bits against condition number showing the Float32 and Float64 ceilings and the 58-bit jump at condition number 10¹³. Right: active scalar precision across calm, steep, and ill-conditioned stages comparing automatic escalation, warning-only mode, and a GPU-only ladder.](@drawing:tut_precision_ladder)

## Step 5: Boundary check and real-simulation checklist

Test a GPU-only ladder `(Float32, Float64)` at `κ = 10¹³` to verify that [`assess_precision`](@ref) returns `:exhausted` rather than silently trusting `Float64`, confirm that [`escalate_precision`](@ref) refuses precision narrowing with `ArgumentError`, and promote [`BoundedBasinDomain`](@ref) and [`CoastalGridDomain`](@ref) cleanly. Before running reduced-precision production jobs, verify four checks: keep time clocks and global invariants in `accumulator_precision(T)`; choose `backward_factor` to match your linear solver (see [Higham2002](@cite), pp. 120–121); check for `:exhausted` before accepting a high-`κ` run; and keep `Float32` storage strictly for perturbation fields rather than total depth over deep water (see [Klower2020](@cite), pp. 12–15). Download the summation and conditioning sweeps in [Mixed-precision tutorial CSV](@data:tut_precision).

[tut_precision-5](@example)
