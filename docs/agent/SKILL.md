<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaterWaveBase.jl agent skill

Use this guide when calling or extending `WaterWaveBase.jl` without opening the PDF manual.

## Conventions and limits

- Coordinate `z` points upwards from still water; bed sits at `z = −d`, elevation is `η`, total depth is `H = d + η`, and surface velocity potential is `ψ`.
- Fourier convention on a periodic grid of `N` points: `fft(u) / N`, with time factor `exp(−i ω t)` sending a positive mode `+k` to the right.
- `linear_dispersion`, `phase_speed`, `group_speed` and `wavenumber` describe small-amplitude inviscid linear waves over a flat bed in still water. Keep all physical inputs in one consistent unit system; pass `density` whenever `surface_tension > 0` (omitting it throws `ArgumentError`); pass `depth = Inf` for deep water.
- `horizontal_dimension(x)` returns `1` or `2` (`BoundedBasinDomain` stores its vertical interval last). Spherical `CoastalGridDomain` bounds are `(longitude, latitude)` in degrees east and north with latitude in `[−90, 90]`.

## Core call patterns

- **Dispersion and shoaling:** `wavenumber(ω, d, g; surface_tension = 0, density = nothing)`, `linear_dispersion(k, d, g; ...)`, `phase_speed(k, d, g; ...)`, `group_speed(k, d, g; ...)`, constants `standard_gravity(T)`, `fresh_water_density(T)`, `seawater_density(T)`, `water_surface_tension(T)`.
- **Regime selection:** `wave_regime(k, d; amplitude = nothing)` returns `(regime, kd, depth_ratio, tanh_kd, steepness, nonlinearity, ursell, speed_errors)`. Call `check_regime(model, k, variance, depth; regime_check = :strict)` before advancing a solver; strict mode throws `RegimeValidityError` when more than `1/10` of non-mean variance has speed error exceeding `10%`, and warns when more than `1/10` exceeds `2.5%`.
- **Solver interface:** Subtype `AbstractWaveProblem{D, T}` and `AbstractWaveState{D, T}` and qualify extensions with `WaterWaveBase.` (queries take `(problem, state)` first; mutating steps `step!`, `evolve!`, `reverse_flow!` take `(state, problem, ...)` first). Unimplemented verbs throw `NotImplementedError`; multi-valued crests throw `OverturningSurfaceError` on `surface_elevation` and expose `surface_nodes`.
- **Symmetries, operators and checkpointing:** Extend `symmetries`, `apply_symmetry`, `symmetry_generator`, `residual`, `jacobian_action`, `adjoint_action` and `taylor_jet` non-mutatingly. Plan reverse-mode adjoints with `CheckpointingPlan(steps, checkpoints)` and `checkpoint_schedule(plan)`.
- **Mixed-precision policy:** Keep global sums in `accumulator_precision(T)`, evaluate `conditioning_error_bound(T, κ; backward_factor = 1)`, `required_precision_bits(κ, τ; backward_factor = 1)` and `spectral_tail_ratio(k, variance; tail_fraction = 1 // 3)`, monitor runs with `assess_precision(obj, PrecisionPolicy(); energy_drift, spectral_tail, condition_number)`, and promote non-mutatingly via `escalate_precision(obj, target_type)` (extend `WaterWaveBase.escalate_precision(problem, state, ::Type{T}) where {T <: AbstractFloat}`).

## Tutorials and verification

Five self-contained tutorials live in `docs/examples/` (`tut_shoaling.jl`, `tut_regime.jl`, `tut_solver.jl`, `tut_precision.jl`, `tut_breaking.jl`) and mirror the online documentation at `https://waterwavelab.org/docs/WaterWaveBase/`. Verify any change with `julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'` and `make tutorials`.
