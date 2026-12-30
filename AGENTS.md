<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Using WaterWaveBase

Read `?WaterWaveBase` for a working periodic wave. The coordinate `z`
points up from still water. The bed is at `−d`, elevation is `η`, total
depth is `d + η` and the surface potential is `ψ`. Keep units consistent.
Divide the forward Fourier transform by the number of points to make the
zeroth coefficient the mean. Use `standard_gravity(T)` and the density
and tension functions in the chosen number type.

Choose a periodic box, bounded basin or coastal grid. Use `linear_dispersion`,
`phase_speed` and `group_speed` with the magnitude of the wavenumber, and
`wavenumber(2π/period, depth, g)` to find it from a period. With a surface
tension give the density too.
Before choosing a model, read `wave_regime(k, depth; amplitude)`. Its
`speed_errors` are relative and positive when the model is too fast. In a
solver call `check_regime(model, k, variance, depth; regime_check)` before the
first step. It throws `RegimeValidityError` for a sea outside of its model.
The page `models` compares the equations of seven models, one entry each.
Define solver methods on your own types with the prefix `WaterWaveBase.`.
Measurements such as `surface_elevation` and `energy` take the problem
first. The functions `step!` and `evolve!` change the state given first.

Use `horizontal_dimension` for domains, problems, states and capabilities.
The parameter `D` counts horizontal axes. A basin stores the vertical
interval last. Spherical grids use longitude then latitude in degrees,
positive east and north, with latitude between −90 and 90 inclusive.

Integrate `η` for `excess_volume` and `d + η` for `volume` over the horizontal
domain. Use the outward unit normal for `normal_velocity`. On a graph,
multiply that velocity by `√(1 + |∇η|²)` for `dirichlet_neumann`. Test a
nonzero slope and a nonzero mean so a change of convention is visible.

Query `breaking_model(problem)` and `breaking_criterion(problem)` before
testing onset. Both return `nothing` by default. Use `breaking_onset` with
matched field axes and read the named `breaking` flag or mask. Supply the
tracked crest speed, total depth for a rate test and still-water depth for
an equivalent slope. A solver that subtypes `AbstractBreakingModel` owns
the event age and dissipation. See the [breaking guide](docs/src/breaking.md)
for units, equality rules and sources.

Declare continuous and discrete symmetries with `symmetries`, apply them
non-mutatingly with `apply_symmetry` (translation convention
`(g(s) u)(x) = u(x − s)`, generator `−∂_x u`), and return Lie tangents from
`symmetry_generator`. Implement matrix-free `residual`, `jacobian_action`,
`adjoint_action` (matching `⟨J(u) v, w⟩ = ⟨v, J(u)* w⟩` in the solver's inner
product) and `taylor_jet` (Taylor coefficients `F_k = D^k F(u)[v, …, v]/k!`).
Use `CheckpointingPlan` and `checkpoint_schedule` for optimal Griewank–Walther
reverse-adjoint checkpointing, `VTU_SCHEMA` or `MULTIBLOCK_HDF5_SCHEMA` for
unstructured or nested multi-block mesh interchange, and `PrecisionPolicy`,
`assess_precision`, `accumulator_precision`, `conditioning_error_bound`,
`required_precision_bits`, `spectral_tail_ratio` and `escalate_precision` for
automatic mixed-precision monitoring and promotion.

Five standalone assertion-checked tutorials live in `docs/examples/tut_*.jl`
(runnable via `make tutorials`, with synchronized pages `tutorial-shoaling`,
`tutorial-regime`, `tutorial-solver`, `tutorial-precision` and `tutorial-breaking`): shoaling,
dispersion inversion and nondimensional scaling (`tut_shoaling.jl`); broadband
Pierson–Moskowitz regime selection and custom dispersion guards
(`tut_regime.jl`); wiring a complex envelope solver with symmetries, exact real
adjoints, Taylor-jet polarization, binomial checkpointing and export schemas
(`tut_solver.jl`); and `Float32` widened accumulation with automatic
precision escalation (`tut_precision.jl`). The fifth tutorial follows a
shoaling front and compares three interchangeable detectors in
`tut_breaking.jl`. Regenerate its CSV, figures and animation with `make measure`.

# Changing the library

Keep the library free of dependencies. Put test dependencies in
`test/Project.toml`. Write short Julia functions for Julia 1.10 or later.
Check Float32, Float64 and BigFloat and preserve allocation-free calls.
Give each public name a plain English signature, meaning, sign, units
and a self-contained `jldoctest`. Show the bad value and the remedy in
each error. Run `julia --project=. -e 'using Pkg; Pkg.test()'` here.
