<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaterWaveBase.jl

How fast does a wave crest travel, and how fast does the packet around it
move? WaterWaveBase answers both questions for linear waves. It also gives
solvers common names for their domains, surface fields and measurements.
A plot that calls `surface_elevation(problem, state)` can use any solver
that defines that function.

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add("WaterWaveBase")
```

From then on start Julia with `julia --project=@WaterWaveLab`.

## A wave in deep water

A gravity wave with a wavelength of 20 metres fits five times in a
100 metre periodic interval. In deep water the packet travels at half
the speed of its crests.

```julia
using WaterWaveBase

box = PeriodicBoxDomain(100, 256; gravity = standard_gravity())
k = 2π * 5 / box.lengths[1]
ω = linear_dispersion(k, box.depth, box.gravity)
crest = phase_speed(k, box.depth, box.gravity)
packet = group_speed(k, box.depth, box.gravity)
@assert packet ≈ crest / 2
(period_s = 2π / ω, crest_m_s = crest, packet_m_s = packet)
```

If you know the period and not the wavelength, call
`wavenumber(2π / period, depth, gravity)`. The dispersion functions apply to
small-amplitude inviscid linear waves over a flat bed in still water. The
function `wave_regime(k, depth)` says whether the water is shallow or
deep for this wave and how wrong its speed would be in simpler models, such
as the shallow water equations.

Type `?WaterWaveBase` in Julia for the conventions and a complete solver
for a standing wave. The library itself has no dependencies.

## Comparing two descriptions of a wave

A vertical section has one horizontal coordinate, even when its bounds
include both `x` and `z`. A three-dimensional flow has two. The function
`horizontal_dimension` and the solver capability of the same name count
these coordinates. Spherical coastal grids use longitude in degrees east
followed by latitude in degrees north, from −90 to 90.

A trough contributes negatively to `excess_volume(problem, state)`,
the integral of elevation `η`. The total `volume(problem, state)`
integrates the water depth `d + η` over the same horizontal region.

The function `normal_velocity` gives the velocity along the outward unit
normal. On a graph the flux per horizontal area is `dirichlet_neumann`.
It equals `∂η/∂t = w − u⋅∇η`, or `√(1 + |∇η|²)` times the normal velocity.
At a slope of three quarters, a normal velocity of 1 m/s therefore raises
the graph at 1.25 m/s.

## When does a crest start breaking?

Measure the horizontal water velocity and track the crest in the same
frame. At a water speed of 0.8 m/s, slowing the crest from 1 to 0.9 m/s
moves the flux ratio across the threshold of
[Barthelemy et al. (2018)](https://doi.org/10.1017/jfm.2018.93).

```julia
using WaterWaveBase

flags = breaking_onset(BarthelemyBannerCriterion(), 0.8, [1.0, 0.9])
@assert flags.breaking == [false, true]
flags.margin
```

The [breaking guide](https://waterwavelab.org/docs/WaterWaveBase/breaking.html)
shows how to use a rise rate or a slope when crest speeds are unavailable.
A solver supplies the dissipation through `breaking_model(problem)`.

## Symmetries, linearisations and binomial checkpointing

Solvers that support continuation, stability analysis, periodic orbits or
adjoint inversion expose their continuous and discrete symmetries through
`symmetries`, `apply_symmetry` and `symmetry_generator`, and their matrix-free
differential actions through `residual`, `jacobian_action`, `adjoint_action`
and `taylor_jet`. For memory-bounded reverse-mode adjoints, `CheckpointingPlan`
and `checkpoint_schedule` generate the exact Griewank–Walther binomial
checkpointing schedule.

```julia
using WaterWaveBase

plan = CheckpointingPlan(10, 3)
actions = checkpoint_schedule(plan)
@assert (plan.repetitions, plan.forward_steps, plan.writes, plan.reads) == (2, 15, 6, 9)
@assert [a.step for a in actions if a.kind === :reverse] == collect(9:-1:0)
plan
```

Unstructured meshes and adaptive or nested multi-block grids share the layouts
`VTU_SCHEMA` (with `is_supported_vtu_cell` and `vtu_cell_code`) and
`MULTIBLOCK_HDF5_SCHEMA` alongside `HDF5_SCHEMA`, `CF_NETCDF_SCHEMA` and
`MESH_EXPORT_SCHEMA`.

## Mixed-precision escalation

Reduced-precision GPU runs stay safe by keeping global sums in widened
accumulators (`accumulator_precision`) and monitoring Hamiltonian drift,
high-wavenumber tail energy (`spectral_tail_ratio`) and matrix conditioning
(`conditioning_error_bound`, `required_precision_bits`) through
`PrecisionPolicy`, `assess_precision` and `escalate_precision`.

```julia
using WaterWaveBase

policy = PrecisionPolicy()
box32 = PeriodicBoxDomain(100.0f0, 256; depth = 10.0f0)
verdict = assess_precision(box32, policy; condition_number = 5000)
@assert verdict.action === :escalate && verdict.target_type === Float64
box64 = escalate_precision(box32, verdict.target_type)
(eltype(box64), verdict.accumulator_type, required_precision_bits(1e13, 1e-4))
```

## Documentation, tutorials and citation

Browse the searchable web pages and plain-text mirror at
[waterwavelab.org/docs/WaterWaveBase](https://waterwavelab.org/docs/WaterWaveBase/),
read the full mathematical manual ([manual.pdf](https://waterwavelab.org/docs/WaterWaveBase/manual.pdf))
or inspect its Typst source in [docs/manual/manual.typ](docs/manual/manual.typ).
Five self-contained, assertion-checked tutorials cover
[shoaling](https://waterwavelab.org/docs/WaterWaveBase/tutorial-shoaling.html),
[regime checks](https://waterwavelab.org/docs/WaterWaveBase/tutorial-regime.html),
[solver verification](https://waterwavelab.org/docs/WaterWaveBase/tutorial-solver.html),
[mixed precision](https://waterwavelab.org/docs/WaterWaveBase/tutorial-precision.html) and
[breaking onset](https://waterwavelab.org/docs/WaterWaveBase/tutorial-breaking.html),
with runnable scripts in `docs/examples/` (run all five with `make tutorials`).
The [animated breaking tutorial](https://waterwavelab.org/docs/WaterWaveBase/tutorial-breaking.html) shows when each detector first flags the same shoaling wave.
See [docs/README.md](docs/README.md) to build the manual
and regenerate measurements, [docs/agent/SKILL.md](docs/agent/SKILL.md) for
the compact AI-agent guide, [VALIDATION.md](VALIDATION.md) for verification
coverage, [CITATION.cff](CITATION.cff) to cite the library and
[SUPPORT.md](SUPPORT.md) for voluntary support.

## The manual

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this library or export `TOOL` with its absolute path. For the solver example run `using Pkg; Pkg.add("WaterWaveTestSuite")` in `julia --project=@WaterWaveLab` after the installation above. Follow the tool README to prepare its project. Instantiate the library project and run `make docs` and `make check`.

## Checks and licence

Run the following command from this directory with Julia 1.10 or later.
The checks include the examples in the help and in this file.

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

Dr. Denys Dutykh releases WaterWaveBase under the [MIT licence](LICENSE).
