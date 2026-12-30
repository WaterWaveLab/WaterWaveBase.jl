<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# WaterWaveBase.jl

Carry a wave from one solver to another with the same signs, units and names. WaterWaveBase gives you the geometry, the linear dispersion relation and the functions a solver implements. Each solver owns its state and advances it.

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add("WaterWaveBase")
```

Start Julia with `julia --project=@WaterWaveLab` for the examples. Only the [solver test](solver.md) also needs WaterWaveTestSuite.

## Check the direction

A sign convention decides which way a wave of given coefficients travels. Send the coefficient of the positive mode of `cos x` to a second program. It should multiply by `exp(−iωt)`. A plus sign sends the crest to the opposite gauge. Here gravity, density and wavenumber are one in scaled units. Elevation is divided by amplitude.

[sign](@example)

[After a quarter period, the elevation at the right gauge changes sign if the receiving program reverses the time phase.](@drawing:transfer)

Use `fft(u)/N` for the coefficients on a periodic grid of N points. The first entry is the mean. Record the grid origin, axes, units, time and datum with the state. See [fourier](@manual) for reconstruction and the sum of squares.

## Follow a tutorial

Five progressive, assertion-checked tutorials run with `WaterWaveBase` alone and match [tutorials](@manual) step for step. Start with [shoaling a swell from ocean to beach](tutorial-shoaling.md) (5 minutes, dispersion inversion, the intermediate-water group-speed rise, capillary density traps and nondimensional scaling), move to [choosing a model for a realistic sea](tutorial-regime.md) (10 minutes, Pierson–Moskowitz tail failures caught by `check_regime`, custom BBM dispersion and bimodal seas), continue with [building a symmetric, differentiable solver](tutorial-solver.md) (15 minutes, Lie and reversing symmetries, catching a holomorphic adjoint bug, 4-slot binomial checkpointing and export schemas). Then try [running fast in single precision safely](tutorial-precision.md) (12 minutes, `Float64` invariant accumulators, spectral-tail promotion, ill-conditioned two-rung jumps and exhausted GPU ladders). Finish with [detecting wave breaking](tutorial-breaking.md). Follow a crest, reverse the current and connect three detectors to the same solver.

## Find the next call

To decide when a crest or front starts breaking, follow the [wave-breaking guide](breaking.md).
Its worked example shows when to start and reset the event clock.

Read [surface fields](surface.md) for depth, normal velocity and conserved quantities, [linear waves](waves.md) for crest and packet speeds, [models](models.md) for the equations behind them, and [units](units.md) before changing scales. The [solver example](solver.md) extends the verbs and tests them, [symmetries and adjoints](adjoint.md) covers continuous and discrete symmetries, matrix-free derivatives and binomial checkpointing, and [mixed-precision escalation](precision.md) covers conditioning bounds, spectral tail monitors and automatic precision promotion. If two solvers disagree, [check the transfer](problems.md). The public names cover [domains](domains.md), [fields](fields.md), [solver operations](interface.md) and [symmetries, operators and precision](operators.md). Read [first](@manual) for the sign test.
