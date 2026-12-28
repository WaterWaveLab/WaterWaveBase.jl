<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When two solvers disagree

Locate a sign, scale or phase error by passing a single wave between solvers before exchanging a full sea.

## Why does a crest travel backwards?

Send the mode in the [first example](index.md) and sample a quarter wavelength to the right after a quarter period. A trough there points to a reversed phase. If the initial elevation agrees, compare the surface potential as well. Its sign distinguishes the two directions at the start.

## Why is the mean wrong?

Send a constant field of value one. Its first Fourier coefficient must be one on every grid. A value equal to the number of points means the forward transform still needs division by that count. For a shifted grid, compare [periodic fields](surface.md) at the same physical positions before comparing coefficients.

## Why does the water volume change?

Compare the bed and [surface fields](surface.md) at both times. A rising bed can displace water upwards while the volume stays constant. If the discrepancy is a constant factor, check [units and scales](units.md), especially the width of a vertical section.

## Why is a speed infinite?

Check for zero wavenumber together with infinite depth. The [long-wave limit](waves.md) is then infinite. At finite depth compare both speeds with `√(gd)` at zero wavenumber. If a finite input still gives an unexpected result, repeat the calculation with higher precision starting from the original physical data.
