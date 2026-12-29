<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose units and scales

Change the units of a wave without changing its phase or the arrival time of a crest. A floating-point type sets precision and carries no unit information.

## Choose the constants

A periodic box defaults to infinite depth and unit gravity and density. A basin defaults to standard gravity and fresh water. A coastal grid defaults to standard gravity and seawater. Specify physical constants explicitly when moving data. Spherical bounds are longitude and latitude in degrees. Convert angular grid spacing to a physical distance before using a wavenumber in rad/m.

[constants](@table)

Gravity is a convention and the fluid values are nominal. For `Float16` the gravity numerator would overflow on conversion before division. Rounding through `Float64` gives [gravityHalf](@number). For a basin or coastal grid explicit data determine the precision before filling in gravity and density. A periodic box starts from the type of its lengths.

## Which inputs survive conversion?

Lengths, gravity and density must stay positive and finite. Finite depth must stay positive and finite. A basin cannot be infinitely deep. For wavenumber magnitude, frequency and tension the original must be nonnegative and a nonzero input must stay nonzero and finite. Both the original and converted bounds must increase strictly and stay finite. Use one or two horizontal intervals and add the vertical interval last for a basin. Use at least two points per periodic direction, at least one grid level and latitude bounds within `[−90°, 90°]` on a spherical map. See [input-scale](@manual).

[waves](@notation)

## Scale a wave

For length L and speed U divide time by `L/U`, gravity by `U²/L`, potential by `LU` and tension by `ρU²L`. Multiply angular wavenumber by L, leaving the dimensionless depth `kd` and Bond number `B = σ/(ρ g d²)` unchanged, see [Whitham1974](@cite), p. 403. When elevation amplitude and horizontal wavelength use separate scales, keep track of the amplitude ratio `a/d` and squared depth ratio `(d/L)²` as in [Lannes2013](@cite), p. 13, Eq. (1.17). With depth as length and `√(gd)` as speed, the following two answers describe the same packet.

[units](@example)

A vertical section reports energy and volume per unit width. Say explicitly whether you have divided energy by density or by horizontal area. See [scales](@manual) for the integral factors.
