<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Find the wave speeds

Calculate the angular frequency, phase speed and group speed of a small wave over a flat bed in still water. The phase speed follows a crest and the group speed follows the packet. Pass the magnitude `k = 2π/λ` for wavelength λ. Use `Inf` for deep water.

## Compute all three

Call [`linear_dispersion`](@ref), [`phase_speed`](@ref) and [`group_speed`](@ref) with the same inputs. Surface tension is left out unless you give it. The functions then ask for the density too, in kg/m³ or `1` in scaled variables. The answers here are in rad/s and m/s. Under gravity alone the dispersion relation goes back to Laplace in 1776, Poisson in 1818 and Airy in 1841, see [Craik2004](@cite), pp. 3, 6 and 19, while Thomson first studied capillary ripples in 1871, see [Craik2005](@cite), p. 36; both restoring terms stand together in [Whitham1974](@cite), p. 403, Eq. (12.1), and [Lannes2013](@cite), pp. 15 and 22.

[speed](@example)

[The envelope of two close frequencies travels at their difference in frequency divided by their difference in wavenumber. In deep gravity waves it lags behind the dotted carrier phase.](@drawing:beats)

In deep water the ratio of packet speed to crest speed is at least one half and strictly below three halves. At finite depth it lies strictly between one half and two. The third row tests the inviscid formula for a layer just half a millimetre deep. For `ξ = kd` and `χ = σk²/(ρg)` the exact ratio is `1/2 + χ/(1+χ) + ξ/sinh(2ξ)`. Omit the last term at infinite depth. See [bounds](@manual).

## From a period to a wavelength

A gauge in 15 metres of water records a swell with a period of 12 seconds. Pass the angular frequency `2π/12` to [`wavenumber`](@ref) with the depth and gravity. It takes the same inputs as [`linear_dispersion`](@ref) and inverts it.

[swell](@example)

A long wave would cover `T√(gd)` = [swellLong](@number) metres in one period, ten more than the true wavelength. It would give `kd` = [swellLongDepth](@number) and place the swell within one per cent of the speed of the equation of Korteweg and de Vries, see [Boussinesq1877](@cite), p. 360, and [Korteweg1895](@cite), p. 428. The last line shows that it is not. See [bracket](@manual) for the proof that the search always finds the wavenumber.

## How does the inverse avoid overflow?

For each positive input write `v = m(v) 2^(e(v))` with `1/2 ⩽ m(v) < 1`. Put `G = 2e(ω) − e(g)` and `C = 2e(ω) − e(σ) + e(ρ)`, using wider integers. Take the floor of the smaller of `max(G, (G − e(d))/2)` and `max(C/3, (C − e(d))/4)` as s. Omit the second candidate without tension. At infinite depth use G and C/3 alone. Set `k = 2^s y`, `r = s + e(d)` and `h = min(0, r)`. Bisect on `1/16 ⩽ y ⩽ 16` with

`(A + B y²)y φ = m(ω)²`, where `A = m(g) 2^(s+h−G)`, `B = (m(σ)/m(ρ)) 2^(3s+h−C)` and `φ = 2^(−h) tanh(m(d) 2^r y)`.

Use `B = 0` without tension. At infinite depth use `h = 0` and `φ = 1`. The working precision p is 53 bits for machine types, including widened `Float16` and `Float32`, or the current `BigFloat` precision. Drop an active coefficient for an exponent below `−2p−16`. At finite depth, for `r < −p−5` use `φ = m(d) y` and for `r > p+5` use one. See [scaled-root](@manual) for the bounds. Stop on equality or after `p+8` halvings. Zero frequency gives zero. For positive frequency a result that vanishes or overflows calls for different units or wider arithmetic.

[inverse](@table)

The limits are binary frequency exponents in steps of one eighth. Use `g = ρ = 1`, depth one or infinite and tension zero, 1/16 or 16. The largest error counts spacings at the returned value against a 1024-bit Newton calculation. The final row inverts with 256 bits. Since `F(k)/k = (g + σk²/ρ)tanh(kd)` never decreases, the relative residual `|F(u) − ω²|/ω²` bounds the relative root error. See [inverse-test](@manual) for the reference and its limits.

## Locate the minimum

Set `B = σ/(ρgd²)` at finite depth. Gravity alone gives decreasing speeds. Capillary waves, short and driven by surface tension (first studied by Thomson in 1871, see [Craik2005](@cite), p. 36, and [Whitham1974](@cite), pp. 403–405), travel faster as they shorten. For `0 < B < 1/3` the packet speed reaches its minimum first as k increases. The crest speed reaches its minimum where the two speeds agree. For `B ⩾ 1/3` both increase. See [minima](@manual) for the proof.

[The left panel marks the two minima for B equal to 0.01. The right panel shows why three halves is not an upper bound for all depths.](@drawing:speeds)

This search uses fresh water and a positive tension. For a depth extremely close to the transition the two speeds can round to the same number. Use higher precision there.

[turn](@example)

At infinite depth and positive tension the minimum occurs at `k = √(ρg/σ)`. The finite-depth search uses this as its upper endpoint. A reported zero wavenumber denotes the long-wave limit.

## Choose a model for the depth

Call [`wave_regime`](@ref) with the wavenumber and the depth of a small gravity wave without surface tension. Following [Dean1991](@cite), p. 64, it says whether the water is shallow (`kd ⩽ π/10`), intermediate or deep (`kd ⩾ π`) for this wave, and gives the relative error of the crest speed in five simpler models: shallow water (see [Whitham1974](@cite), pp. 456–459), Korteweg–de Vries (see [Boussinesq1877](@cite), p. 360, and [Korteweg1895](@cite), p. 428), Serre–Green–Naghdi (see [Serre1953a](@cite), p. 860, [Su1969](@cite), p. 536, and [Green1976](@cite), p. 244), its improved-dispersion variant (see [Clamond2015c](@cite), pp. 249–251) and deep water. The product `kd` decides, so an ocean is shallow for a tsunami and deep for the wind waves above it. For a sine of length `λ` and height `H_w` from trough to crest, both in metres, write `wave_regime(2π/λ, d; amplitude = H_w/2)`.

[regime](@example)

Under each wave stand the models whose error is below one per cent. An amplitude adds the number of Ursell, `Ur = a/(k²d³)`, see [Ursell1953](@cite), pp. 685–687. A regular train of long waves with a small number is close to a sine. In the long-wave limit at `Ur = 1/3` the predicted second harmonic is a quarter of the wave, the expansion in powers of the amplitude fails, and the train needs a nonlinear model, see [Dean1991](@cite), pp. 303–304, Eqs. (11.39)–(11.43). The swell above comes close to that. Other books put the wavelength in place of `1/k`, which makes the number `4π²` times larger.

[Positive errors mean crests that run too fast. The shallow water equations fail first, then the equation of Korteweg and de Vries, then the equations of Serre, Green and Naghdi and last their improved form. The dotted lines mark an error of 2.5 per cent.](@drawing:limits)

[limits](@table)

The first four models hold below the depth in the table, the last one above it. The size of the first four errors grows steadily with `kd`, and the last one decays, as [errors-grow](@manual) proves. The page on [models](models.md) states the equations behind these speeds. The speed of the Korteweg–de Vries equation vanishes at `kd = √6`, close to 2.45, and shorter waves run backwards, a short-wave defect analysed in [Benjamin1972a](@cite), p. 56, Eq. (2.23).

For steep waves compare the height from trough to crest with `0.141063λ tanh(kd)`, an estimate whose form goes back to Miche in 1944, see [Holthuijsen2007](@cite), p. 189, Eq. (6.4.19). On 22 tabulated limiting waves reaching Stokes's 120° crest corner (see [Craik2005](@cite), p. 37, and [Williams1981](@cite), pp. 139–140 and 162–163), this estimate exceeds the computed height by up to [heightRule](@number) per cent. See [height](@manual).

A sea holds many waves, and its peak can mislead. In this example the equations of Serre, Green and Naghdi suit the highest wave and move the other one far too slowly.

[share](@example)

## How are very long and very short waves treated?

Put `x = kd` and `s = x/tanh x` with `s = 1` at zero. The relative error is the ratio of speeds minus one. The ratios for shallow water, Korteweg and de Vries and deep water are `√s`, `(1 − x²/6)√s` and `1/√tanh x`. For Serre and its improved form the ratio is `√(s R)` with b equal to zero and 1/15 respectively. Use `R = (1 + b x²)/(1 + (b + 1/3)x²)` up to one. Beyond one set `y = (1/x)/x` and use `R = (y + b)/(y + b + 1/3)` to avoid squaring x. At infinite depth, even for zero k, the five errors in table order are `+∞, −∞, −1, +∞, 0`. The calculation uses at least `Float64` before converting back. Subtracting one can erase a small error.

For a given amplitude put `A = a/d`. A zero ratio gives zero Ursell number. Otherwise divide A by x twice to avoid losing x² at small x. Zero k then gives infinity. See [ratio-limits](@manual) for the limits and [the sea test](solver.md) for a spectrum.

## Check numerical accuracy

Use positive depth, density and gravity. The frequency is zero at zero wavenumber. Both speeds there are `√(gd)`, infinite at infinite depth. Broadcast over a vector of magnitudes with a dotted call. Supply all physical inputs in the precision you need.

[errors](@table)

The three middle columns are peak relative errors against 256-bit arithmetic. The last counts zero or nonfinite results from evaluating the squared frequency directly, including the cubic term even at zero tension. See [digits](@manual) for the ranges and limitations. If the frequency overflows, call the speed functions directly. They can still give finite answers. Change [units](units.md) or start with higher precision if necessary.

[Each point gives the largest relative error in one band of binary exponents. The tested range differs between precisions.](@drawing:accuracy)

## Can a speed survive an infinite frequency?

[scaled](@table)

The first two columns are binary exponents in deep water with `g = ρ = 1`. The intermediate `q = σk²/ρ` overflows in `Float64` in every row. Compute `c² = (g + q)H` with `H = d tanh(x)/x` below one, d at zero and `tanh(x)/k` otherwise. If c² is nonfinite or any required positive intermediate drops below the normal range, align the exponents. With `E = e(σ) − e(ρ) + 2e(k)` take `e = max(e(g), E)`. Use `Q = (m(σ)/m(ρ))m(k)² 2^(E−e)` and `R = m(g) 2^(e(g)−e) + Q`. Without capillarity take `e = e(g)` and `Q = 0`.

Take `H = M 2^n` with `(M, n) = (m(d), e(d))` at zero, `(m(d) tanh(x)/x, e(d))` below one and `(tanh(x)/m(k), −e(k))` otherwise. Then split `e + n = 2j + b` with b zero or one. Multiply `√(2^b R M)` by the packet ratio above using capillary share `Q/R`, or by m(k) for frequency. Restore the power `2^j` for speeds or `2^(j+e(k))` for frequency last. See [scaled-speed](@manual).
