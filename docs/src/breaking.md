<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When does a wave start breaking?

Choose a test from the quantities you can measure. A tracked crest gives a velocity ratio, a shallow front gives a rise-rate threshold, and a breaking zone can retain its age.

Follow the [illustrated breaking tutorial](tutorial-breaking.md) to compare all three criteria on a shoaling beach and watch the active cells move with the front.

## Try a slowing crest and an ageing front

Start with unit gravity and unit total depth in scaled units. Keep the water velocity fixed while slowing the crest. A rise rate of `0.65` starts an event. The next two samples of `0.4` keep the flag on at ages `2.5` and `5`. Reset the age for a new front and that same rate falls short. See [breaking-example](@manual).

[breaking](@example)

[At left, slowing the crest from 1 to 0.9 raises the flux ratio through the shaded band. At right, a rise rate of 0.4 meets the falling limit at scaled age 2.5 for a previously detected event. Equality triggers the rate test only.](@drawing:breaking)

The [data behind the figure](@data:breaking) contain both curves and limits. The calls to [`breaking_onset`](@ref) accept scalars or arrays with identical axes. Each numeric result uses the promoted precision of the criterion and the inputs. A grid returns one array per diagnostic. Scalar inputs apply at every cell. A horizontal pair is a tuple of two components, each of which may itself be a field. Invalid physical inputs raise `ArgumentError` and mismatched axes raise `DimensionMismatch`.

## Track the crest

Use [`BarthelemyBannerCriterion`](@ref) with horizontal water and crest velocities `u` and `c` in m/s in the same frame. The instantaneous crest can slow near focus, as measured in [Banner2014](@cite). On the free surface the signed index is `u/c`. The flag requires `index > threshold`, with default `0.855` at the midpoint of the observed band in [Barthelemy2018](@cite), pp. 473–476. The margin is the index minus the threshold.

For two horizontal components the default is `(u⋅c)/(c⋅c)`. Select `projection = :norm` to count transverse motion through `‖u‖/‖c‖`. Below the surface give both excess pressure `p` and positive energy density `E` in Pa. Multiply the signed ratio by `1 + p/E` or the norm ratio by its absolute value. A stationary crest has no defined ratio. See [breaking-crest](@manual).

## Measure a shallow front

Use [`DAlessandroCriterion`](@ref) with the signed elevation rate `η_t` and reference velocity `u_ref` in m/s, positive total depth `H = d + η` in m and gravity `g > 0` in m/s². In [DAlessandro2008](@cite), p. 1177, the horizontal reference velocity is taken at `z = −0.531 d` relative to still water. The flag requires `η_t > bci`, where `bci = (√(g H) − u_ref)/ctfn` and the critical relative trough Froude number defaults to `1.47`. Supply `depth = d` for the equivalent slope `bci/√(g d)`, using the positive still-water depth. Otherwise the slope is `nothing`. See [breaking-bci](@manual) for the translating-front assumption behind formulas (14)–(15).

For a dimensional check, take a rise rate of `2.1` m/s and a reference velocity of `0.9` m/s in `1.5` m of water. Keep the still-water depth of `1.25` m separate.

[breaking_front](@example)

## Follow a breaking zone

Use [`KazoleaRicchiutoCriterion`](@ref) with a nonnegative slope magnitude and the same rate, depth and gravity units. The default slope threshold is `0.35`, a tangent. The signed rate tests a rising front. Pass `abs(η_t)` for the two-sided test of [Kazolea2018a](@cite), Section 4, and [Kazolea2024](@cite), Section 2.4.

With a known depth, a gauge record alone lets you check the rate threshold. Set `age = 0` for a new front. Give elapsed seconds for an existing event. At fixed depth, the rate threshold falls linearly from `0.65 √(g H)` to `0.15 √(g H)` over `5 √(H/g)` seconds and stays there. This uses the transition in [Kennedy2000](@cite), Eq. (13), with total depth replacing still-water depth. See [breaking-age](@manual).

For a grouped zone, [`zone_froude`](@ref) takes the largest and smallest total depths. Their ratio `r ⩾ 1` gives `Fr² = r(r + 1)/2` as in [Kazolea2018a](@cite), p. 20. Set a finite `froude_onset` and supply `froude` to enable this optional third test. Any one of the three tests suffices and all three include equality. See [breaking-froude](@manual).

## Attach a solver closure

A wave problem returns `nothing` from [`breaking_model`](@ref) by default. Define a subtype of [`AbstractBreakingModel`](@ref) and extend [`breaking_criterion`](@ref) to return its [`AbstractBreakingCriterion`](@ref). Define `WaterWaveBase.breaking_onset` on the closure to obtain fields, test the criterion and compute dissipation. The solver owns the event clock, fluxes and transported fields. See [breaking-closure](@manual) for eddy viscosity and the enstrophy balance of [Kazakova2019](@cite), Eqs. (3.62), (5.1) and (5.12).

At the threshold, the rate test passes while the viscosity ramp in [Kennedy2000](@cite), Eqs. (11)–(12), still vanishes. The following scalar example uses the default positive rate limits and a unit mixing coefficient. The returned viscosity has units of m²/s for SI inputs.

[breaking_solver](@example)

## Criteria and zone depth

```@docs
AbstractBreakingCriterion
BarthelemyBannerCriterion
DAlessandroCriterion
KazoleaRicchiutoCriterion
zone_froude
```

## Solver queries and onset

```@docs
AbstractBreakingModel
breaking_model
breaking_criterion
breaking_onset
```
