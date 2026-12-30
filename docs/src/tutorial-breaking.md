<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: When should a solver start dissipating energy?

A front steepens on a beach. Its slope already signals breaking while the water still rises too slowly to pass the rate test. Decide when to start the event clock, then change the detector without changing the solver.

## The decision and hand prediction

Run the five steps in one Julia session, starting as on [the first page](index.md). The complete script is `docs/examples/tut_breaking.jl`. See [tutorial-breaking](@manual) for both prescribed records. The first represents a focusing gravity wave in deep or intermediate water. The second lets us compare decisions on a beach. All distances are in metres and times in seconds.

For the first record, a particle moves at `4` m/s while the crest slows to the same speed at time zero. One second earlier, the ratio `4/4.65 ≈ 0.860` already exceeds `0.855`. Predict which quarter-second sample first raises the flag.

## Step 1. Catch the crest before the speeds agree

Use the instantaneous crest speed measured in the same frame as the water velocity, following [Banner2014](@cite). The strict surface test `Bₓ = uₓ/cₓ > 0.855` uses the midpoint of the band in [Barthelemy2018](@cite), pp. 475–476 and 483. See [breaking-crest](@manual) for the flux reduction. Below the surface, excess pressure `p = 100` Pa and energy density `E = 1000` J/m³ multiply the ratio by `1.1`. A transverse velocity changes the norm while leaving the projection along the crest velocity unchanged.

[tut_breaking-1](@example)

The first flagged sample leads speed equality by one fifth of this five-second period. That interval depends on the record and sampling. Speed equality alone cannot establish visible overturning.

[The first sample above the crest limit precedes speed equality by one second. On the beach the rise crosses the Breaking Celerity Index for a reference velocity of +0.6 m/s and stays below it for −0.6 m/s.](@drawing:tut_breaking)

## Step 2. Reverse the current on a shoaling beach

Prescribe a pulse `η = A exp(−q²/2)`, where `q = (x − X)/w` and the still-water depth is `d = 2.3 − x/10`. The code gives the crest position `X`, speed `c`, amplitude `A` and width `w` at intervals of `0.05` s. Evaluate the fixed-gauge derivative at the steepest front point `x = X + w`. Differentiating before substituting that position gives `η_t = exp(−1/2) [0.1 + A(c − 0.18)/w]`. Following the moving point while differentiating would miss most of the rise.

The Breaking Celerity Index of [DAlessandro2008](@cite), pp. 1177–1178, is `BCI = (√(g H) − u_α)/1.47`. Use total depth `H = d + η` here and still-water depth `d` for the equivalent slope `tan φ_b = BCI/√(g d)`. See [breaking-bci](@manual). Hold the wave fixed while reversing the reference velocity. The opposing current raises the threshold by `1.2/1.47` m/s.

[tut_breaking-2](@example)

[The circle follows the crest and the square follows the steepest front. The red segment marks active cells on the forward face. The curves track the crest ratio, rise divided by the following-current BCI and the ageing rate coefficient.](@animation:tut_breaking_anim)

The beach record assigns the crest a horizontal particle speed `u = 2` m/s, separate from the reference velocity `ref` at the front. Its red mask uses the slope or signed rate at each forward cell, sharing one event clock. The prescribed pulse compares the tests under controlled inputs. It does not solve the free-surface equations or validate the deep-water threshold on a beach.

## Step 3. Start the clock only after detection

Try the initial rate test alone. Every sample falls short of `0.65 √(g H)`. The slope first reaches `0.35` at `1.55` s, so start the clock there. At each subsequent sample, [`KazoleaRicchiutoCriterion`](@ref) uses the elapsed age and current depth. The rate coefficient falls toward `0.15` over `5 √(H/g)`. Equality counts for both tests.

The slope and rate tests follow [Kazolea2018a](@cite), p. 20, and [Kazolea2024](@cite), Section 2.4. Pass `abs(η_t)` to reproduce their two-sided rate convention. The transition of [Kennedy2000](@cite), p. 40, uses still-water depth. Here the clock uses total depth as derived in [breaking-age](@manual).

[tut_breaking-3](@example)

[The falling limit meets the scaled rise after the slope has started the clock. The bars mark the active samples for slope, tracked rate, crest ratio and following-current BCI.](@drawing:tut_breaking_criteria)

For each grouped zone, [`zone_froude`](@ref) compares the largest and smallest total depths. The example retains a candidate for a turbulent roller when `Fr ⩾ 1.3` and sets aside the weak, nearly uniform front. This cutoff is a solver choice. The optional `froude_onset` in the detector adds a trigger and cannot veto a flag. See [breaking-froude](@manual).

## Step 4. Swap detectors in one solver

Wrap an [`AbstractBreakingCriterion`](@ref) in an [`AbstractBreakingModel`](@ref). The solver returns the closure through [`breaking_model`](@ref). The query [`breaking_criterion`](@ref) retrieves its rule. Extend [`breaking_onset`](@ref) on the closure and select each rule’s inputs by dispatch.

To compare first detections, start each sample at age zero. For continuation, pass the tracked age through `options`. At `2.60` s the rate qualifies against the falling limit while `η_t/BCI ≈ 0.69` still falls short of one. The two ratios test different thresholds. The example assigns a one per cent loss fraction to flagged samples solely to test the connection. A physical closure must supply its own dissipation law, as in [breaking-closure](@manual).

[tut_breaking-4](@example)

The three precisions agree. With the first row at time zero, sample `i` occurs at `(i − 1)/20` seconds. The crest test first passes at `3.35` s, the BCI at `3.75` s and the slope at `1.55` s.

## Step 5. Reject bad data and check a field

The plotted front stays steep until the final frame. Test a fading front separately at unit depth and gravity. At slope `0.2` only the rate can qualify. A rise of `0.4` sustains the tracked event, `0.1` fails and `0.4` cannot start a fresh front. The solver decides when to retire an event. Reset its clock for the next front.

Try a stationary crest, negative age, a dry cell and incompatible axes. Then evaluate one transect and a two-column field. Each row samples one time on the moving transect. The columns share the same wave with opposite reference velocities. Read the named `breaking` mask in the original order.

[tut_breaking-5](@example)

Before enabling breaking in a solver, check four things. First, match units, velocity frames and the sign of the rate. Second, exclude dry cells and distinguish total from still-water depth. Third, verify the equality rules and reset age for each new front. Fourth, compare scalar and field masks, then check the energy removed by the chosen closure independently.

Download the [beach record and flags](@data:tut_breaking) to replay all 81 samples. The [breaking guide](breaking.md) lists the inputs and returned diagnostics.
