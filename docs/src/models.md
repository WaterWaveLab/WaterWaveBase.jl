<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Compare seven descriptions of the same wave, what each of them neglects, what it keeps constant and where its speed goes wrong.

The first two hold on water of any depth, the next four are made for long waves and the last one for deep water. For a low wave on still water the product `kd` decides between them, as [linear waves](waves.md) explain. The table below judges the height of a crest. Judge steepness and current apart. Units are metres, seconds and kilograms. A subscript `x` or `t` is a derivative. Integrals run over one period, or over the whole line for a single wave. The excess volume is `∫ η dx`, the water above the still surface less the water missing below it. The energies and momenta of the models for long waves are divided by the density and count one metre of crest. See [models](@manual) for the derivations and the proofs.

[On the left one side of four solitary waves half as high as the water is deep, the computed Euler wave and those of three models of long waves. On the right the front of a long wave in the shallow water equations, for an observer who moves at the speed √(gd). It ends as a wall.](@drawing:crests)

## When does the front turn vertical?

Take `g = d = 1` and `A = 0.3 exp(−(ξ/10)²)`. The depth that starts at ξ moves at `c = 3√(1+A) − 2`. In the moving frame its position is `ξ + (c−1)t`. Its derivative in ξ first vanishes at `1/max(−c′)`. Sampling `−c′ = 0.03ξ A/√(1+A)` from zero to 30 in steps of 0.001 gives an upper estimate of [frontTime](@number) rounded to one decimal place.

## Judge the height

A solitary wave shows how high a crest a model can carry. The table compares the waves of three models with the computed Euler wave of the same height. The errors of the speed and of the width at half the height are in per cent, positive when the wave of the model is too fast or too wide. The improved equations share the speed of Serre, Green and Naghdi. The last column gives the horizontal velocity of the water at the crest divided by that at the bed, which these models take as one.

[heights](@table)

The Euler waves use a variant of the conformal Babenko-equation method of [Clamond2013](@cite), p. 36. The highest solitary wave ends in Stokes's 120° crest corner (see [Craik2005](@cite), p. 37) at `a = 0.833d`, and the highest train in deep water measures `0.141λ` from trough to crest, see [Williams1981](@cite), pp. 139–140 and 155. The models do not know this limit and carry higher ones, so compare your highest crest with the depth. See [heights](@manual).

## How is the Euler wave computed?

Take `g = d = 1`. On `0 ⩽ ξ ⩽ L = 25/√(3a)` use 700 intervals and cosine modes `kₘ = mπ/L`. With endpoint weights one half and other weights one the coefficients are `bₘ = (2wₘ/700) Σ wⱼ ηⱼ cos(mπj/700)`. The multiplier C is `kₘ coth kₘ` with mean value one. Solve `Aη = N(η)` for `A = c²C − I` and `N = η Cη + C(η²)/2`. Start at `a sech²(√(3a) ξ/2)`. With the weighted sums form `S = ⟨η, Aη⟩/⟨η, N⟩` and update to `S² A⁻¹N` until the largest change is below `10⁻¹⁴`, applying Petviashvili's stabilizing-factor iteration analysed in [Pelinovsky2004](@cite), p. 1111, Eqs. (1.8)–(1.9). The normalisation removes a pure scaling error. The formulation in [Clamond2013](@cite), p. 36, Eqs. (2.6) and (3.2), first applies `C⁻¹` to both sides, which changes S.

Start the secant search for `η(0) − a = 0` at `√(1+a)` and then 0.01 lower. Reuse each profile. Require a crest error at most `10⁻¹²`. See [crest-search](@manual).

## How are widths and velocities measured?

Bisect the falling cosine series at half height and convert to `x = (1+b₀)ξ + Σ bₘ coth(kₘ) sin(kₘξ)` over positive modes. Under the crest the laboratory velocity is `c(1 − 1/x_ξ)`, where the derivative `x_ξ = ∂x/∂ξ` is `1 + (Cη)(0)` at the surface and `1 + b₀ + Σ bₘ kₘ/sinh(kₘ)` at the bed. See [crest-width](@manual).

Put `η = a sech² s`. Half height gives `s = ln(1+√2)`. The half-width is `2s/√(3a)` for Korteweg and de Vries (see [Korteweg1895](@cite), p. 429, Eq. (17)) and `2s√((1+a)/(3a))` for Serre, Green and Naghdi (see [Serre1953a](@cite), pp. 861–864, and [Carter2011](@cite), p. 261, Eq. (9)). For the improved model of [Clamond2015c](@cite), pp. 250–252, Eqs. (47)–(50), integrate `2√((6(1+a) − (1 + a sech² t)³)/(15a))` from zero to s by Simpson’s rule with 400 panels. The smooth-crest formula requires `a < √6 − 1`.

[refine](@table)

The columns count speed changes and final profile updates, then give the maximum nodal residual and two absolute changes in half-width. For Euler enlarge L by a quarter and use 1050 intervals. For the improved model double the panel count at 256 bits. The residual alone misses errors from a short domain or folded harmonics. See [crest-accuracy](@manual).

## Can a Fourier projection change the energy?

Write Π for projection onto the mean and first harmonic. For the equations of Serre, Green and Naghdi (see [Serre1953a](@cite), p. 860, and [Green1976](@cite), p. 244) with `d = g = 1`, take `H = 1 + cos(x)/2` and `u = cos x + sin(x)/3`. Advancing `G = Π(Hu − (H³uₓ)ₓ/3)` with the projected flux `Π(uG + H²/2 − 2H³uₓ²/3)` changes the mean energy at rate `−49/648` even with exact products. Reversing the velocity reverses the sign. See [grid-energy](@manual).

## Compare the equations

The list runs from the full equations to their simplest limits. Each entry gives the equation with its symbols, what it assumes, the waves it suits, what it conserves, an exact solution, its source and the call.

[surface](@model)

[small](@model)

[shallow](@model)

[kdv](@model)

[serre](@model)

[improved-serre](@model)

[deep](@model)
