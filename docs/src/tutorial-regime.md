<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Choosing a model for a realistic sea

Test a broadband coastal wind sea against five dispersive wave models, discover why a peak-wave check hides tail failures, and wire quantitative regime guardrails into a solver.

## The decision and hand prediction

A coastal buoy in `d = 10 m` depth measures a wind sea with peak period `T_p = 7 s` and significant wave height `H_s = 1.6 m`. You want to pick the simplest long-wave model that propagates the whole sea accurately without paying for full Euler equations.

At the spectral peak, `ω_p² d / g ≈ 0.822` yields `k_p d ≈ 1.05`, placing the wave in intermediate water under the depth criteria of [Dean1991](@cite), p. 64. Because the one-per-cent speed-error boundary of the Serre–Green–Naghdi equations (derived in [Serre1953a](@cite), p. 860, [Su1969](@cite), p. 536, and [Green1976](@cite), p. 244) sits at `kd = 1.085` (see [limits-table](@manual)), a peak-only check predicts that `:serre` will keep speed errors below one per cent. All five steps below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_regime.jl`).

## Step 1: The peak-wave illusion

Invert the peak period at `d = 10 m` and inspect [`wave_regime`](@ref) with amplitude `H_s / 2 = 0.8 m`, which also computes the parameter `Ur = a / (k² d³)` of [Ursell1953](@cite), pp. 685–687. At the peak alone, `:serre` has a relative speed error of `−0.90%`, while `:hydrostatic` (`+16.2%`, see [Whitham1974](@cite), pp. 456–459) and `:deep` (`+13.1%`) fail immediately. See [regime](@manual) and [errors-grow](@manual).

[tut_regime-1](@example)

## Step 2: Break the shortcut with the full spectrum

Real wind seas carry substantial variance above the peak frequency. Build an 80-mode discrete Pierson–Moskowitz spectrum (see [Holthuijsen2007](@cite), p. 158, Eq. (6.3.13)) from `0.5 ω_p` to `4.0 ω_p` mapped to wavenumbers in `10 m` depth and pass it to [`check_regime`](@ref) for `:serre`. Strict mode immediately throws [`RegimeValidityError`](@ref): 11.7 per cent of the sea variance travels at a speed wrong by more than 10 per cent, and the message recommends `:improved_serre`, the improved-dispersion Serre–Green–Naghdi system of [Clamond2015c](@cite), pp. 249–251. See [refuse](@manual) and [shares](@manual).

[tut_regime-2](@example)

[Animated evolution of the 80-mode 7 s Pierson–Moskowitz coastal sea in 10 m depth comparing exact linear Airy propagation against classical Serre–Green–Naghdi (which develops visible phase lag in the high-wavenumber tail) and improved Serre–Green–Naghdi.](@animation:tut_regime_anim)

## Step 3: Compare the full hierarchy and recover cleanly

Query [`check_regime`](@ref) with `regime_check = :off` across all five built-in models to inspect both the warning share (`> 2.5%` speed error) and refusal share (`> 10%` speed error), then confirm that `:improved_serre` passes strict mode cleanly with `2.8%` refusal share.

[tut_regime-3](@example)

[Left: 7 s Pierson–Moskowitz variance spectrum in 10 m water shaded by Serre–Green–Naghdi speed error, showing the peak inside the safe band while 11.7 per cent of variance falls in the refused tail. Right: warning and refusal shares across all five built-in models and custom BBM against the 10 per cent threshold.](@drawing:tut_regime)

## Step 4: Plug in a custom dispersion curve and check steepness

Any solver with its own dispersion relation can pass a custom relative-error function `e(kd)` directly into [`check_regime`](@ref). Testing the regularized Benjamin–Bona–Mahony (BBM) model (`c / c₀ = 1 / (1 + (kd)² / 6)`, introduced for undular bores in [Peregrine1966](@cite), p. 322, Eq. (3), and analysed with its bounded dispersion in [Benjamin1972a](@cite), pp. 48, 54 and 57, Eqs. (1.2), (2.19) and (2.25)) nearly halves the bad tail of the unidirectional long-wave equation of [Korteweg1895](@cite), p. 428 (`26.9%` refusal and `63.5%` warning versus `51.7%` and `92.6%`), yet still exceeds 10 per cent on this sea. Because linear speed checks do not guard breaking or overturning, also check Miche's wave-height limit (`6.60 m`, see [Holthuijsen2007](@cite), p. 189, Eq. (6.4.19), [Williams1981](@cite), pp. 140 and 162–163, and [height](@manual)) and note that a multi-valued crest requires [`ParametricSurface`](@ref) on a [`BoundedBasinDomain`](@ref) rather than a graph (where `surface_elevation` raises [`OverturningSurfaceError`](@ref)).

[tut_regime-4](@example)

[Left: linear phase-speed ratios across relative depth comparing exact Airy dispersion against improved Serre, classical Serre, custom BBM, and KdV inside the ±10 per cent guard band. Right: single-valued GraphSurface compared with an overturning ParametricSurface whose folded overhang raises OverturningSurfaceError.](@drawing:tut_regime_surfaces)

## Step 5: Boundary check and real-sea checklist

Confirm that prepending a large `k = 0` mean offset leaves `(warn_share, stop_share)` bit-for-bit invariant, and test a bimodal sea (equal variance in `7 s` swell and `2.5 s` local chop in `10 m` water) to verify that `:improved_serre` refuses it and advises full-depth equations. Before running a real coastal simulation, verify four checks: supply the full discrete variance spectrum rather than a single peak wavenumber; inspect `ursell` and Miche steepness alongside linear speed errors; switch to a parametric surface model before crests fold; and record the named tuple returned by `check_regime` in your solver diagnostics. Download the plotted spectrum and model shares in [Regime tutorial CSV](@data:tut_regime).

[tut_regime-5](@example)
