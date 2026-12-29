<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Shoaling a swell from ocean to beach

Invert a buoy period into wavelengths and packet speeds across changing depth, rescale cleanly for a nondimensional solver, and catch the surface-tension density trap.

## The decision and hand prediction

A coastal buoy in 200 m of seawater records a 12 s swell travelling shoreward across 40 m, 15 m and 2 m depths. Before running a solver or forecasting arrival times, you need the exact wavelength, crest speed and packet speed at every depth, plus a safe way to carry both ocean swells and centimetre laboratory ripples into dimensionless units.

In deep water at `T = 12 s` (`ω = 2π / 12 ≈ 0.5236 rad/s`), linear water-wave theory (going back to Laplace, Poisson and Airy, see [Craik2004](@cite), pp. 3, 6 and 19, and [Whitham1974](@cite), pp. 403–405) predicts `λ_∞ = g T² / (2π) ≈ 224.8 m`, crest speed `c_∞ = g T / (2π) ≈ 18.73 m/s` and packet speed `c_{g,∞} = c_∞ / 2 ≈ 9.37 m/s`, using the deep-water criterion `kd ⩾ π` of [Dean1991](@cite), p. 64. Intuition suggests that both crest speed and packet speed decrease steadily as the water gets shallower; we will test that assumption right away. All five steps below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_shoaling.jl`).

## Step 1: Invert the deep-water buoy record

Construct a spherical [`CoastalGridDomain`](@ref) to carry the coastal metadata and default seawater constants (`standard_gravity` and `seawater_density`), invert the 12 s period at `d = 200 m` with [`wavenumber`](@ref), and confirm [`linear_dispersion`](@ref), [`phase_speed`](@ref) and [`group_speed`](@ref) match the deep-water hand prediction. See [linear](@manual) and [bracket](@manual) for the dispersion relation and bracketing proof.

[tut_shoaling-1](@example)

[Left: vertical coastal shelf section showing a 12 s swell shortening from 200 m to 2 m depth across the four stations. Right: linear shoaling amplitude factor showing the outer-shelf dip near 35 m where the packet speed peaks before nearshore amplification.](@drawing:tut_shoaling_schematic)

## Step 2: Watch the packet speed rise before it falls

Hold the angular frequency fixed and sweep the depth from `200 m` down to `2 m`. Although the wavelength and crest speed decrease monotonically as the swell feels the bottom, the packet speed rises by nearly 20 per cent at `d = 40 m` (`11.205 m/s` versus `9.367 m/s` offshore) before slowing in shallow water, following the exact finite-depth group-velocity relation of [Lannes2013](@cite), pp. 15 and 22, and explaining why linear shoaling initially lowers wave height on the outer shelf. At `d = 15 m`, the naive shallow-water estimate `T √(g d)` overpredicts the wavelength by 7.5 per cent. See [bounds](@manual) for the exact behaviour of `c_g / c`.

[tut_shoaling-2](@example)

[Left: crest speed, packet speed and shallow-water speed of a 12 s swell shoaling from 250 m to 1 m depth, showing the intermediate-water group-speed peak near 40 m. Right: relative wavelength errors of shallow-water and deep-water approximations across the shelf, with the shaded ±5 per cent accuracy band.](@drawing:tut_shoaling)

[Animated wave packet of a 12 s swell shoaling from 200 m down to 2 m depth: the dashed envelope accelerates through the outer-shelf group-speed peak near 40 m while individual crests race through the group and compress in wavelength.](@animation:tut_shoaling_anim)

## Step 3: Break one assumption with a capillary ripple

Switch to a `1 cm` fresh-water laboratory ripple (`d = 5 cm`, `surface_tension = water_surface_tension()`), where capillary restoring forces enter through `σ k³ / ρ` as first studied by Thomson in 1871 (see [Craik2005](@cite), p. 36, and [Whitham1974](@cite), p. 403, Eq. (12.1)). Calling [`linear_dispersion`](@ref) with surface tension and no `density` throws an `ArgumentError` on purpose so SI units cannot silently mix with unit density. Passing `density = 1.0` alongside SI `σ = 0.0728 N/m` inflates `σ / ρ` by a factor of 1000 and multiplies the angular frequency by `27.3×`. See [minima](@manual) for gravity–capillary dispersion.

[tut_shoaling-3](@example)

## Step 4: Rescale cleanly to dimensionless solver units

Choose depth scale `L₀ = d`, speed scale `U₀ = √(g d)` and inverse Bond number `B = σ / (ρ U₀² L₀)` (compare the two-scale nondimensionalisation of [Lannes2013](@cite), p. 13, Eq. (1.17)), then build a nondimensional [`PeriodicBoxDomain`](@ref) with `g' = 1` and `ρ' = 1`. Multiplying the dimensionless group speed by `U₀` reproduces the SI group speed to machine precision. See [scales](@manual) and [input-scale](@manual).

[tut_shoaling-4](@example)

[Left: angular frequency of fresh-water waves on 5 cm depth contrasting exact SI density against gravity-only dispersion and the 27.3-fold frequency inflation caused by passing unit density with SI surface tension. Right: dimensionless group-speed curves confirming exact Bond-number collapse of the 1 cm ripple.](@drawing:tut_shoaling_capillary)

## Step 5: Boundary check and real-record checklist

Verify the `k = 0` limits (`√(g d)` at finite depth, `Inf` in deep water) and confirm [`wavenumber`](@ref) inversion round-trips cleanly across `Float32`, `Float64` and `BigFloat`. Before applying these calls to a real field or flume dataset, verify four checks: keep `d`, `g`, `ρ`, `σ` and `k` in one consistent unit system; convert spherical longitudes and latitudes in degrees to metres before computing wavenumbers; always pass `density` whenever `surface_tension > 0`; and inspect `c_g / c` rather than assuming shallow or deep limits on an intermediate shelf. Download the underlying curve data in [Shoaling sweep CSV](@data:tut_shoaling).

[tut_shoaling-5](@example)
