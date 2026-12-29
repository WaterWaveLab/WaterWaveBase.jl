<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Add a solver

Implement a standing wave with two amplitudes and test its motion, conserved quantities and reversal with WaterWaveTestSuite.

## Run the test

Follow the [installation steps](index.md) first. Start `julia --project=@WaterWaveLab` and run `using Pkg; Pkg.add("WaterWaveTestSuite")`. Start a fresh session in the same environment before running the example.

The state holds the cosine amplitudes of elevation and surface potential. For wavenumber one, gravity two and depth `log(3)/2`, they satisfy `a′ = b/2` and `b′ = −2a`. The program advances the exact rotation. The second argument of `evolve!` identifies the problem and the last is a duration. See [solver](@manual) for the checks.

[mode](@example)

## Adapt the example

Keep the argument order. Read with `energy(problem, state)`, advance with `evolve!(state, problem, duration)`. Make fresh arrays for every run. Define only quantities you can compute, and report only invariants the equation preserves. Unsupported operations generally throw [`NotImplementedError`](@ref). Use [`diagnostics`](@ref) for other measurements. For [`reverse_flow!`](@ref) change the sign of the velocity or of the potential. Mirror a wave that travels one way only (as in the Korteweg–de Vries equation of [Korteweg1895](@cite), p. 428) at the first point of its grid, which conjugates its Fourier coefficients, and conjugate a complex wave envelope itself (as in the nonlinear Schrödinger equations of [Zakharov1968](@cite), p. 192, and [Hasimoto1972](@cite), p. 807). See [reverse](@manual). Read [`capabilities`](@ref) before requiring reversal or conservation. Use the [solver report](https://waterwavelab.org/docs/WaterWaveTestSuite/reports.html) to decide which checks to require. For a nonlinear equation on a grid, with its checks and its price, follow [a first solver](https://waterwavelab.org/docs/WaterWaveBenchmarks/first-solver.html).

## Refuse a wave that does not fit

A model outside of its range gives smooth and wrong answers. Before the first step give [`check_regime`](@ref) the wavenumbers of the initial sea and the variance that each of them carries. It stops a sea with more than a tenth of its variance at a speed wrong by more than ten per cent, and otherwise warns if more than a tenth is wrong by more than 2.5 per cent. Let your users pass `regime_check = :strict`, `:warn` or `:off` through your solver, and keep the answer with the results. It holds this choice and the two shares of the variance, `warn_share` and `stop_share`.

The peak of the spectrum says too little. The equations of Serre, Green and Naghdi (see [Serre1953a](@cite), p. 860, and [Green1976](@cite), p. 244) carry a wind sea only up to `kd` = [serrePeak](@number) at its peak, because a tenth of its variance sits in much shorter waves. For equations that are not in the list pass a function of `kd` that returns the relative error of your speed. See [refuse](@manual) for the reasons and the limits of five models. The comparison `check_range` of WaterWaveTestSuite verifies both sides of the limit.

## Which waves count?

Ignore zero wavenumber and zero variance. For `ℓ = 1/40` and `1/10` compute `W(ℓ) = Σ vⱼ 1{|e(kⱼd)| > ℓ} / Σ vⱼ`, zero for an empty sea. A distinct cosine of amplitude a contributes `a²/2`. A share equal to a tenth passes. Strict mode refuses excess at the higher level. Warning mode reports either excess without refusing. Silent mode still evaluates both shares. A model that returns `NaN` on an active wave stops the check with an `ArgumentError`. If the sum overflows, the function scales the weights and adds again.

The message identifies the largest offending variance, keeping the first in a tie. It suggests other built-in models passing the tighter limit first, then the looser one if needed, then equations for any depth. A custom model leaves all five candidates available.

[seas](@table)

For a Pierson–Moskowitz sea (see [Holthuijsen2007](@cite), p. 158, Eq. (6.3.13)) the fraction below ω is `exp(−(5/4)(ωₚ/ω)⁴)`. A tenth lies above [upper](@number) times the peak frequency and a tenth below [lower](@number) times it. Use `r = (5/(4 ln(10/9)))^(1/4)` for long waves and `r = (5/(4 ln 10))^(1/4)` for deep water. For each limiting depth x solve `y tanh y = x tanh x / r²` for the peak `y = kₚd`. The table assumes the deep-water spectrum at all depths. It tests the initial sea only. See [shares](@manual).

## Exchange a state

Inspect [`HDF5_SCHEMA`](@ref) for uniform restart files, [`MULTIBLOCK_HDF5_SCHEMA`](@ref) for nested or adaptive multi-block HDF5 archives, [`CF_NETCDF_SCHEMA`](@ref) for coastal variable names, [`MESH_EXPORT_SCHEMA`](@ref) for closed surface meshes and [`VTU_SCHEMA`](@ref) for unstructured `.vtu` meshes. Compare the version with [`INTERCHANGE_SCHEMA_VERSION`](@ref). A solver still needs a reader and writer. Check the datum, units, coordinate order, representation, normalisation and time before comparing samples. Verify a crest location and a conserved integral after reading the file.

A domain type must have a nonempty intersection with `AbstractWaveDomain{D}` for the stated horizontal dimension. Inspect all flags in the record because the short display omits some. The default node, elevation and potential queries with two arguments ask the state alone. The default energy adds kinetic and potential energy. See [metadata](@manual).

All five formats of exchange use version `1.0.0`. The HDF5 root attributes are `schema_format`, `schema_version`, `library`, `domain_type`, `surface_representation` and `scalar_type`, with groups `domain`, `state`, `diagnostics` and `gauges`. Multi-block HDF5 adds `block_count` and `level_count` at the root, stores per-block `geometry` and `state` under `blocks` with block attributes `block_id`, `level`, `parent_id`, `refinement_ratio`, `ghost_width` and `unstructured`, and records neighbour links under `connectivity`. For CF-1.11 use `time`, `sea_surface_height_above_datum`, `sea_floor_depth_below_datum`, `eastward_sea_water_velocity`, `northward_sea_water_velocity` and `water_depth` for time, elevation, depth, east and north velocities and inundation depth. The surface mesh check accepts `:ply` and `:obj`, requiring `position` and `normal` with the vertical axis upwards and allowing `phi`, `speed`, `curvature` and `pressure`. For unstructured `.vtu` grids (VTK's unstructured-grid data model, see [Schroeder2000](@cite), p. 25, in VTK XML format version `2.2`), [`is_supported_vtu_cell`](@ref) and [`vtu_cell_code`](@ref) cover linear (`:vertex` through `:pyramid`), quadratic (`:quadratic_edge` through `:quadratic_hexahedron`) and arbitrary-order Lagrange elements (`:lagrange_curve` through `:lagrange_hexahedron`), requiring `points`, `connectivity`, `offsets` and `types` with the vertical axis upwards. See [schema](@manual).
