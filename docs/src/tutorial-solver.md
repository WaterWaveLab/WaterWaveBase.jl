<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Building a symmetric, differentiable solver

Implement a periodic wave-envelope solver on `WaterWaveBase`, verify Lie and reversing symmetries, catch a complex adjoint bug via inner-product pairing, reverse 64 steps in 4 checkpoints, and check export schemas.

## The decision and hand prediction

You are writing a 1D periodic focusing wave-envelope solver `du_j/dt = i [(u_{j+1} − 2 u_j + u_{j−1}) / h² + γ |u_j|² u_j]` (`N = 16`, [`EnvelopeSurface`](@ref)), a discrete counterpart of the cubic nonlinear Schrödinger envelope equation derived for deep and finite-depth water waves in [Zakharov1968](@cite), p. 192, Eqs. (2.8)–(2.9), and [Hasimoto1972](@cite), p. 807, Eq. (4.5), and want it to plug straight into continuation, stability, adjoint inversion and export tools across WaterWaveLab.

Before running a single line of code, three exact checks are fixed by theory. First, phase rotation `u ↦ exp(i θ) u` with generator `T(u) = i u` commutes with `F`, so Goldstone equivariance `J(u)(i u) = i F(u)` must hold identically (see [Budanur2015](@cite), [Beyn2014a](@cite), pp. 106–107 and 114–115, and [goldstone](@manual)). Second, time reversal `R u = conj(u)` satisfies `F(R u) = −R F(u)`. Third, reversing `m = 64` steps in `s = 4` checkpoint slots satisfies `β(4, 3) = 35 < 64 ⩽ 70 = β(4, 4)`, so optimal binomial checkpointing (see [Griewank2000](@cite), pp. 19–35, and [Griewank2003](@cite), pp. 350–359) predicts `t = 4` repetitions and `p(64, 4) = 4 × 64 − β(5, 3) = 200` unrecorded forward steps (see [binomial-optimal](@manual)). All five steps below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_solver.jl`).

## Step 1: Declare domain, surface, capabilities and symmetries

Subtype [`AbstractWaveProblem`](@ref) and [`AbstractWaveState`](@ref) over [`PeriodicBoxDomain`](@ref), declare [`EnvelopeSurface`](@ref) and [`SolverCapabilities`](@ref), and expose [`PhaseRotation`](@ref), [`SpatialReflection`](@ref) (mapping `x_j ↦ −x_j mod 2π` via `circshift(reverse(u), 1)` so even cosines stay fixed) and [`TimeReversal`](@ref) via [`symmetries`](@ref), [`apply_symmetry`](@ref) and [`symmetry_generator`](@ref). Verify the symmetry traits and both discrete equivariance identities to machine precision. See [solver](@manual) and [symmetries](@manual).

[tut_solver-1](@example)

[Three discrete symmetries of the 16-site focusing envelope lattice: phase rotation with tangent Goldstone arrows in the complex plane, spatial reflection about the origin, and complex-conjugate time reversal.](@drawing:tut_solver_symmetries)

## Step 2: Implement matrix-free Jacobian and real-paired adjoint

Because `|u|² u` depends on `conj(u)`, the directional Fréchet derivative is real-linear: `J(u) v = i (Δ_h v + γ (2 |u|² v + u² conj(v)))`. Under the real Hilbert pairing `⟨a, b⟩_ℝ = Re ∑ conj(a_j) b_j`, its exact adjoint is `J(u)* w = −i Δ_h w + i γ (−2 |u|² w + u² conj(w))`. Implement [`jacobian_action`](@ref) and [`adjoint_action`](@ref) and verify both Goldstone equivariance and the pairing identity to `10⁻¹⁴`. See [operators](@manual).

[tut_solver-2](@example)

## Step 3: Break the adjoint with a holomorphic shortcut

A frequent mistake in complex wave-envelope codes is differentiating `|u|² u` as if it were holomorphic (`3 |u|² v`), dropping the `u² conj(v)` term. Running the exact same pairing and Goldstone checks exposes an `O(1)` error immediately (`2.36` in pairing and `0.61` in Goldstone). Calling an unimplemented verb such as [`dirichlet_neumann`](@ref) on this envelope solver raises [`NotImplementedError`](@ref) with a clear remedy.

[tut_solver-3](@example)

## Step 4: Recover with polarization and 4-slot checkpointed adjoint

Implement [`taylor_jet`](@ref) through cubic order (supporting asymptotic numerical path following as reviewed in [Najah1998](@cite), pp. 31–33) and verify bilinear polarization `D²F(u)[v, w] = (F₂(v + w) − F₂(v − w)) / 2` (see [polarization](@manual)). Then execute [`CheckpointingPlan`](@ref)`(64, 4)` and [`checkpoint_schedule`](@ref) (following the Revolve split rule of [Griewank2000](@cite), p. 34) on an explicit Euler step (used here solely as a simple discrete propagator for the gradient check, while the semidiscrete lattice itself conserves energy) to compute the exact gradient of a 64-step trajectory using only 4 stored fields (`200` extra forward steps, `29` writes, `63` restores) and confirm agreement with central finite differences below `10⁻⁹`.

[tut_solver-4](@example)

[Left: finite-difference directional-derivative verification V-curve over 64 steps with 4 checkpoints, separating the exact real-paired adjoint from the broken holomorphic derivative. Right: optimal recomputation factor against checkpoint count for 10,000 steps, highlighting the logarithmic knee at 14 slots.](@drawing:tut_solver)

[Animated 64-step, 4-slot Griewank–Walther binomial checkpointing sweep on the focusing discrete NLS lattice, showing forward envelope recomputation, checkpoint storage and restoration across the four slots, and backward adjoint sensitivity propagation.](@animation:tut_solver_anim)

## Step 5: Memory–time frontier, export schemas and checklist

Sweep [`CheckpointingPlan`](@ref)`(10_000, s)` across `s = 2, 4, 8, 14, 32` to see recomputation plunge from `93.3×` at `s = 2` to `4.61×` at the logarithmic knee `s = ⌈log₂ m⌉ = 14` (see [Griewank2003](@cite), pp. 351 and 358), and validate the standardized restart and mesh metadata ([`INTERCHANGE_SCHEMA_VERSION`](@ref), [`HDF5_SCHEMA`](@ref), [`CF_NETCDF_SCHEMA`](@ref), [`is_supported_mesh_format`](@ref), [`is_supported_vtu_cell`](@ref) and [`vtu_cell_code`](@ref), built on VTK's unstructured-grid data model in [Schroeder2000](@cite), p. 25, see [schema](@manual)). Before releasing a solver, verify four checks: keep every symmetry and operator non-mutating; pass both the inner-product pairing test and a finite-difference V-curve before trusting checkpointed gradients; qualify every interface method with `WaterWaveBase.`; and record schema versions and units in every exported file. Download the V-curve and Pareto table in [Solver and adjoint CSV](@data:tut_solver).

[tut_solver-5](@example)
