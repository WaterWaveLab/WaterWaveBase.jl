<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Symmetries, derivatives and checkpointing

Declare continuous and discrete symmetries, supply matrix-free tangent, adjoint and Taylor-jet actions, and reverse long trajectories within a fixed memory budget.

## Declare and apply symmetries

Return a tuple of [`AbstractSymmetry`](@ref) values from [`symmetries`](@ref), or `()` when a problem has none. Continuous Lie symmetries subtype [`ContinuousSymmetry`](@ref) and take a group parameter in [`apply_symmetry`](@ref) together with an infinitesimal generator in [`symmetry_generator`](@ref). Discrete symmetries subtype [`DiscreteSymmetry`](@ref), take no parameter in [`apply_symmetry`](@ref) and report their finite order through [`symmetry_order`](@ref).

The translation convention follows the moving-frame sign of [Beyn2014a](@cite), p. 94, Eq. (19), shifting a profile in the positive coordinate direction, `(g(s) u)(x) = u(x − s)`, so its generator is `T(u) = −∂u/∂x` and a travelling wave `u(x, t) = v(x − c t)` satisfies `u_t(x, t) = −c v_x(x − c t) = c T(u)(x, t)` with comoving profile equation `F(v) = c T(v)`. Complex phase rotation acts by `exp(i θ)` with generator `i u`, as in the wave-envelope equations of [Zakharov1968](@cite), p. 192, and [Hasimoto1972](@cite), p. 807. Unlike commuting symmetries (`F(g u) = g F(u)`), [`TimeReversal`](@ref) is a reversing involution (`is_reversing(TimeReversal()) == true`) satisfying `F(R u) = −R F(u)`, matching [`reverse_flow!`](@ref). For a strongly continuous linear group with generator `T` on domain `D(T)`, equivariance yields `J(u) T u = T F(u)` for every `u ∈ D(T)`; when `T u ≠ 0`, continuation and slicing methods fix the orbit position locally with a transverse real phase condition `⟨u − u_ref, T u_ref⟩ = 0`, see [Budanur2015](@cite), [Beyn2014a](@cite), pp. 106–107 and 114–115, and [goldstone](@manual).

## Supply matrix-free operators and Taylor jets

Implement [`residual`](@ref) for `F(u)`, [`jacobian_action`](@ref) for `J(u) v = DF(u)[v]` and [`adjoint_action`](@ref) for `J(u)* w` without assembling matrices or mutating the state. Always verify the pairing `⟨J(u) v, w⟩ = ⟨v, J(u)* w⟩` in the solver's inner product; on non-uniform or unstructured meshes with symmetric or Hermitian positive definite mass matrix `M`, the weighted adjoint is `M⁻¹ J(u)^H M` (using a real pairing for non-holomorphic complex wave equations such as the cubic nonlinear Schrödinger equation of [Zakharov1968](@cite), p. 192, and [Hasimoto1972](@cite), p. 807).

Implement [`taylor_jet`](@ref) to return the Taylor coefficients `(F₀, F₁, …, F_p)` along a ray `u + ε v` (`F_k = (1/k!) D^k F(u)[v, …, v]`) or along a truncated power series `U(ε) = U₀ + ε U₁ + ⋯ + ε^p U_p`, as used in asymptotic numerical path following, see [Najah1998](@cite), pp. 31–33. Both the bilinear derivative `D²F(u)[v, w] = (F₂(v + w) − F₂(v − w))/2` and the trilinear derivative `D³F(u)[v, w, z] = (F₃(v+w+z) − F₃(v+w−z) − F₃(v−w+z) − F₃(−v+w+z))/4` follow directly by polarization, see [polarization](@manual).

## Reverse a trajectory with bounded memory

Computing an adjoint gradient over `m` nonlinear time steps without storing every state uses optimal binomial checkpointing, see [Griewank2000](@cite), pp. 19–35, and [Griewank2003](@cite), pp. 350–359. Call [`CheckpointingPlan`](@ref) with the step count `m` and slot budget `s` to obtain the minimal unrecorded forward-step count `p(m, s) = t m − β(s + 1, t − 1)` and minimal checkpoint writes `q(m, s)` among forward-optimal schedules, where `β(s, t) = C(s + t, s)` is [`binomial_capacity`](@ref) and `β(s, t − 1) < m ⩽ β(s, t)`. At fixed `s`, the recomputation ratio grows as `p(m, s)/m = Θ(m^(1/s))`, whereas choosing `s = ⌈log₂ m⌉` keeps both storage and relative recomputation logarithmic in `m`. See [binomial-optimal](@manual) for the proof. Call [`checkpoint_schedule`](@ref) to obtain the exact ordered list of [`CheckpointAction`](@ref) steps (`:advance`, `:store`, `:restore`, `:reverse`).

[Left: optimal binomial checkpointing schedule for 10 steps and 3 snapshots. Right: recomputation ratio against trajectory length for fixed budgets of 2 to 32 snapshots, showing slopes 1/s.](@drawing:checkpointing)

[checkpointing](@table)

## Run a complete symmetry, jet and adjoint check

This example declares time reversal on an anharmonic wave oscillator, verifies anti-equivariance `F(R z) = −R F(z)`, evaluates its third-order Taylor jet, and computes the exact gradient over 32 steps using only 4 checkpoint slots.

[adjoint](@example)
