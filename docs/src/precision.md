<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Mixed-precision escalation

Run fast `Float32` graphics-card simulations with `Float64` invariant accumulators, monitor Hamiltonian drift, spectral tail energy and matrix conditioning, and promote precision automatically before digits erode.

## Keep global sums in widened accumulators

Call [`unit_roundoff`](@ref) to obtain `u(T) = eps(one(T)) / 2` in any concrete floating-point type `T`, matching `2^(−p)` for standard binary formats with `p` significand bits (`Float16`, `Float32`, `Float64` or `BigFloat`, while `DoubleFloats.Double64` reports conservative `eps(one(Double64)) = 2⁻¹⁰⁴` and hence `u(Double64) = 2⁻¹⁰⁵ ≈ 2.47 × 10⁻³²`), see [Higham2002](@cite), pp. 37–38. Summing `n` terms of a global energy or volume integral in working precision `u(T)` incurs worst-case rounding error `n u(T) / (1 − n u(T))` times the sum of magnitudes, whereas accumulating in a wider type of unit roundoff `u_e < u(T)` keeps the result comparable to rounding the exact sum whenever `n u_e |x|ᵀ |y| ⩽ u(T) |xᵀ y|` (and in particular whenever `n u_e ⩽ u(T)` for nonnegative energy sums), see [Higham2002](@cite), pp. 63–64. Keeping prognostic shallow-water states at higher precision than bulk tendency evaluations is similarly effective in reduced-precision time stepping, see [Klower2020](@cite), pp. 1, 12–15. Use [`accumulator_precision`](@ref) to obtain the non-narrowing accumulator type (at least `Float64` by default): between `Float32` and `Float64` the unit roundoff drops by a factor of [accumRatio](@number), protecting global energy and time clocks across hundreds of millions of grid points. See [roundoff](@manual).

## Bound forward error from the condition number

For a linear or covariance system `A x = b` of condition number `κ ⩾ 1` solved with normwise relative backward error `ε = c_b u(T)`, [`conditioning_error_bound`](@ref) returns the normwise forward-error bound `B(T, κ; c_b) = 2 ε κ / (1 − ε κ)` when `ε κ < 1`, and `Inf` otherwise, see [Higham2002](@cite), pp. 120–121. This bound satisfies `B(T, κ; c_b) ⩽ τ` if and only if `c_b u(T) κ ⩽ τ / (2 + τ)`. At the default target accuracy `τ = 10⁻⁴`, `Float32` stays valid up to `κ` = [float32MaxKappa](@number) and `Float64` up to `κ` = [float64MaxKappa](@number). Call [`required_precision_bits`](@ref) to obtain the exact minimum number of binary significand bits `p = max(1, ceil(Int, log2((2 + τ) c_b κ / τ)))`: a narrow-band covariance system with `κ = 10¹³` needs [rindBits](@number) bits, immediately exceeding `Float64`. See [conditioning](@manual).

[precision](@table)

## Watch the high-wavenumber spectral tail

Call [`spectral_tail_ratio`](@ref) with wavenumber magnitudes `k` and modal energies `variance` (excluding the mean mode `k = 0`, matching [`check_regime`](@ref)) to compute the share of energy in the upper band `k ⩾ (1 − θ) k_max` (default `θ = 1/3`). For an analytic periodic wave whose modal energies decay as `C exp(−2 α k)`, the exact tail share equals `(q^(m − 1) − q^K) / (1 − q^K) ⩽ exp(−2 α (m − 1) Δk)` (strictly smaller whenever `m ⩾ 2`) with `q = exp(−2 α Δk)` and `m = ceil((1 − θ) K)`, whereas `Float32` hits an arithmetic noise plateau of order `u² ≈ 3.6 × 10⁻¹⁵` governed by the rounding model of [Higham2002](@cite), pp. 37–38. See [spectral-tail](@manual).

[Left: Higham normwise forward-error bound against condition number for Float16, Float32, Float64 and Double64. Right: measured Fourier modal energies of a periodic analytic wave in Float32 and Float64 against exact exponential decay, showing the Float32 roundoff floor and shaded upper-third tail band.](@drawing:precision)

## Configure a policy and escalate cleanly

Build a [`PrecisionPolicy`](@ref) with a strictly increasing precision ladder (default `(Float32, Float64, BigFloat)`; external types such as `Double64` insert directly with zero dependencies), enforcement mode (`:escalate`, `:warn` or `:off`), thresholds for Hamiltonian drift, spectral tail ratio and target conditioning accuracy, and `accumulator_min`. Call [`assess_precision`](@ref) on a scalar type, domain, problem or state to obtain a [`PrecisionVerdict`](@ref) with `action` in `(:keep, :warn, :escalate, :exhausted)`, `target_type`, `accumulator_type` and `reasons`. When `action === :escalate`, call [`escalate_precision`](@ref) to promote domains or solver `(problem, state)` pairs without mutation. Starting on an `L`-rung ladder, escalation terminates in at most `L − 1` promotions (or at most `L` from a narrower type) and picks the lowest sufficient rung for conditioning triggers. See [escalation-policy](@manual).

[precision](@example)
