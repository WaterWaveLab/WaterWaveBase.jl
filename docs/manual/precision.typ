// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= When must a run widen precision? <precision>

Consumer graphics cards execute thirty-two-bit arithmetic (`Float32`) thirty to sixty times faster than sixty-four-bit arithmetic (`Float64`), yet steep crests, deep-ocean perturbations, long time horizons and narrow-band covariance matrices can exhaust twenty-four significand bits without raising an overflow. Running every calculation in extended precision wastes hardware bandwidth, whereas trusting single precision blindly invites silent loss of digits. WaterWaveBase supplies a zero-dependency mixed-precision policy so that solvers and time steppers monitor numerical health continuously, keep global sums in widened accumulators and promote the working precision automatically when any error bound is breached.

== Unit roundoff and mixed-precision accumulation <roundoff>

In binary floating-point arithmetic with $p$ significand bits (base $β = 2$), the machine epsilon $ε_M = 2^(1 - p)$ is the distance from $1$ to the next larger floating-point number, and the unit roundoff is
$ u(T) = 1/2 ε_M = 2^(-p), $ <unit-roundoff-eq>
returned in type $T$ by #name("unit_roundoff"). By Theorem 2.2 of #cite(<Higham2002>,supplement:[pp. 37–38, Table 2.1 and Eq. (2.3)]), rounding any real number $x$ in the normal range of $T$ to the nearest element $"fl"(x)$ satisfies the strict bound
$ "fl"(x) = x (1 + δ), quad |δ| < u(T) $ <rounding-model>
(the inequality is strict because writing $|x| = μ dot 2^(e - p)$ with $2^(p - 1) ⩽ μ < 2^p$ gives rounding distance at most $2^(e - p - 1)$ and hence $|δ| ⩽ 1\/(2 μ) ⩽ 2^(-p) = u(T)$, which is strict whenever $μ > 2^(p - 1)$, whereas at $μ = 2^(p - 1)$ the number $x$ is exact with $δ = 0$; in fact $|δ| ⩽ u(T)\/(1 + u(T)) < u(T)$). Built-in and external binary formats span many orders of magnitude: built-in `Float16` ($p = 11$, $u("Float16") = 2^(-11) approx 4.88 × 10^(-4)$), `Float32` ($p = 24$, $u("Float32") = 2^(-24) approx 5.96 × 10^(-8)$), `Float64` ($p = 53$, $u("Float64") = 2^(-53) approx 1.11 × 10^(-16)$), an optional external double-double type such as `Double64` from `DoubleFloats.jl` ($p = 106$ significand bits with conservative machine epsilon $ε_M = 2^(-104)$, giving $u("Double64") = 2^(-105) approx 2.47 × 10^(-32)$) and built-in arbitrary-precision `BigFloat` (default $p = 256$, $u("BigFloat") = 2^(-256) approx 8.64 × 10^(-78)$).

Two error mechanisms strike reduced-precision wave simulations even when the spatial discretisation is well conditioned. First, a deep-ocean tsunami of amplitude $η = 10^(-2)$ m over a still-water depth $d = 5000$ m has relative scale $η\/d = 2 × 10^(-6)$. Because $d in [2^(12), 2^(13))$, storing total depth $H = d + η$ in `Float32` incurs exact floating-point spacing $2^(12) ε_M ("Float32") = 2^(-11) approx 4.88 × 10^(-4)$ m and maximum rounding error $2^(-12) approx 2.44 × 10^(-4)$ m (bounded above by $2 u("Float32") d approx 6 × 10^(-4)$ m and $u("Float32") d approx 3 × 10^(-4)$ m), destroying most of the significant digits of $η = H - d$ before the first time step. Storing perturbation elevation $η$ avoids that cancellation; more generally, keeping prognostic variables at higher precision than bulk tendency evaluations is a proven mitigation strategy in reduced-precision shallow-water models, as shown for `Float16` and `BFloat16` tendencies with `Float32` prognostic states in #cite(<Klower2020>,supplement:[pp. 1, 12–15, Section 3.3 and Eq. (16)]).

Second, writing $|x|$ for the vector of componentwise magnitudes $(|x_1|, …, |x_n|)^T$, summing $n$ terms of a global invariant or inner product $x^T y$ in working precision $u(T)$ carries the worst-case bound
$ |x^T y - "fl"(x^T y)| ⩽ γ_n |x|^T |y|, quad γ_n = (n u(T))/(1 - n u(T)) quad (n u(T) < 1), $ <inner-product-bound>
established in Lemma 3.1 and Eq. (3.5) of #cite(<Higham2002>,supplement:[p. 63]). Accumulating the sum in a wider precision of unit roundoff $u_e < u(T)$ replaces $γ_n (u(T))$ by $γ_n (u_e) = n u_e\/(1 - n u_e)$. As shown in #cite(<Higham2002>,supplement:[p. 64]), the rounded extended-precision inner product satisfies $|x^T y - "fl"("fl"_e (x^T y))| ⩽ u(T) |x^T y| + (1 + u(T)) γ_n (u_e) |x|^T |y|$, so whenever $n u_e |x|^T |y| ⩽ u(T) |x^T y|$ it is about as accurate as rounding the exact sum (with error comparable to one working unit roundoff). Between `Float32` and `Float64` the ratio of unit roundoffs is $u("Float32")\/u("Float64") = 2^(29) =$ #number("accumRatio"), removing the grid-size factor $n$ from non-cancelling energy sums across hundreds of millions of points. The function #name("accumulator_precision") enforces this mixed-precision discipline by returning the wider of the working type $T$ and a minimum accumulator type $T_("min")$ (default `Float64`), never narrowing precision.

== Conditioning bounds and required significand bits <conditioning>

Elliptic pressure solves, boundary-integral operators, Newton Jacobians and narrow-band Gaussian covariance matrices solve linear systems $A x = b$ whose condition number $κ(A) = norm(A) norm(A^(-1)) ⩾ 1$ amplifies rounding errors. The next proposition collects the normwise forward-error bound of #cite(<Higham2002>,supplement:[pp. 120–121, Theorem 7.2, Eq. (7.4) and the weakened normwise bound on p. 121]) and translates it into the exact threshold and bit-width rule used by #name("conditioning_error_bound") and #name("required_precision_bits").

#proposition[Let $A$ be a nonsingular matrix with subordinate-norm condition number $κ = norm(A) norm(A^(-1)) ⩾ 1$, let $A x = b$ with $x ≠ 0$, and let $(A + Δ A) y = b + Δ b$ with $norm(Δ A) ⩽ ε norm(A)$ and $norm(Δ b) ⩽ ε norm(b)$ for a relative backward error $ε = c_b u(T) > 0$ ($c_b ⩾ 1$). Define the forward-error bound
$ B(T, κ; c_b) = cases((2 ε κ)/(1 - ε κ) & quad "if" ε κ < 1, +∞ & quad "if" ε κ ⩾ 1.) $ <higham-bound-eq>
Then three statements hold.
1. Whenever $ε κ < 1$, the relative forward error satisfies $norm(x - y)\/norm(x) ⩽ B(T, κ; c_b)$.
2. For fixed $c_b ⩾ 1$, $B(T, κ; c_b)$ is strictly increasing in $κ$ on $[1, (c_b u(T))^(-1))$ and strictly increasing in $u(T)$ wherever finite. For every target accuracy $τ > 0$,
$ B(T, κ; c_b) ⩽ τ quad <==> quad c_b u(T) κ ⩽ τ/(2 + τ). $ <cond-equiv>
3. For a binary floating-point type $T$ with $p ⩾ 1$ significand bits ($u(T) = 2^(-p)$), finite $κ ⩾ 1$ and $τ > 0$, the bound $B(T, κ; c_b) ⩽ τ$ holds if and only if $p ⩾ p_("min") (κ, τ; c_b)$, where
$ p_("min") (κ, τ; c_b) = max lr((1, ceil(log_2 (((2 + τ) c_b κ)/τ)))). $ <bits-formula>
For $τ in (0, 1)$, the logarithm already exceeds $log_2 (3) > 1$, so $p_("min") ⩾ 2$.] <conditioning-bound>

#proof[
We verify the three assertions in order.

*Forward-error bound.* Assume $ε κ < 1$. Because $norm(A^(-1) Δ A) ⩽ norm(A^(-1)) norm(Δ A) ⩽ ε κ < 1$, the operator $I + A^(-1) Δ A$ is invertible by Neumann series, so $A + Δ A = A(I + A^(-1) Δ A)$ is nonsingular and $y$ exists uniquely. Subtracting $A x = b$ from $(A + Δ A) y = b + Δ b$ yields $A(y - x) + Δ A y = Δ b$. Rewriting $Δ A y = Δ A x + Δ A(y - x)$ and moving the perturbations to the right gives
$ A(y - x) = Δ b - Δ A x - Δ A(y - x). $
Multiplying both sides on the left by $A^(-1)$ gives
$ y - x = A^(-1) Δ b - A^(-1) Δ A x - A^(-1) Δ A(y - x). $
Taking the vector norm and applying the triangle inequality and submultiplicativity of the subordinate matrix norm gives
$ norm(y - x) ⩽ norm(A^(-1)) norm(Δ b) + norm(A^(-1)) norm(Δ A) norm(x) + norm(A^(-1)) norm(Δ A) norm(y - x). $
Using $norm(Δ A) ⩽ ε norm(A)$, $norm(Δ b) ⩽ ε norm(b)$ and $norm(b) = norm(A x) ⩽ norm(A) norm(x)$ together with $κ = norm(A) norm(A^(-1))$, we obtain
$ norm(y - x) ⩽ ε norm(A^(-1)) norm(A) norm(x) + ε norm(A^(-1)) norm(A) norm(x) + ε norm(A^(-1)) norm(A) norm(y - x) = 2 ε κ norm(x) + ε κ norm(y - x). $
Because $ε κ < 1$, subtracting $ε κ norm(y - x)$ from both sides and dividing by $(1 - ε κ) norm(x) > 0$ yields $norm(x - y)\/norm(x) ⩽ 2 ε κ\/(1 - ε κ) = B(T, κ; c_b)$, proving part 1.

*Monotonicity and equivalence.* Write $z = ε κ = c_b u(T) κ > 0$ and $f(z) = 2 z\/(1 - z)$ for $z in (0, 1)$. Its derivative is
$ f'(z) = (2(1 - z) - 2 z(-1))/((1 - z)^2) = 2/((1 - z)^2) > 0, $
so $f$ is strictly increasing on $(0, 1)$, proving strict monotonicity of $B(T, κ; c_b)$ in both $κ$ and $u(T)$ whenever $z < 1$. Next fix $τ > 0$. Notice that $τ\/(2 + τ) < 1$ because $2 > 0$. If $z ⩽ τ\/(2 + τ)$, then $z < 1$ holds automatically, so $1 - z > 0$, and expanding $(2 + τ) z ⩽ τ$ gives $2 z ⩽ τ(1 - z)$, whence $B(T, κ; c_b) = 2 z\/(1 - z) ⩽ τ$. Conversely, if $B(T, κ; c_b) ⩽ τ$, then $B(T, κ; c_b)$ is finite, so $z < 1$ and $1 - z > 0$; multiplying $2 z\/(1 - z) ⩽ τ$ by $1 - z$ gives $2 z ⩽ τ - τ z$, and adding $τ z$ to both sides yields $(2 + τ) z ⩽ τ$, which divides by $2 + τ > 0$ to give $z ⩽ τ\/(2 + τ)$. This establishes @cond-equiv.

*Minimum significand bits.* Substituting $u(T) = 2^(-p)$ into @cond-equiv shows that a positive integer $p$ satisfies the bound if and only if
$ c_b 2^(-p) κ ⩽ τ/(2 + τ) quad <==> quad 2^p ⩾ ((2 + τ) c_b κ)/τ. $
Because the base-two logarithm is strictly increasing on $(0, ∞)$, the last inequality holds if and only if $p ⩾ log_2 (((2 + τ) c_b κ)\/τ)$. The smallest positive integer satisfying this inequality is therefore $max(1, ceil(log_2 (((2 + τ) c_b κ)\/τ)))$, proving @bits-formula. When $τ in (0, 1)$, we have $(2 + τ)\/τ = 2\/τ + 1 > 3$, and $c_b κ ⩾ 1$ then gives $log_2 (((2 + τ) c_b κ)\/τ) > log_2 (3) > 1$, so the ceiling is at least $2$.
]

At the default target accuracy $τ = 10^(-4)$ with $c_b = 1$, @cond-equiv gives the rounded crossover condition numbers $κ_("max") ("Float32") approx$ #number("float32MaxKappa") and $κ_("max") ("Float64") approx$ #number("float64MaxKappa") (@precision-table and the left panel of @fig-precision). A well-conditioned shallow-water solve with $κ = 25$ remains comfortably inside `Float32`, whereas a narrow-band Gaussian wave covariance matrix with $κ = 10^(13)$ requires $p_("min") =$ #number("rindBits") significand bits, exceeding the fifty-three bits of `Float64` and triggering an immediate jump to `Double64` or `BigFloat`.

== Spectral tail decay and the roundoff floor <spectral-tail>

In spectral water-wave solvers, waves analytic in a horizontal strip around the real axis have Fourier coefficients that decay exponentially with wavenumber $k$, whereas steepening crests, aliasing or roundoff-seeded short-wave instabilities transfer energy into the highest modes. Given nonnegative wavenumber magnitudes $k_j ⩾ 0$ and modal energies (or squared amplitudes) $v_j ⩾ 0$ with largest supplied wavenumber $k_("max") = max_j k_j > 0$, #name("spectral_tail_ratio") measures the fraction of non-mean energy carried by the upper band $k_j ⩾ (1 - θ) k_("max")$ for $θ in (0, 1)$ (default $θ = 1\/3$, matching the upper third of the spectrum):
$ r_("tail") (k, v; θ) = (sum_(k_j ⩾ (1 - θ) k_("max")) v_j)/(sum_(k_j > 0) v_j) in [0, 1], $ <tail-ratio-eq>
returning $0$ whenever no mode with $k_j > 0$ carries positive energy. The next proposition gives the exact tail share of a geometrically decaying analytic spectrum and bounds it cleanly by the decay rate at the band edge.

#proposition[Let uniform positive modes $k_j = j Δ k$ ($j = 1, …, K$, $Δ k > 0$) carry modal energies $v_j = C e^(-2 α k_j)$ with amplitude constant $C > 0$ and analyticity strip half-width $α > 0$, and put $q = e^(-2 α Δ k) in (0, 1)$. For any tail fraction $θ in (0, 1)$, let $m = ceil((1 - θ) K) in {1, …, K}$. Then @tail-ratio-eq evaluates to
$ r_("tail") (k, v; θ) = (q^(m - 1) - q^K)/(1 - q^K) ⩽ q^(m - 1) = e^(-2 α (m - 1) Δ k), $ <geometric-tail>
with strict inequality whenever $m ⩾ 2$.] <tail-decay>

#proof[
The largest supplied wavenumber is $k_("max") = K Δ k$. A mode $k_j = j Δ k$ satisfies $k_j ⩾ (1 - θ) k_("max")$ if and only if $j ⩾ (1 - θ) K$, which for integer $j$ is equivalent to $j ⩾ ceil((1 - θ) K) = m$. Note that $0 < 1 - θ < 1$ and $K ⩾ 1$ imply $0 < (1 - θ) K < K$, so $1 ⩽ m ⩽ K$. Because $C > 0$ cancels between numerator and denominator, the geometric series identity $sum_(j = a)^b q^j = q^a (1 - q^(b - a + 1))\/(1 - q)$ for $q ≠ 1$ yields
$ sum_(j = 1)^K q^j = (q (1 - q^K))/(1 - q), quad sum_(j = m)^K q^j = (q^m (1 - q^(K - m + 1)))/(1 - q) = (q (q^(m - 1) - q^K))/(1 - q). $
Dividing the second sum by the first cancels $q\/(1 - q) > 0$ and gives the exact equality in @geometric-tail. To prove the upper bound, observe that $m ⩾ 1$ and $0 < q < 1$ imply $q^(m - 1) ⩽ 1$, whence $q^K (1 - q^(m - 1)) ⩾ 0$. Because $1 - q^K > 0$, we have
$ q^(m - 1) - (q^(m - 1) - q^K)/(1 - q^K) = (q^K (1 - q^(m - 1)))/(1 - q^K) ⩾ 0, $
with equality at $m = 1$ (where both sides equal $1$) and strict inequality whenever $m ⩾ 2$ (which holds for every $K ⩾ 2$ with $θ < 1 - 1\/K$). Finally, substituting $q = e^(-2 α Δ k)$ yields $q^(m - 1) = e^(-2 α (m - 1) Δ k)$.
]

In finite precision with unit roundoff $u(T)$ (following the rounding model @rounding-model of #cite(<Higham2002>,supplement:[pp. 37–38])), rounding every grid sample injects noise of amplitude $O(u(T))$ into each discrete Fourier mode, placing an arithmetic floor of order $O(u(T)^2)$ under its squared amplitude. For the real periodic analytic wave
$ f(x) = (sinh α)/(cosh α - cos x) = 1 + sum_(k = 1)^∞ c_k cos(k x), quad c_k = 2 e^(-α k), $ <poisson-wave>
each real cosine amplitude $c_k$ equals twice the complex Fourier mode $hat(u)_k = e^(-α k)$ of @fourier, so its exact modal energy is $|c_k|^2 = 4 e^(-2 α k)$. The right panel of @fig-precision samples @poisson-wave at $α = 0.7$ on $N = 128$ points with exact cosine phase reduction (`cospi`) and plots modes $k = 1, …, 63$ (omitting the mean $k = 0$ and the single Nyquist mode $k = 64$): `Float32` tracks $4 e^(-2 α k)$ down to $k = 23$ before hitting its single-precision roundoff plateau around $10^(-16)$ to $4 × 10^(-15)$, whereas `Float64` follows the exact decay down to $k = 55$ before flattening near $10^(-34)$ to $3 × 10^(-32)$. Whenever steepening shrinks $α$ or short-wave instability amplifies the roundoff tail so that $r_("tail")$ crosses the warning or escalation threshold, the policy flags the run before aliasing corrupts the solution.

== Policy verdicts, ladder termination and domain promotion <escalation-policy>

The constructor #name("PrecisionPolicy") binds a finite ladder $(T_1, …, T_L)$ of concrete subtypes of `AbstractFloat` ordered by strictly decreasing unit roundoff,
$ u(T_1) > u(T_2) > ⋯ > u(T_L) > 0, $ <ladder-order>
with default ladder `(Float32, Float64, BigFloat)` (any external concrete `AbstractFloat` subtype such as `Double64` can be inserted between `Float64` and `BigFloat` without adding dependencies to WaterWaveBase). Its mode defaults to `mode = :escalate` (also accepting `:warn` or `:off`), with minimum accumulator `accumulator_min = Float64`. The Hamiltonian drift thresholds default to `energy_drift_warn = 1e-4` and `energy_drift_escalate = 1e-3` on $δ_ℋ = |ℋ(t) - ℋ(0)|\/ℋ_("ref")$ (for the solver's positive energy scale $ℋ_("ref") > 0$, such as $|ℋ(0)|$), while the spectral tail thresholds default to `spectral_tail_warn = 1e-4` and `spectral_tail_escalate = 1e-2` on $r_("tail")$. Conditioning defaults to `target_accuracy = 1e-4`, warning fraction $w =$ `warning_fraction = 0.1` (warning when $B(T, κ; c_b) > w τ$), and `backward_factor = 1.0`.

Calling #name("assess_precision") on a scalar type $T$ (or a domain, problem or state) with any subset of `energy_drift`, `spectral_tail` and `condition_number` returns an immutable #name("PrecisionVerdict") with fields `action`, `current_type`, `target_type`, `accumulator_type`, `reasons`, `energy_drift`, `spectral_tail`, `condition_number` and `conditioning_bound`.

The decision follows four deterministic rules:
1. Under `mode === :off`, `action` is `:keep`, `target_type` is $T$ and `reasons` is `()`, while all supplied metrics and `conditioning_bound` are still recorded.
2. When no monitor exceeds its warning threshold, `action` is `:keep`, `target_type` is $T$ and `reasons` is `()`. When a monitor crosses its warning limit without triggering escalation (or when `mode === :warn` caps escalation), `action` is `:warn`, `target_type` stays $T$ and `reasons` lists every warning-or-higher trigger in canonical order `(:energy_drift, :spectral_tail, :condition_number)`.
3. Under `mode === :escalate`, if any monitor crosses its escalation limit, `reasons` lists every escalating trigger in canonical order and #name("assess_precision") inspects candidate rungs $S(T) = {T_j : u(T_j) < u(T)}$ in index order $j = 1, …, L$. When $S(T)$ is empty, `action` is `:exhausted` and `target_type` stays $T$; otherwise `action` is `:escalate`, picking the first $T_j in S(T)$ with $B(T_j, κ; c_b) ⩽ τ$ (or $T_L$ if none suffices) on conditioning triggers, and the first rung in $S(T)$ on drift or tail triggers alone.
4. In every case, `accumulator_type` equals `accumulator_precision(target_type, accumulator_min)`. Calling #name("escalate_precision") promotes all three built-in domain types without mutation (refusing narrowing with `ArgumentError`), while solvers extend `escalate_precision(problem, state, T)` and throw #name("NotImplementedError") until implemented.

#proposition[Let $P$ be a valid #name("PrecisionPolicy") with ladder $(T_1, …, T_L)$ satisfying @ladder-order and minimum accumulator type $T_("min")$. Then three guarantees hold.
1. Every sequence of `:escalate` transitions produced by #name("assess_precision") from any starting type $T_0$ terminates in at most $L$ promotions (at most $L - 1$ when $T_0 in {T_1, …, T_L}$), either by reaching `:keep` or `:warn`, or by reaching `:exhausted` once no rung satisfies $u(T_j) < u(T)$.
2. When `mode === :escalate`, the conditioning bound breaches $τ$ at $T$, and at least one higher rung $T_j in S(T)$ satisfies $B(T_j, κ; c_b) ⩽ τ$, #name("assess_precision") selects the unique rung of smallest index $j$ (largest unit roundoff) satisfying the bound.
3. For every type $T$ in the sequence, the accumulator type $A = "accumulator_precision"(T, T_("min"))$ satisfies $u(A) = min(u(T), u(T_("min")))$.] <ladder-termination>

#proof[
We verify each guarantee directly from @ladder-order and rules 3–4 above.

*Termination.* At every `:escalate` step from type $T$, rule 3 restricts candidate rungs to $S(T) = {T_j : u(T_j) < u(T)}$. If $S(T)$ is empty (including when an arbitrary starting type already obeys $u(T_0) ⩽ u(T_L)$), `action` is `:exhausted` and the sequence stops. Otherwise the chosen target $T' in S(T)$ belongs to the finite set ${T_1, …, T_L}$ and satisfies $u(T') < u(T)$. Because $u$ decreases strictly at each promotion, no rung can be visited twice, and every target visited after $T_0$ lies in ${T_1, …, T_L}$. Hence at most $L$ promotions can occur from an arbitrary $T_0$, and if $T_0 = T_r$ then every subsequent target lies in ${T_(r + 1), …, T_L}$, permitting at most $L - r ⩽ L - 1$ promotions.

*Minimal sufficient rung.* Suppose the index set $J = {j in {1, …, L} : u(T_j) < u(T) "and" B(T_j, κ; c_b) ⩽ τ}$ is nonempty. By rule 3, #name("assess_precision") scans the ladder in index order $j = 1, 2, …, L$ and returns the first index belonging to $J$, namely $j_* = min J$. By @ladder-order, $j_* < j$ implies $u(T_(j_*)) > u(T_j)$ for every other $j in J$, so $T_(j_*)$ is the unique element of $J$ with the largest unit roundoff (lowest computational cost) meeting the required accuracy.

*Non-narrowing accumulator.* By definition of #name("accumulator_precision"), if $u(T) > u(T_("min"))$ then $A = T_("min")$, giving $u(A) = u(T_("min")) = min(u(T), u(T_("min")))$. Otherwise $u(T) ⩽ u(T_("min"))$, so $A = T$ and $u(A) = u(T) = min(u(T), u(T_("min")))$. In both cases $u(A) = min(u(T), u(T_("min")))$, so the accumulator never narrows below either the working type or $T_("min")$.
]

#drawing("precision",placement:none,width:98%,caption:[Left: Higham normwise forward-error bound $B(T, κ; c_b)$ of @higham-bound-eq with $c_b = 1$ against matrix condition number $κ$ for `Float16`, `Float32`, `Float64` and $106$-bit `Double64`, with dashed escalation threshold $τ = 10^(-4)$ and dotted warning level $10^(-5)$. Right: measured squared cosine amplitudes $|c_k|^2$ of the periodic analytic wave @poisson-wave ($α = 0.7$, $N = 128$, modes $k = 1, …, 63$ with mean and Nyquist omitted) in `Float32` and `Float64` against exact decay $4 e^(-2 α k)$, showing the `Float32` roundoff plateau below $4 × 10^(-15)$ (from $k = 24$) and the `Float64` floor near $10^(-34)$ to $3 × 10^(-32)$ (from $k = 56$) alongside the shaded upper-third spectral tail band.]) <fig-precision>

#figure(kind:table,placement:none,numbers-table("precision",compact:true),caption:[Floating-point parameters (`Double64` uses the conservative `DoubleFloats.jl` convention $u = 2^(-105)$ from $ε_M = 2^(-104)$), rounded maximum condition numbers $κ_("max") = τ\/((2 + τ) u)$ with $c_b = 1$ at $τ = 10^(-4)$ and $τ = 10^(-8)$ from @cond-equiv (`none` marks formats where even $κ = 1$ violates $τ$), and default accumulator types from `accumulator_precision`.]) <precision-table>

== A worked mixed-precision escalation check <precision-example>

The short program below monitors a `Float32` periodic wave domain under the default #name("PrecisionPolicy") (`(Float32, Float64, BigFloat)`, $τ = 10^(-4)$) through three stages: a calm initial run that stays in `Float32` with `Float64` accumulators, a steepened spectrum whose upper-third energy ($0.0306 > 0.01$) triggers escalation to `Float64` via #name("escalate_precision"), and a narrow-band covariance solve with $κ = 10^(13)$ whose bit requirement #number("rindBits") jumps directly to `BigFloat`.

#example("precision")
