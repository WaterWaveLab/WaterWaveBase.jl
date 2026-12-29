// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= How do symmetries, linearisations and adjoints enter? <advanced>

A forward solver advances one wave from a given initial state. Continuation, stability analysis, bifurcation detection, periodic-orbit searches and data assimilation ask richer questions of the same equations. They need the continuous and discrete symmetries of the problem, matrix-free actions of the linearised operator, its adjoint and its higher directional derivatives, and a memory-bounded way to reverse a long trajectory when computing gradients. WaterWaveBase fixes these shared names with no external dependencies so that every solver in WaterWaveLab can expose them once.

== Continuous and discrete symmetries <symmetries>

Consider an evolution equation $u_t = F(u)$ on a Banach state space $X$, or the steady equation $F(u) = 0$. A symmetry is either a strongly continuous one-parameter (or two-parameter) Lie-group action $s mapsto g(s)$ with $g(0) = I$ and $g(s_1) g(s_2) = g(s_1 + s_2)$, or a discrete transformation $σ$ of finite order $m ⩾ 2$ satisfying $σ^m = I$. A commuting symmetry satisfies the equivariance relation
$ F(g u) = g F(u). $ <equivariance>
A time-reversing symmetry $R$ satisfies the anti-equivariance relation
$ F(R u) = -R F(u), $ <reversing>
so that the flow $Φ_t$ obeys $Φ_t (R u) = R Φ_(-t) (u)$, matching the in-place reversal of #name("reverse_flow!") in @reverse.

WaterWaveBase provides seven concrete subtypes of #name("AbstractSymmetry"), split between #name("ContinuousSymmetry") and #name("DiscreteSymmetry"). For horizontal translations the convention follows the moving-frame sign of #cite(<Beyn2014a>,supplement:[p. 94, Eq. (19) and p. 106, Eq. (53)]): shifting a profile by a positive distance $s$ moves its crest to the right,
$ (g(s) u)(x) = u(x - s), quad T(u) = lr((dif)/(dif s) [g(s) u] |)_(s = 0) = -∂_x u. $ <translation-sign>
A travelling wave $u(x, t) = v(x - c t) = (g(c t) v)(x)$ then satisfies $u_t (x, t) = -c v_x (x - c t) = c (g(c t) T(v))(x) = c T(u)(x, t)$, so its steady profile in the comoving frame solves $F(v) = c T(v) = -c v_x$ and its speed $c$ carries the sign of propagation. In two horizontal dimensions #name("Translation2D") shifts $(x, y)$ by $(s_x, s_y)$ with generator pair $(-∂_x u, -∂_y u)$. For complex wave envelopes #name("PhaseRotation") multiplies the field by $exp(i θ)$ with generator $i u$, and #name("GalileanBoost") shifts horizontal velocity along the chosen axis (coupled in space-time with the moving frame $x mapsto x - c t$). Among discrete symmetries, #name("SpatialReflection") reflects one horizontal coordinate by spatial pullback, #name("ShiftReflect") composes a half-period shift along `shift_axis` with reflection across `reflect_axis`, and #name("TimeReversal") marks a reversing involution with #name("is_reversing") equal to `true`. All three discrete symmetries are involutions of order two.

#table(columns:(1.85fr,0.98fr,0.52fr,0.62fr,1.65fr), align:(left,left,center,center,left),
 table.header([*Type*],[*Kind*],[*Dim.*],[*Order*],[*Generator or action*]),
 [`Translation1D(axis)`],[Continuous],[$1$],[$∞$],[$u(x - s)$, $T = -∂_x$],
 [`Translation2D()`],[Continuous],[$2$],[$∞$],[$(-∂_x u, -∂_y u)$],
 [`PhaseRotation()`],[Continuous],[$1$],[$∞$],[$e^(i θ) u$, $T = i u$],
 [`GalileanBoost(axis)`],[Continuous],[$1$],[$∞$],[Boost along `axis`],
 [`SpatialReflection(axis)`],[Discrete],[$0$],[$2$],[Reflection across `axis`],
 [`ShiftReflect(a, b)`],[Discrete],[$0$],[$2$],[Half shift on `a`, reflect on `b`],
 [`TimeReversal()`],[Discrete],[$0$],[$2$],[$F(R u) = -R F(u)$])

The trait #name("symmetry_dimension") returns the continuous parameter count ($0$ for discrete symmetries), whereas #name("symmetry_order") applies only to discrete symmetries and throws `ArgumentError` on continuous ones. A solver declares its symmetry tuple through #name("symmetries"), applies an element without mutating the state through #name("apply_symmetry") and returns the tangent vector $T(u)$ of a continuous symmetry through #name("symmetry_generator"). The next proposition shows how a continuous symmetry acts on the linearisation and why a nontrivial group tangent $T(u_*) ≠ 0$ creates a neutral direction that continuation and periodic-orbit solvers remove with a local phase condition or symmetry slice, see @Budanur2015 and #cite(<Beyn2014a>,supplement:[pp. 106–107, 114–115]).

#proposition[Let $g(s)$ be a strongly continuous one-parameter group of bounded linear operators on a Banach space $X$, with infinitesimal generator $T : D(T) → X$ defined on its domain $D(T) subset.eq X$ by $T u = lim_(s → 0) (g(s) u - u)\/s$. Let $F : X → X$ be equivariant, $F(g(s) u) = g(s) F(u)$ for all $u in X$ and $s in RR$, and Fréchet differentiable at a point $u in D(T)$. Then $F(u) in D(T)$ and the linearisation $J(u) = D F(u)$ satisfies
$ J(u) T u = T F(u). $ <goldstone-eq>
In particular, at any equilibrium $F(u_*) = 0$ with $u_* in D(T)$ we have $J(u_*) T u_* = 0$; at any relative equilibrium $F(v) = c T v$ with $v in D(T)$ and $c ≠ 0$ we have $T v in D(T)$ and $(J(v) - c T) T v = 0$.] <goldstone>

#proof[
Fix $u in D(T)$. Then $g(s) u = u + s T u + o(s)$ in $X$ as $s → 0$. Because $F$ is Fréchet differentiable at $u$, we obtain
$ lim_(s → 0) (F(g(s) u) - F(u))/s = D F(u) lr((lim_(s → 0) (g(s) u - u)/s)) = J(u) T u. $
By equivariance @equivariance we have $F(g(s) u) - F(u) = g(s) F(u) - F(u)$ for every $s in RR$. Dividing by $s$ and passing to the limit $s → 0$ therefore shows that
$ lim_(s → 0) (g(s) F(u) - F(u))/s = J(u) T u $
exists in $X$. By definition of the infinitesimal generator $T$ and its domain $D(T)$, this implies simultaneously that $F(u) in D(T)$ and that $T F(u) = J(u) T u$, establishing @goldstone-eq.

Because every $g(s)$ is linear, $g(s) 0 = 0$ for all $s$, so $0 in D(T)$ with $T 0 = 0$. Hence at an equilibrium $F(u_*) = 0$ with $u_* in D(T)$, @goldstone-eq gives $J(u_*) T u_* = T 0 = 0$ (without requiring $T u_* in D(T)$). Moreover, for any scalars $α, β$ and $w_1, w_2 in D(T)$, linearity of $g(s)$ yields
$ lim_(s → 0) (g(s)(α w_1 + β w_2) - (α w_1 + β w_2))/s = α T w_1 + β T w_2, $
so $D(T)$ is a linear subspace and $T$ is linear on $D(T)$. At a relative equilibrium $F(v) = c T v$ with $v in D(T)$ and $c ≠ 0$, the inclusion $c T v = F(v) in D(T)$ therefore gives $T v = c^(-1) F(v) in D(T)$. Applying @goldstone-eq then yields $J(v) T v = T(c T v) = c T(T v)$, and subtracting $c T(T v)$ gives $(J(v) - c T) T v = 0$.
]

When $F : Y → X$ is a differential operator losing derivatives between Banach spaces $Y subset.eq X$, the same difference-quotient argument carries over directly whenever $s mapsto g(s) u$ is differentiable in $Y$, distinguishing the generators $T_Y$ on $Y$ and $T_X$ on $X$ to give $J(u) T_Y u = T_X F(u)$. For a differentiable affine symmetry $g(s) u = A(s) u + b(s)$ with $B = A'(0)$ and $c_0 = b'(0)$, the generator is $T(u) = B u + c_0$, and equivariance $F(g(s) u) = A(s) F(u)$ differentiates to $J(u) T(u) = B F(u)$. Pure constant shifts ($A(s) = I$, $B = 0$), such as a constant gauge shift $ψ mapsto ψ + s$ of the surface velocity potential in potential water waves, therefore satisfy $J(u) c_0 = 0$ everywhere. By contrast, a Galilean velocity boost in shallow-water or Euler equations acts in space-time by shifting both velocity and the spatial frame $x mapsto x - c t$, rather than commuting with the fixed-frame residual $F$ alone.

When $T(u_*) ≠ 0$, continuation and periodic-orbit solvers remove the continuous orbit freedom locally by appending one real orthogonality phase condition $chevron.l u - u_("ref"), T(u_("ref")) chevron.r = 0$ per independent continuous symmetry (using a real inner product on complex state spaces). Provided the transversality condition $chevron.l T(u), T(u_("ref")) chevron.r ≠ 0$ holds, this hyperplane cuts the group orbit locally uniquely near $u_("ref")$, see @Budanur2015 and #cite(<Beyn2014a>,supplement:[pp. 106–107, 114–115]). Moreover, the corresponding bordered Jacobian is nonsingular whenever the kernel of $J(u)$ is spanned by the group tangents and the matching cokernel condition holds, see #cite(<Beyn2014a>,supplement:[pp. 114–115, 128]).

== Matrix-free tangents, adjoints and Taylor jets <operators>

Discretised water-wave equations frequently hold tens of thousands of degrees of freedom, and boundary-integral or Dirichlet–Neumann operators are dense. Forming an explicit Jacobian matrix is therefore expensive or impossible. WaterWaveBase specifies four non-mutating matrix-free verbs: #name("residual") returns $F(u)$, #name("jacobian_action") returns the directional Fréchet derivative $J(u) v = D F(u)[v]$, #name("adjoint_action") returns the adjoint action $J(u)^* w$, and #name("taylor_jet") evaluates higher-order Taylor coefficients along a ray or a truncated power series.

On a Hilbert state space with inner product $chevron.l dot, dot chevron.r$, the adjoint operator is defined uniquely by the pairing identity
$ chevron.l J(u) v, w chevron.r = chevron.l v, J(u)^* w chevron.r $ <adjoint-pairing>
for every tangent $v$ and cotangent $w$. On a uniform periodic real grid with the Euclidean inner product this reduces to the matrix transpose. On a non-uniform finite-volume, finite-element or spectral-element grid where the physical $L^2$ inner product carries a symmetric (or Hermitian) positive definite mass matrix $M$, $chevron.l a, b chevron.r_M = a^H M b$, @adjoint-pairing yields
$ J(u)^* = M^(-1) J(u)^H M $ <weighted-adjoint>
for a complex-linear (or real-linear, with $J(u)^H = J(u)^T$) operator $J(u)$. Non-holomorphic complex wave equations whose linearisation couples $v$ and its complex conjugate $overline(v)$, such as the cubic nonlinear Schrödinger equation for water-wave envelopes in #cite(<Zakharov1968>,supplement:[p. 192, Eqs. (2.8)–(2.9)]) and #cite(<Hasimoto1972>,supplement:[p. 807, Eq. (4.5)]), are real-linear and satisfy @adjoint-pairing under the real pairing $"Re" chevron.l a, b chevron.r_M$. Because $M$ differs from the identity on stretched or unstructured meshes, solvers using weighted inner products must state the pairing they implement and verify @adjoint-pairing to machine precision.

Higher-order path following by the asymptotic numerical method, see #cite(<Najah1998>,supplement:[pp. 31–33]), evaluates the Taylor expansion of $F(U(ε))$ along a truncated power series $U(ε) = sum_(k=0)^p U_k ε^k$ by calling `taylor_jet(problem, series)` to obtain $(F_0, F_1, …, F_p)$ satisfying
$ F(sum_(k=0)^p U_k ε^k) = sum_(k=0)^p F_k ε^k + O(ε^(p+1)) $ <anm-jet>
whenever $F$ is locally $C^(p+1)$ (or has a locally Lipschitz $p$-th derivative; ordinary $C^p$ regularity yields remainder $o(ε^p)$). Bifurcation normal-form coefficients need symmetric multilinear derivatives $D^2 F(u)[v, w]$ and $D^3 F(u)[v, w, z]$. Along a straight ray $U(ε) = u + ε v$, `taylor_jet(problem, u, v, p)` returns the scaled univariate coefficients
$ F_k (v) = 1/(k!) D^k F(u)[v, …, v], quad 0 ⩽ k ⩽ p, $ <ray-jet>
so that $F_0 (v) = F(u)$ and $F_1 (v) = J(u) v$. Using Taylor coefficients rather than unscaled derivatives avoids factorial overflow at high order and keeps Cauchy products free of binomial weights. The next proposition shows how the full bilinear and trilinear forms follow directly from @ray-jet without introducing extra solver verbs.

#proposition[Let $F$ be three times continuously Fréchet differentiable at $u$, and let $F_k (v)$ be the univariate Taylor coefficients of @ray-jet. Then for every triple of directions $v, w, z$,
$ D^2 F(u)[v, w] &= 1/2 (F_2 (v + w) - F_2 (v - w)), \
  D^3 F(u)[v, w, z] &= 1/4 (F_3 (v + w + z) - F_3 (v + w - z) - F_3 (v - w + z) - F_3 (-v + w + z)). $ <polarization-eq>] <polarization>

#proof[
Write $B[a, b] = D^2 F(u)[a, b]$ and $C[a, b, c] = D^3 F(u)[a, b, c]$. Because $F$ is three times continuously Fréchet differentiable at $u$, both $B$ and $C$ are symmetric multilinear forms. Expanding $F_2 (v + w) = 1/2 B[v + w, v + w]$ by bilinearity and symmetry gives
$ F_2 (v + w) = 1/2 B[v, v] + B[v, w] + 1/2 B[w, w]. $
Replacing $w$ by $-w$ reverses only the cross term, giving
$ F_2 (v - w) = 1/2 B[v, v] - B[v, w] + 1/2 B[w, w]. $
Subtracting the second identity from the first eliminates both diagonal terms and leaves $F_2 (v + w) - F_2 (v - w) = 2 B[v, w]$. Dividing by two gives the first line of @polarization-eq.

For the third derivative, take signs $σ_1, σ_2, σ_3 in {-1, 1}$ and expand $6 F_3 (σ_1 v + σ_2 w + σ_3 z) = C[σ_1 v + σ_2 w + σ_3 z, σ_1 v + σ_2 w + σ_3 z, σ_1 v + σ_2 w + σ_3 z]$ by trilinearity and symmetry. Using $σ_j^2 = 1$ and $σ_j^3 = σ_j$ for each $j in {1, 2, 3}$, we obtain
$ 6 F_3 (σ_1 v + σ_2 w + σ_3 z) &= σ_1 (C[v, v, v] + 3 C[w, w, v] + 3 C[z, z, v]) \
  &quad + σ_2 (C[w, w, w] + 3 C[v, v, w] + 3 C[z, z, w]) \
  &quad + σ_3 (C[z, z, z] + 3 C[v, v, z] + 3 C[w, w, z]) + 6 σ_1 σ_2 σ_3 C[v, w, z]. $
Now form the alternating linear combination over the four sign triples $(σ_1, σ_2, σ_3)$ equal to $(1, 1, 1)$, $(1, 1, -1)$, $(1, -1, 1)$ and $(-1, 1, 1)$ with respective weights $(+1, -1, -1, -1)$. The weighted sums of the three individual signs vanish:
$ 1 - 1 - 1 - (-1) = 0, quad 1 - 1 - (-1) - 1 = 0, quad 1 - (-1) - 1 - 1 = 0. $
Hence every pure and paired term cancels identically. The triple product $σ_1 σ_2 σ_3$ takes the values $1, -1, -1, -1$ on the four triples, so its weighted sum equals $1 - (-1) - (-1) - (-1) = 4$. Therefore
$ 6 (F_3 (v + w + z) - F_3 (v + w - z) - F_3 (v - w + z) - F_3 (-v + w + z)) = 24 C[v, w, z]. $
Dividing both sides by $24$ yields the second line of @polarization-eq.
]

== Reversing a trajectory with bounded memory <checkpointing>

Adjoint sensitivity analysis and variational data assimilation propagate a cotangent state backwards from final step $m$ to initial step $0$. Because each nonlinear reverse step from $k + 1$ back to $k$ requires the forward state $u_k$, storing the entire trajectory consumes memory proportional to $m$, which quickly exhausts graphics-card memory on fine two- and three-dimensional meshes. Optimal binomial checkpointing trades extra unrecorded forward steps for a bounded budget of $s$ simultaneously stored state snapshots, see #cite(<Griewank2000>,supplement:[pp. 19–35]) and #cite(<Griewank2003>,supplement:[pp. 350–359]).

Define the binomial capacity #name("binomial_capacity") for integers $s, t$ by
$ β(s, t) = cases(binom(s + t, s) & quad "if" s ⩾ 0 "and" t ⩾ 0, 0 & quad "otherwise.") $ <binomial-cap>
Whenever $(s, t) ≠ (0, 0)$ with $s ⩾ 0$ and $t ⩾ 0$, the binomial coefficients obey Pascal's identity
$ β(s, t) = β(s - 1, t) + β(s, t - 1). $ <pascal>
We work in the serial equal-storage reversal model of #cite(<Griewank2003>,supplement:[p. 353, Lemma 4.1]): every state snapshot occupies one slot of uniform size, every step $k → k + 1$ is executed once with local recording and immediately reversed (giving $m$ recorded forward steps and $m$ reverse steps regardless of the schedule), and the objective minimises the count of extra unrecorded forward steps (matching runtime when forward steps have equal cost). When $m ⩾ 2$, the initial checkpoint stores $u_0$, and each forward sweep preceding a reverse step after the first begins by restoring the most recent checkpoint, so checkpoints are read $m - 1$ times (#cite(<Griewank2000>,supplement:[p. 25])). By checkpoint persistence (#cite(<Griewank2003>,supplement:[p. 353, Lemma 4.1])), for $s ⩾ 2$ and $m ⩾ 2$ an optimal schedule keeps $u_0$ until the very end and chooses a second checkpoint at some step $k in {1, …, m - 1}$, advancing $k$ unrecorded forward steps to $u_k$, reversing the right subchain of length $m - k$ with the remaining $s - 1$ slots, restoring $u_0$, and reversing the left subchain of length $k$ with all $s$ slots available again. The minimal count $p(m, s)$ of extra unrecorded forward steps therefore satisfies the Bellman recurrence
$ p(1, s) &= 0, quad p(m, 1) = (m(m - 1))/2, \
  p(m, s) &= min_(1 ⩽ k ⩽ m - 1) (k + p(k, s) + p(m - k, s - 1)) quad (m ⩾ 2, s ⩾ 2). $ <bellman>

#theorem[For every integer $m ⩾ 1$ and $s ⩾ 1$, let $t ⩾ 0$ be the unique integer satisfying $β(s, t - 1) < m ⩽ β(s, t)$. Then the minimal number of extra unrecorded forward steps solving @bellman is
$ p(m, s) = t m - β(s + 1, t - 1). $ <revolve-opt>] <binomial-optimal>

#proof[
For any fixed $s ⩾ 1$, we have $β(s, -1) = 0$, $β(s, 0) = 1$ and, by @pascal, $β(s, r) - β(s, r - 1) = β(s - 1, r) ⩾ 1$ for every $r ⩾ 0$. Thus $r mapsto β(s, r)$ is strictly increasing and unbounded, so each $m ⩾ 1$ determines a unique integer $t ⩾ 0$ with $β(s, t - 1) < m ⩽ β(s, t)$. Denote the right side of @revolve-opt by $P(m, s) = t m - β(s + 1, t - 1)$.

First compute the forward difference $Δ P(m, s) = P(m + 1, s) - P(m, s)$ for every $m ⩾ 1$ and $s ⩾ 1$. Let $t ⩾ 0$ be the unique index with $β(s, t - 1) < m ⩽ β(s, t)$. If $m < β(s, t)$, then $m + 1$ shares the same index $t$, and
$ Δ P(m, s) = t(m + 1) - β(s + 1, t - 1) - (t m - β(s + 1, t - 1)) = t. $
If $m = β(s, t)$, then $β(s, t) < m + 1 ⩽ β(s, t + 1)$ gives $m + 1$ the index $t + 1$, so
$ Δ P(β(s, t), s) &= (t + 1)(β(s, t) + 1) - β(s + 1, t) - (t β(s, t) - β(s + 1, t - 1)) \
  &= t + 1 + β(s, t) - (β(s + 1, t) - β(s + 1, t - 1)). $
By @pascal we have $β(s + 1, t) - β(s + 1, t - 1) = β(s, t)$, which cancels the third term and leaves $Δ P(β(s, t), s) = t + 1$. Combining both cases shows that for every integer $r ⩾ 1$,
$ Δ P(m, s) = r quad "whenever" quad β(s, r - 1) ⩽ m < β(s, r). $ <forward-diff>
In particular, $m mapsto Δ P(m, s)$ is nondecreasing on $m ⩾ 1$, so $m mapsto P(m, s)$ is discrete convex. Moreover, @pascal shows that at the left boundary $m = β(s, r - 1)$ with $r ⩾ 1$,
$ (r - 1) β(s, r - 1) - β(s + 1, r - 2) &= r β(s, r - 1) - (β(s + 1, r - 2) + β(s, r - 1)) \
  &= r β(s, r - 1) - β(s + 1, r - 1), $
so the linear formula $P(m, s) = r m - β(s + 1, r - 1)$ holds on the entire closed interval $β(s, r - 1) ⩽ m ⩽ β(s, r)$ for every $r ⩾ 1$ (and also at $m = 1$, $r = 0$, where $0 dot 1 - β(s + 1, -1) = 0$).

Now prove $p(m, s) = P(m, s)$ by induction in lexicographical order on $(s, m)$. For $s = 1$, we have $β(1, r) = r + 1$, so $t = m - 1$ and
$ P(m, 1) = (m - 1) m - β(2, m - 2) = m(m - 1) - (m(m - 1))/2 = (m(m - 1))/2 = p(m, 1). $
For $m = 1$ and any $s ⩾ 1$, we have $β(s, -1) = 0 < 1 = β(s, 0)$, so $t = 0$ and $P(1, s) = 0 - β(s + 1, -1) = 0 = p(1, s)$.

For the induction step, fix $s ⩾ 2$ and $m ⩾ 2$, let $t ⩾ 1$ be the unique integer with $β(s, t - 1) < m ⩽ β(s, t)$, and assume $p(m', s') = P(m', s')$ for all $s' < s$ and for $s' = s$ with $m' < m$. The Bellman objective in @bellman then equals
$ Φ(k) = k + P(k, s) + P(m - k, s - 1), quad 1 ⩽ k ⩽ m - 1. $
Its forward difference for $1 ⩽ k ⩽ m - 2$ is
$ Φ(k + 1) - Φ(k) = 1 + Δ P(k, s) - Δ P(m - k - 1, s - 1). $
Because $Δ P(k, s)$ is nondecreasing in $k$ and $Δ P(m - k - 1, s - 1)$ is nonincreasing in $k$, the difference $Φ(k + 1) - Φ(k)$ is nondecreasing in $k$, so $Φ$ is discrete convex on ${1, …, m - 1}$. Any integer $k_* in {1, …, m - 1}$ satisfying $Φ(k_*) - Φ(k_* - 1) ⩽ 0$ (when $k_* > 1$) and $Φ(k_* + 1) - Φ(k_*) ⩾ 0$ (when $k_* < m - 1$) is therefore a global minimiser of $Φ$.

Consider the interval of integers $k in [L, U]$ with endpoints
$ L &= max(1, β(s, t - 2), m - β(s - 1, t)), \
  U &= min(m - 1, β(s, t - 1), m - β(s - 1, t - 1)). $
Check that $L ⩽ U$ by comparing every lower bound against every upper bound using @pascal and $β(s, t - 1) < m ⩽ β(s, t)$: we have $1 ⩽ m - 1$ since $m ⩾ 2$, $1 ⩽ β(s, t - 1)$ since $t ⩾ 1$, and $1 ⩽ m - β(s - 1, t - 1)$ since $m > β(s, t - 1) ⩾ β(s - 1, t - 1)$; next $β(s, t - 2) ⩽ β(s, t - 1) < m$ gives $β(s, t - 2) ⩽ m - 1$, $β(s, t - 2) ⩽ β(s, t - 1)$, and $β(s, t - 2) + β(s - 1, t - 1) = β(s, t - 1) < m$ gives $β(s, t - 2) ⩽ m - β(s - 1, t - 1)$; finally $m - β(s - 1, t) ⩽ m - 1$ since $β(s - 1, t) ⩾ 1$, $m - β(s - 1, t) ⩽ β(s, t) - β(s - 1, t) = β(s, t - 1)$, and $m - β(s - 1, t) ⩽ m - β(s - 1, t - 1)$. Hence the interval $[L, U]$ is nonempty.

Pick any integer $k_* in [L, U]$. Then $β(s, t - 2) ⩽ k_* ⩽ β(s, t - 1)$ and $β(s - 1, t - 1) ⩽ m - k_* ⩽ β(s - 1, t)$. If $k_* > 1$, then $k_* - 1 < β(s, t - 1)$ implies $Δ P(k_* - 1, s) ⩽ t - 1$ by @forward-diff, while $m - k_* ⩾ β(s - 1, t - 1)$ implies $Δ P(m - k_*, s - 1) ⩾ t$, giving $Φ(k_*) - Φ(k_* - 1) = 1 + Δ P(k_* - 1, s) - Δ P(m - k_*, s - 1) ⩽ 0$. If $k_* < m - 1$, then $k_* ⩾ β(s, t - 2)$ implies $Δ P(k_*, s) ⩾ t - 1$ (including when $t = 1$, where $k_* ⩾ 1 = β(s, 0)$ yields $Δ P(k_*, s) ⩾ 1 > 0$), while $m - k_* - 1 < β(s - 1, t)$ implies $Δ P(m - k_* - 1, s - 1) ⩽ t$, giving $Φ(k_* + 1) - Φ(k_*) = 1 + Δ P(k_*, s) - Δ P(m - k_* - 1, s - 1) ⩾ 0$. Thus $k_*$ minimises $Φ$ over ${1, …, m - 1}$.

Evaluating $Φ(k_*)$ using the closed-interval linear formulas established above gives
$ p(m, s) = Φ(k_*) &= k_* + ((t - 1) k_* - β(s + 1, t - 2)) + (t(m - k_*) - β(s, t - 1)) \
  &= t m - (β(s + 1, t - 2) + β(s, t - 1)) = t m - β(s + 1, t - 1) = P(m, s), $
where the last equality applies @pascal. This completes the induction.
]

@binomial-optimal reveals two distinct scaling regimes (#cite(<Griewank2003>,supplement:[pp. 351, 358])). For a fixed snapshot budget $s$, $β(s, t) = t^s\/s! + O(t^(s-1))$ gives $t = (s! m)^(1\/s) + O(1)$ and $β(s + 1, t - 1) = t\/(s + 1) dot β(s, t)$, so
$ p(m, s) tilde.op s/(s + 1) (s!)^(1\/s) m^(1 + 1\/s), quad (p(m, s))/m = Θ(m^(1\/s)) $ <fixed-budget-scaling>
as $m → ∞$, appearing as straight lines of slope $1\/s$ in logarithmic coordinates (@fig-checkpointing). Conversely, letting the snapshot budget grow logarithmically with the horizon achieves simultaneous logarithmic growth of both storage and relative recomputation cost: choosing $s = t = ceil(log_2 m)$ satisfies $β(s, s) = binom(2s, s) ⩾ 2^s ⩾ m$, so $p(m, s)\/m ⩽ ceil(log_2 m)$.

Among all forward-optimal schedules achieving @revolve-opt, Proposition 2 of #cite(<Griewank2000>,supplement:[pp. 30–34]) shows that the minimal number of checkpoint writes for $m ⩾ 2$ is
$ q(m, s) = cases(β(s - 1, t - 1) & quad "if" m ⩽ β(s, t - 1) + β(s - 1, t - 1), m - β(s, t - 1) & quad "otherwise.") $ <revolve-writes>
When $m = 1$, WaterWaveBase requires no checkpoint and records $q = 0$ (avoiding the unused initial save counted for $m = 1$ in #cite(<Griewank2000>,supplement:[p. 31]), whereas for every $m ⩾ 2$ the counts agree identically). For $m > 2$ and $s > 1$, the function #name("checkpoint_schedule") selects the Griewank–Walther split point (#cite(<Griewank2000>,supplement:[p. 34]))
$ hat(m) = cases(β(s, t - 2) & "if" m ⩽ β(s, t - 1) + β(s - 2, t - 1), β(s, t - 1) & "if" m ⩾ β(s, t) - β(s - 3, t), m - β(s - 1, t - 1) - β(s - 2, t - 1) & "otherwise,") $ <revolve-split>
which achieves @revolve-opt and @revolve-writes simultaneously. The constructor #name("CheckpointingPlan") computes $t$, $p(m, s)$, $q(m, s)$ and the restore count $m - 1$ in widened integer arithmetic without allocation, and #name("checkpoint_schedule") emits the exact sequence of #name("CheckpointAction") values iteratively without deep recursion. Each action carries `kind` in `{:advance, :store, :restore, :reverse}` together with `(step, target, slot)`: `:advance` steps forward without recording from `step` to `target > step` (`slot == 0`), `:store` and `:restore` write or reload the state at `step == target` in `1`-based `slot`, and `:reverse` executes one recorded forward step from `step` to `target == step + 1` followed immediately by its reverse adjoint step (`slot == 0`).

#drawing("checkpointing",placement:none,width:98%,caption:[Left: optimal binomial checkpointing schedule for $m = 10$ steps with $s = 3$ snapshots (`CheckpointingPlan(10, 3)`), placing initial checkpoints at steps $0, 4, 7$, taking $15$ extra unrecorded forward steps, $6$ checkpoint writes and $9$ restores while reversing steps $9$ down to $0$ in descending order. Right: optimal recomputation ratio $p(m, s)\/m$ against horizon $m$ for fixed budgets $s = 2, 4, 8, 16, 32$, following the power law $Θ(m^(1\/s))$ of @fixed-budget-scaling with slopes $1\/s$ that flatten rapidly as $s$ grows logarithmically with $m$.]) <fig-checkpointing>

#figure(kind:table,placement:none,numbers-table("checkpointing",compact:true),caption:[Exact optimal binomial checkpointing counts returned by `CheckpointingPlan(m, s)` across representative time horizons and snapshot budgets. Even one million steps reverse with $32$ snapshots at a recomputation ratio of #number("millionRatio").]) <checkpointing-table>

== A worked symmetry, jet and adjoint check <adjoint-example>

The short program below couples all three contracts on a nonlinear anharmonic wave oscillator. It declares time reversal, checks anti-equivariance $F(R z) = -R F(z)$ through #name("symmetries") and #name("apply_symmetry"), evaluates the exact third-order Taylor jet, and computes the exact reverse-mode gradient over $32$ steps using only $4$ checkpoint slots through #name("checkpoint_schedule") and #name("adjoint_action").

#example("adjoint")
