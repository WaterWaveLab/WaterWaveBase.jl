// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= How fast does a wave travel? <linear>

A gauge records the passage of individual crests. An array of gauges can also follow the arrival of a group of crests. The first speed is $c$, the second $c_g$. Even in still water these can differ by a factor of two. All formulas in this section concern the linearisation at rest over a horizontal bed, with no current, no imposed pressure and no dissipation.

== From the surface equations to frequency <frequency>

Scale $η,ψ$ by a common small amplitude. To first order evaluate the extension at the undisturbed surface. Indeed, shifting the trace or its normal derivative from zero to $η$ multiplies a first-order derivative by a first-order elevation. The change of normal multiplies a first-order velocity by a first-order slope. Also $J=1+O(abs(∇η)^2)$. Retaining only linear terms in @system gives
$ η_t=G(0)ψ, quad ψ_t=-g η + τ Δ η, quad τ=σ/ρ. $ <linear-system>
For the horizontal factor $exp(i bold(k) dot X)$ with $k=abs(bold(k))>0$, a unit surface trace gives the vertical problem $f''=k^2 f$, $f(0)=1$ and $f'(-d)=0$. Thus
$ f(z)=cosh(k(z+d))/cosh(k d), quad f'(0)=k tanh(k d)=M. $
In deep water decay selects $e^(k z)$ with $M=k$. Each Fourier coefficient therefore satisfies $hat(η)_t=M hat(ψ)$ and $hat(ψ)_t=-(g+τ k^2)hat(η)$. Elimination gives the positive branch
$ ω^2=(g k+τ k^3)tanh(k d), quad ω>0. $ <dispersion>
For the mode with phase $θ=bold(k) dot X-ω t$ the corresponding real pair is
$ η=a cos θ, quad ψ=(a ω)/M sin θ. $ <travelling>
Differentiating at fixed $X$ gives $η_t=a ω sin θ$ and confirms the phase sign used at the first gauge. At $k=0$ the trace is spatially constant, $M=0$ and the elevation is constant. The mean potential may drift in the chosen gauge. The zero frequency describes no oscillation.

For gravity alone Laplace stated this dispersion relation in 1776, Poisson derived it soundly in 1818 and Airy gave the theory its usual form in 1841, see #cite(<Craik2004>,supplement:[pp. 3, 6, 19]). Thomson first analysed capillary ripples in 1871, see #cite(<Craik2005>,supplement:[p. 36]), and both restoring mechanisms stand together in #cite(<Whitham1974>,supplement:[p. 403, Eq. (12.1)]). See #cite(<Lannes2013>,supplement:[pp. 15, 22, Eqs. (1.22)–(1.23), (1.33)]) for the frequency and group velocity.

== A check on amplitude <partition>

The spatial means of $sin^2 θ$ and $cos^2 θ$ over one period are both one half. By @green the mean kinetic energy is $ρ a^2 ω^2/(4M)$. Expanding $J$ to second order gives the mean potential energy $(ρ g+σ k^2)a^2/4$. These agree by @dispersion. A standing wave need not have this partition at each instant.

There is a second check that distinguishes propagation directions. Choose the axis along the wave. The mean horizontal momentum to quadratic order from @impulse is
$ overline(P) = ρ overline(η ∂_x ψ) = (ρ a^2 k ω)/(2 M). $
Here the bar means an integral per horizontal area. Dividing the total mean energy by this momentum gives $ω/k$. Reversing the phase velocity reverses the sign of the momentum while preserving both energies. This is why an energy check alone missed the error at the first gauge.

== From a period to a wavelength <period>

A gauge in 15 metres of water records a swell with a period of 12 seconds. This gives the frequency $ω$, and a model asks for the wavenumber $k$. The function #name("wavenumber") inverts @dispersion with the inputs of #name("linear_dispersion").

#example("swell")

A long wave would cover $T sqrt(g d)=#number("swellLong")$ metres in one period, ten more than the true wavelength. It would give $k d=#number("swellLongDepth")$, below the limit #number("kdvOne") of @limits-table up to which the equation of Korteweg and de Vries (see #cite(<Boussinesq1877>,supplement:[p. 360]) and #cite(<Korteweg1895>,supplement:[p. 428])) moves a small wave with an error of less than one per cent. The true value lies above this limit.

#proposition[Let $F(k)$ be the right side of @dispersion with $g>0$, $τ ⩾ 0$ and $0<d ⩽ ∞$. For each $ω ⩾ 0$ exactly one $k ⩾ 0$ satisfies $F(k)=ω^2$. For $ω>0$ it lies between $2^(s-4)$ and $2^(s+4)$ with an integer $s$ that depends on the binary exponents of the data alone.] <bracket>

#proof[
The function $F$ is continuous and increases from zero to infinity, also at infinite depth, where the hyperbolic tangent is one. This gives the first statement. Write each positive number as $u=m_u thin 2^(e_u)$ with $1\/2 ⩽ m_u < 1$. Let $k=2^t$. Replace each factor $m_u$ by one and $tanh(k d)$ by $min(1,2^(t+e_d))$. The larger of the two terms of $F(k)\/ω^2$ then becomes
$ P(t) = max(2^(t-G), 2^(3t-C)) min(1,2^(t+e_d)), quad G=2e_ω-e_g, quad C=2e_ω-e_σ+e_ρ. $
Without surface tension the second power is absent, and at infinite depth the last factor is one. At finite depth the gravity term is at least one when both $2^(t-G)$ and $2^(2t-G+e_d)$ are, and likewise for the capillary term with $2^(3t-C)$ and $2^(4t-C+e_d)$. Thus $P$ first reaches one at
$ t_* = min(max(G,(G-e_d)/2),max(C/3,(C-e_d)/4)). $
Set $s=floor(t_*)$. Each unit of $t$ at least doubles $P$, so $P(s) ⩽ 1$ gives $P(s-4) ⩽ 1\/16$, and $P(s+1) ⩾ 1$ gives $P(s+4) ⩾ 8$.

It remains to compare $P$ with $F$. For $x ⩾ 0$ we have $min(1,x)\/2 ⩽ tanh x ⩽ min(1,x)$, since $tanh$ is concave with slope one at zero and $tanh 1 > 1\/2$. With $1\/2 ⩽ m_d < 1$ this places $tanh(k d)$ between a quarter and the whole of its substitute. Also $1\/2 ⩽ m_g < 1$, $1\/2 < m_σ\/m_ρ < 2$ and $1\/4 ⩽ m_ω^2 < 1$. The larger term is therefore at least $P\/8$, and the two terms together are at most $(1+2) dot 4 P$,
$ P(t)/8 ⩽ F(2^t)/ω^2 ⩽ 12 P(t). $
At $t=s-4$ the right side is at most $3\/4$, and at $t=s+4$ the left side is at least one. The root lies between.
]

#remark[The binary half-width $4$ in @bracket is sharp on both sides among integer powers of two. On the upper side, taking gravity alone ($σ = 0$) with $m_g = 1\/2$, $m_d = 1\/2$, $m_ω → 1$ and $s + e_d = -3$ yields $F(2^(s + 3))\/ω^2 → 2 tanh(1\/2) approx 0.924 < 1$, so $2^(s + 3)$ fails to bracket the root from above. On the lower side, taking deep water with tied gravity and capillary branches, $m_ω = 1\/2$, $m_g → 1$, $m_σ → 1$ and $m_ρ = 1\/2$ yields $F(2^(s - 3))\/ω^2 → 3\/2 > 1$, so $2^(s - 3)$ fails to bracket the root from below.] <bracket-sharp>

The root can now be found without squaring the frequency. The method and its limits are given in @scaled-root and the measured errors in @inverse-test.

== How is the root found without forming the square? <scaled-root>

A short period can give a finite wavenumber even when $ω^2$ overflows. The bracket of @bracket lets us search in a small interval regardless of the units. Use $p=53$ bits for the three machine types, widening `Float16` and `Float32` after input conversion. For `BigFloat` use the working precision. Widen the integers before doubling $e_ω$ and forming $G,C$.

Put $k=2^s y$, $1\/16 ⩽ y ⩽ 16$. For finite depth put $r=s+e_d$, $h=min(0,r)$ and $φ(y)=2^(-h) tanh(m_d 2^r y)$. For infinite depth take $h=0$, $φ=1$ and omit the depth terms from $t_*$, so that only $G$ and, with tension, $C\/3$ compete. Division by $2^(2e_ω)$ now gives
$ (A+B y^2)y φ(y)=m_ω^2, quad A=m_g 2^(s+h-G), quad B=m_σ/m_ρ 2^(3s+h-C). $ <root-scaled>
Without tension take $B=0$. Both active exponents are nonpositive because $P(s) ⩽ 1$. Compare the two sides at the midpoint and keep the half containing the root. If they are equal, the midpoint is the answer. Otherwise it is the midpoint after $p+8$ halvings. The first interval is shorter than $16$ and the root is at least $1\/16$, so in exact arithmetic the final width relative to the root is less than $16^2 dot 2^(-p-8)=2^(-p)$. Rounded comparisons can change the last digits. The shift $s$ must fit a machine integer and the restored result must stay positive and finite in the requested type. Otherwise change units or use a wider type. Zero frequency gives zero directly.

*What may we discard?* The following bounds concern the replacements in @root-scaled before rounding. Put $ξ=m_d 2^r y$, which is $k d$. Since $tanh ξ ⩽ min(ξ,1)$, we have $φ ⩽ 16$. Drop a coefficient whose exponent is below $-2p-16$. Its contribution is smaller than $2 dot 2^(-2p-17) dot 16^4=2^(-2p)$, even for the cubic term. The right side of @root-scaled is at least $1\/4$, so by @residual the root moves by less than the part $4 dot 2^(-2p)$ of itself. At least one coefficient remains since $P(s+1) ⩾ 1$ and one unit of exponent increases $P$ at most sixteenfold.

For $r < -p-5$ use $φ=m_d y$. Indeed $ξ < 2^(-p-2)$ and $ξ-tanh ξ=integral_0^ξ tanh^2 t dif t ⩽ ξ^3\/3$. The relative error is at most $ξ^2/(3-ξ^2)<2^(-2p)$. For $r>p+5$ take $φ=1$. Then $ξ ⩾ 2^(p+1)$ and the relative error $2/(exp(2ξ)-1)$ is below $1/ξ^2$ by the quadratic term of the exponential.

== How close is the computed wavelength? <inverse-test>

A small residual need not mean an accurate root of a flat curve. Here it does. Let $k$ solve @dispersion at positive frequency and let $u>0$ be a trial value.

#proposition[The relative error of a trial wavenumber satisfies
$ abs(u-k)/k ⩽ abs(F(u)-ω^2)/ω^2. $] <residual>

#proof[
The function $F(u)\/u=(g+τ u^2)tanh(u d)$ never decreases. For $u ⩾ k$ this gives $F(u)\/F(k) ⩾ u\/k ⩾ 1$. For $u ⩽ k$ both inequalities reverse. Subtracting one proves the bound. In deep water with gravity alone there is equality.
]

To measure the error, start at the computed value $k_0$ and take Newton steps with 1024 bits on the original equation. For $t=tanh(u d)$ the update is
$ u ← u - (F(u)-ω^2)/((g+3τ u^2)t+(g u+τ u^3)d(1-t^2)). $
In deep water use $t=1$ and omit the last term. Before each update check the residual of @residual. Accept a reference when the computed relative residual is at most $2^(-950)$, or report failure if none passes in fourteen checks. This is a numerical check of the reference. The bound itself concerns the true residual.

#figure(kind:table,placement:none,numbers-table("inverse",compact:true),caption:[Largest distance from the reference in units of the spacing `eps` at the returned wavenumber. The limits are the first and last binary exponents of the frequency. The last row uses 256 bits for the inversion.]) <inverse-results>

@inverse-results gives the largest distances found. Take $ω=2^(j\/8)$ with $j\/8$ in the indicated range in steps of one eighth, including both ends. For each frequency take $g=ρ=1$, $d=1$ and $∞$, and $σ=0,1\/16,16$. Use the same rounded inputs in the reference. The short types stayed within half a spacing in this survey. The ranges keep the roots representable, even for deep gravity waves where $k=ω^2$. They give no guarantee of correct rounding on other data. If the computed $k_0$ has the relative error $abs(k_0-k)\/k ⩽ δ<1$, then its wavelength $2π\/k_0$ has the relative error $abs(k-k_0)\/k_0 ⩽ δ\/(1-δ)$, because $k_0 ⩾ (1-δ)k$.

== Why can a crest run through a packet? <packet>

Follow a point of constant phase in the direction of $bold(k)$. Differentiation gives its speed $c=ω/k$. Now take two waves of equal amplitude travelling along $x$ with wavenumbers $k_±=k±δ$, $0<δ<k$, and frequencies $ω_±$ (the superposition argument posed by Stokes in 1876 and developed by Reynolds and Rayleigh, see #cite(<Craik2005>,supplement:[p. 36])). The sum of their elevations divided by twice the amplitude is
$ cos(δ x - (ω_+ - ω_-)/2 t) cos(k x - (ω_+ + ω_-)/2 t). $
The first factor modulates the second (@fig-beats). Its maxima move at $(ω_+ - ω_-)/(2δ)$, which tends to $c_g=ω'(k)$ as $δ$ tends to zero. For a narrow band, Taylor expansion around $k$ gives this same translation of the modulation while the quadratic phase remainder is small. More precisely, for offsets at most $δ$ the neglected phase is at most $abs(t)δ^2 max abs(ω'')/2$ on the band. A broad pulse can spread.

#drawing("beats",width:94%,placement:none,caption:[Two deep-water gravity waves with $g=1$ and wavenumbers $1±1\/32$. The dashed curves enclose their sum divided by two. The dotted line follows one carrier phase. The envelope centre covers about half that distance.]) <fig-beats>

== The depth and capillary contributions <ratio>

Write $ξ=k d$ for relative depth and $χ=τ k^2/g$ for the ratio of capillary to gravitational restoring force. The capillary share of the restoring coefficient is $s=χ/(1+χ)$. Taking the logarithmic derivative of @dispersion and using $2 sinh ξ cosh ξ=sinh(2ξ)$ gives
$ c_g/c = (k ω')/ω = 1/2 + s + ξ/sinh(2ξ). $ <quotient>
For infinite depth omit the last term. This formula also proves that frequency increases strictly with $k$. For fixed $k>0$ it increases with finite depth too, since $tanh ξ$ has strictly positive derivative. In the ratio the depth term instead decreases. Indeed $2ξ cosh(2ξ)-sinh(2ξ)$ vanishes at zero and has derivative $4ξ sinh(2ξ)>0$, so the quotient rule gives a negative derivative for $ξ/sinh(2ξ)$.

The identity $k c'=c_g-c$ locates every stationary crest speed by asking when the packet keeps up with it. To decide whether that happens once or several times, we next examine the limits and the curvature.

== What happens at the two ends of the spectrum? <limits>

At finite depth put $B=τ/(g d^2)$, so $χ=B ξ^2$. The squared phase speed divided by $g d$ is $(1+B ξ^2)tanh(ξ)/ξ$. Dividing the power series for $sinh ξ$ by that of $cosh ξ$ gives $tanh ξ=ξ-ξ^3/3+2ξ^5/15+O(ξ^7)$. Hence
$ c^2/(g d) = 1+(B-1/3)ξ^2 + (2/15-B/3)ξ^4+O(ξ^6). $ <shallow>
Both speeds tend to $sqrt(g d)$. Their leading relative corrections are $(B-1\/3)ξ^2/2$ for a crest and three times that for a packet, by differentiating $k c$. At $B=1\/3$ the coefficient of $ξ^4$ in @shallow is $1\/45$, so these corrections begin with $ξ^4/90$ and $ξ^4/18$.

As $ξ$ grows, $1-tanh ξ=2/(e^(2ξ)+1)$ and $ξ/sinh(2ξ)$ tends to zero. At short wavelengths gravity alone gives $ω ∼ sqrt(g k)$, $c ∼ sqrt(g/k)$ and $c_g ∼ c/2$, while positive tension gives $ω ∼ sqrt(τ) k^(3/2)$, $c ∼ sqrt(τ k)$ and $c_g ∼ 3c/2$, see #cite(<Whitham1974>,supplement:[p. 405]). At infinite depth use $tanh(k d)=1$ for all $k>0$. Both speeds then diverge as $k$ tends to zero, with the gravity asymptotes just given. Taking depth to infinity first gives a long-wave ratio of $1\/2$. Taking wavelength to infinity first gives one.

== Is three halves an upper bound? <bounds>

In deep water $c/2 ⩽ c_g < 3c/2$ since $g>0$ gives $s<1$. Only gravity alone gives equality on the left. With tension, short waves approach three halves even at finite depth. At finite depth $sinh(2ξ)>2ξ$ by its power series, so $c/2<c_g<2c$. Both constants are sharp across waves. Gravity at large $ξ$ approaches the lower ratio. Taking $ξ$ small while $B ξ^2$ tends to infinity approaches the upper one. For fixed $B>0$ continuity and the limiting ratios $1$ and $3\/2$ leave a gap to both extremes.

For a single finite-depth wave, @quotient gives the exact test
$ c_g ⩽ (3c)/2 quad <==> quad ξ(1+B ξ^2) ⩽ sinh(2ξ). $ <three>
For all wavelengths together the threshold is
$ B_ast = min_(ξ>0) (sinh(2ξ)-ξ)/ξ^3 ≈ 2.45525. $
Indeed the quotient is $1/ξ^2 + 4/3$ plus a series of even powers with positive coefficients. It is strictly convex and diverges at both ends. Bisection of its derivative places the minimum at $ξ ≈ 1.28784$. Thus $B ⩽ 4\/3$ suffices but $B ⩽ B_ast$ is exact. With the constants of the program below, the group speed can exceed three halves of the crest speed only in a layer thinner than about 1.74 mm. The third wave of the program runs in such a layer. It tests the formula, which neglects the viscosity of the water. The frequency is in rad/s and the speeds are in m/s.

#example("speed")

== Where is the slowest wave? <minima>

At finite depth one number, $B$, decides the shape of both speed curves (@fig-speeds), extending the deep-water capillary–gravity minimum of Thomson (see #cite(<Craik2005>,supplement:[p. 36]) and #cite(<Whitham1974>,supplement:[pp. 403–405])). For $σ>0$ let $ℓ=sqrt(τ/g)$ be the capillary length. The transition $B=1\/3$ corresponds to $d=sqrt(3)ℓ$.

#proposition[Let $g>0$, $0<d<∞$ and $σ ⩾ 0$. With gravity alone both speeds decrease strictly for $k>0$. For $B ⩾ 1\/3$ both increase strictly. For $0<B<1\/3$ each decreases to a unique minimum and then increases. In that case the minimum of $c_g$ lies at a smaller wavenumber than the minimum of $c$.] <shape>

#drawing("speeds",width:100%,placement:none,caption:[Left, the two speeds at $B=0.01$. A filled mark stands at the lowest value of each on the grid $ξ=2^(j\/50)$, $-400 ⩽ j ⩽ 500$, of which the panels show the part from $0.03$ to $100$. The packet is slowest before it catches the crest. Right, the ratio for four values of $B$. In a sufficiently thin layer it exceeds three halves.]) <fig-speeds>

#proof[
It is enough to locate the change of sign of $ω''$. In the variable $ξ=k d$ write
$ F(ξ)=ξ(1+B ξ^2)tanh ξ, quad ω=sqrt(g/d) sqrt(F), quad
 Q=2F F''-(F')^2. $ <curvature>
Here primes on $F,Q$ mean derivatives in $ξ$. The second derivative of $sqrt(F)$ is $Q/(4F^(3/2))$, and $Q'=2F F'''$. Near zero $F=ξ^2+(B-1\/3)ξ^4+…$, so $F$ and $F'$ vanish there and $Q(0)=0$. We show in @curvature-proof that $F'''$ is positive for $B ⩾ 1\/3$, and otherwise changes sign just once from negative to positive.

For $B=0$, $Q$ thus decreases and then increases to $-1$, since $F-ξ$ and its derivatives decay exponentially up to polynomial factors. Hence $Q<0$ throughout. For $B>0$ we have $Q ∼ 3B^2 ξ^4$ by replacing $tanh ξ$ by one with the same exponentially small corrections. Therefore $Q$ is positive throughout for $B ⩾ 1\/3$ and crosses zero just once for $0<B<1\/3$. This proves the claims for $c_g$.

Finally $k ω'-ω$ starts at zero, because $ω=sqrt(g d) thin k+O(k^3)$, and has derivative $k ω''$. Its sign is the sign of $c'$. For positive tension it tends to positive infinity, by the short-wave limits. In the case of one sign change of $ω''$, the zero of $k ω'-ω$ therefore lies strictly after it. This proves all three cases for $c$.
]

== Why is there only one turn? <curvature-proof>

#lemma[For $B ⩾ 0$ the function $(cosh^4 ξ F'''(ξ))/ξ$ increases strictly on $ξ>0$ from $24B-8$ to positive infinity.] <sign-series>

#proof[
Put $T=tanh ξ$. Then $T'=1\/cosh^2 ξ$, and the product rule gives $(ξ T)'''=3T''+ξ T'''$ and $(ξ^3 T)'''=6T+18ξ T'+9ξ^2 T''+ξ^3 T'''$. The double angles turn the four factors into
$ T cosh^4 ξ &= sinh(2ξ)\/4+sinh(4ξ)\/8, quad && T' cosh^4 ξ=(1+cosh(2ξ))\/2, \
  T'' cosh^4 ξ &= -sinh(2ξ), && T''' cosh^4 ξ=2cosh(2ξ)-4. $
Hence $cosh^4 ξ F'''=A+B C$ for the function $F$ of @curvature, with
$ A &= -3 sinh(2ξ) + 2ξ cosh(2ξ) - 4ξ, \
  C &= 3/2 sinh(2ξ) + 3/4 sinh(4ξ) + 9ξ(1+cosh(2ξ)) \
    &quad -9ξ^2 sinh(2ξ)+ ξ^3(2cosh(2ξ)-4). $
Both series have only odd powers. In $A$ the linear terms are $-6ξ+2ξ-4ξ=-8ξ$, and the cubic ones $-4ξ^3+4ξ^3$ cancel. In $C$ the linear terms are $3ξ+3ξ+18ξ=24ξ$, and the cubic ones $2ξ^3+8ξ^3+18ξ^3-18ξ^3-2ξ^3=8ξ^3$. At odd degree $m ⩾ 5$ divide the coefficients by $2^m/m!$. For $A$ this gives $m-3$. To see the effect of multiplying by $ξ^2$, take the term $-9ξ^2 sinh(2ξ)$. Its contribution after division is
$ -9 (2^(m-2))/((m-2)!) dot (m!)/2^m = -(9m(m-1))/4. $
The term $2ξ^3 cosh(2ξ)$ adds $m(m-1)(m-2)/4$. Summing all contributions to $C$ gives
$ 3/2+3/4 dot 2^m + 9/2 m + (m(m-1)(m-11))/4. $
This is positive for $m ⩾ 11$ and gives $18,87,390$ at $m=5,7,9$. After division by $ξ$ the series thus has constant term $24B-8$, nonnegative higher coefficients and a positive coefficient of degree four. The series converges everywhere. Its derivative is positive for $ξ>0$ and the fourth power alone forces divergence.
]

== At infinite depth <deep>

With gravity alone $c=sqrt(g/k)$ and $c_g=c/2$, both strictly decreasing. With tension, minimising $c^2=g/k+τ k$ gives the unique minimum
$ k_ast = 1/ℓ, quad c_ast=(4g τ)^(1\/4). $ <deep-min>
Indeed the derivative changes there from negative to positive. For the packet use $F_∞=g k+τ k^3$ in place of $F$. Then $2F_∞ F''_∞-(F'_∞)^2=g^2(3χ^2+6χ-1)$ with $χ=ℓ^2 k^2$. This strictly increasing polynomial on the positive axis vanishes at $χ=2/sqrt(3)-1$, locating the unique minimum of $c_g$.

== Finding the minimum with the library <search>

For $0<B<1\/3$, @quotient locates the positive minimum of the crest speed at
$ B = (sinh(2ξ)-2ξ)/(ξ^2(sinh(2ξ)+2ξ)), quad k=ξ/d. $ <finite-min>
This follows by setting $s+ξ/sinh(2ξ)=1/2$. In particular $ξ^2 B<1$ and $k<1/ℓ$. Thus one can bracket the root between zero and the deep-water minimiser. Zero is an endpoint limit where the speeds also agree. Use the sign at a strictly positive midpoint, since $c_g<c$ just to the right of zero. The example takes sixty halvings. After $j$ exact bisections the bracket has width $2^(-j)/ℓ$.

#example("turn")

The lengths here are in metres. The first line gives the limit at zero, the second an interior minimum, and the third the deep-water limit. Each call uses the same tension and density for the two speeds. Omitting the density would give the tension the wrong weight by a factor of a thousand in this example.

The bracket estimate assumes exact signs. Very close to the transition the two speeds can agree to working precision on a whole interval. To see the scale, expand the right side of @finite-min using the series for $sinh$. Its numerator is $4ξ^3/3+4ξ^5/15+O(ξ^7)$ and its denominator $4ξ^3+4ξ^5/3+O(ξ^7)$. Hence
$ B=1/3 - 2/45 ξ^2 + O(ξ^4). $
The minimiser tends to zero as $B$ increases to $1\/3$, since the bracket stays bounded and at the critical value there is no positive root. A small absolute uncertainty in $B$ can then dominate the inferred $ξ^2$. Use higher precision and check the physical inputs before interpreting the last digits.

== How many digits survive? <digits>

For positive $k$ set $ξ=k d$. The functions #name("linear_dispersion"), #name("phase_speed") and #name("group_speed") promote their inputs to one floating-point type and compute in it. They do not widen `Float16` or `Float32`, as #name("wavenumber") and #name("wave_regime") do. Internally they use $q=((σ/ρ)k)k$ and compute $c=sqrt((g+q)h_k)$, $ω=k c$, with
$ h_k = cases(d & "if" ξ "rounds to zero", d frac(tanh ξ,ξ) & "if" 0<ξ<1, (tanh ξ)/k & "if" ξ ⩾ 1). $
For small $ξ$ the ratio $tanh(ξ)/ξ$ tends to one. This form avoids squaring a tiny $k$ to get the frequency or cubing a large one. For the packet use @quotient with $s=q/(g+q)$. The term $ξ/sinh(2ξ)$ tends to one half at zero and zero at infinity. The formula supplies both limits directly if $ξ$ rounds to zero or infinity. It avoids the subtraction $1-tanh^2 ξ$ when the two terms round to the same number. If $ξ$ overflows, the last line applies with $tanh ξ=1$. At zero wavenumber the functions return the limits of @limits. The frequency is zero and both speeds are $sqrt(g d)$, or infinite if the depth is.

#drawing("accuracy",width:96%,placement:none,caption:[Maximum relative errors in 22 consecutive bands against a 256-bit reference. The lines join all bands and every third one is marked. The abscissa is $log_2 k$ for $g=ρ=1$. The right panel covers a wider range.]) <fig-accuracy>

#figure(kind:table,placement:none,numbers-table("errors", compact:true),caption:[Largest relative errors by output. The last column counts cases where the direct square root of $(k+σ k^3)tanh(k d)$ returned zero or a nonfinite result in the tested type.]) <errors>

The survey of @fig-accuracy and @errors takes $k=2^(j/8)$ for integers $j$ with $j/8$ running from $-100$ to $60$ in `Float32` and $-700$ to $500$ in `Float64`. It takes $g=ρ=1$, $d=1$ or infinite and $σ$ equal to $0,1\/16,16$. The reference uses the same rounded inputs and differentiates the squared frequency directly. For $T_k=tanh(k d)$ its numerator for $2ω c_g$ is $(1+3σ k^2)T_k+(k+σ k^3)d(1-T_k^2)$, with the second term set to zero in deep water. The direct comparison always forms the cube even if $σ=0$.

The three peak errors are below twice the spacing above one on this grid. Outside this grid $q$ can overflow even when $c$ is finite. The scaling in @scaled-speed keeps the two speeds available. Rescale inputs as in @scales or start in `BigFloat` if their precision limits the answer.

== Can a speed survive an infinite frequency? <scaled-speed>

The last row of @force-results is a useful test of the order of operations. The product $k c$ lies beyond the largest machine number. Dividing it by $k$ would lose a perfectly finite speed.

#figure(kind:table,placement:none,numbers-table("scaled",compact:true),caption:[Deep water with $g=ρ=1$ in `Float64`. The first two columns give binary exponents. The capillary term $σ k^2$ overflows in every row. Both speeds agree with the rounded 256-bit values.]) <force-results>

The direct calculation in @digits is used when $c^2$ is finite and both $c^2$ and $h_k$ reach the smallest positive normal number of the working type. With nonzero tension and wavenumber, $τ$, $τ k$ and $q$ must also reach it. Otherwise keep the powers of two apart. This second calculation starts again from the inputs, even if the first lost a factor.

Write the positive inputs as in @bracket. For a nonzero capillary term put $m_q=(m_σ\/m_ρ)m_k^2$, $e_q=e_σ-e_ρ+2e_k$ and $e=max(e_g,e_q)$. Set $Q=m_q 2^(e_q-e)$, or $Q=0$ and $e=e_g$ when the capillary term is absent. The scaled force $R=m_g 2^(e_g-e)+Q$ equals $(g+q)2^(-e)$, so the capillary share in @quotient is $Q\/R$. Write $h_k=m_h 2^(e_h)$ with
$ (m_h,e_h)=cases((m_d,e_d) & quad "if" ξ "rounds to zero", (m_d thin tanh(ξ)\/ξ,e_d) & quad "if" 0<ξ<1, (tanh(ξ)\/m_k,-e_k) & quad "if" ξ ⩾ 1). $
Split $e+e_h=2j+b$ with $b=0$ or $1$. Then $c=2^j c_0$ for $c_0=sqrt(2^b R m_h)$. Multiply $c_0$ by the ratio in @quotient before restoring $2^j$ for the packet, or by $m_k$ before restoring $2^(j+e_k)$ for the frequency.

*Why does this help?* In exact arithmetic $1\/8<m_q<2$ when present. One term keeps its full size, so $1\/8<R<3$. Concavity gives $tanh(ξ)\/ξ ⩾ tanh 1>3\/4$ up to one, hence $3\/8<m_h ⩽ 2$ in all three cases. Thus $3\/64<c_0^2<12$. The smaller aligned term can still round to zero. The shifts assume their integer sums fit, and the final value can lose digits near underflow. The bounds on $tanh$ in @scaled-root explain why using a limit when $ξ$ rounds to zero or infinity works in machine precision.
