// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Seven models of one wave <models>

A long crest enters a channel. The shallow water equations turn its front into a wall. The equation of Korteweg and de Vries can carry a crest of the right shape along without change of form, and the formula for deep water gives it a wrong speed from the first second. This chapter states the seven models that the library compares, what each of them neglects, what it keeps constant and one wave that it moves exactly. The proofs follow each statement.

The full equations describe the fluid of @trace, water of constant density without viscosity or vorticity, and the other six simplify its motion. In the models of long waves $u(x,t)$ is the horizontal velocity averaged over the depth and $H=d+η$ the total depth. Their energies and momenta are divided by the density and count one metre of crest. The bed is flat unless the text says otherwise. A subscript $x$ or $t$ is a derivative, and a dash is one along a wave that moves without change of form. Waves are smooth. Integrals run over one period, or over the whole line for a wave that vanishes fast enough at both ends, so the integral of a derivative is zero. The excess volume is $integral η dif x$, the water above the still surface less the water missing below it.

The lengths and the values of $k d$ in the entries concern low waves on still water under gravity alone. @heights judges the height of a crest. Steepness and current have to be judged apart.

#drawing("crests",placement:none,width:100%,caption:[Left, one side of four solitary waves half as high as the water is deep, the computed Euler wave and those of three models. Each model carries its own wave without change of form, though this height is too large for the equation of Korteweg and de Vries. Right, a wave that starts with the elevation $η\/d=0.3 exp(-(x\/(10d))^2)$ and runs one way in the shallow water equations, for an observer who moves at the speed $sqrt(g d)$. The model ends at $t=$~#number("frontTime")~$sqrt(d\/g)$, when the front is vertical.]) <fig-crests>

#model("surface")

The two equations are @system. The laws were proved in @volume-law, @variation and @momentum-law.

#model("small")

The formula is @dispersion, with $τ=σ\/ρ$, and the wave is @travelling. The two halves of the energy are computed in @partition.

#model("shallow")

*Why these equations.* In a long wave the water hardly accelerates upwards, so the pressure at each point is the weight of the water above it, $p=ρ g(η-z)$. Its slope along the channel, $ρ g η_x$, is the same from the surface to the bed. All particles of a column then have the same acceleration, and a column that moves with one velocity $u$ stays upright. Newton's law is the second equation. The first says that the surface rises where more water enters a slice of the channel than leaves it.

*What stays constant.* The bed is fixed, so $η_t=H_t=-(H u)_x$. With $H u u_t=-H u (u u_x+g η_x)$ the energy changes at the rate
$ (1/2 H u^2 + 1/2 g η^2)_t &= -1/2 u^2 (H u)_x - H u^2 u_x - g H u η_x - g η (H u)_x \
 &= -(1/2 H u^3 + g η H u)_x, $
over any fixed bed. Adding $H$ times the second equation to $u$ times the first gives
$ (H u)_t + (H u^2+1/2 g H^2)_x = g H d_x. $
Over a flat bed the right side vanishes and the momentum is constant.

*The wave that runs one way.* Let the bed be flat and put $s=sqrt(g H)$. Then $g η_x=2 s s_x$, and the first equation becomes $2s_t+2u s_x+s u_x=0$. Its sum with the second and its difference from it are
$ (u+2s)_t+(u+s)(u+2s)_x=0, quad (u-2s)_t+(u-s)(u-2s)_x=0. $
Start the water with $u=2s-2sqrt(g d)$. Then $u-2s$ is the same everywhere, and the second equation keeps it so. The first now carries $H$ at the speed
$ u+s=3sqrt(g H)-2sqrt(g d). $ <simple>
Higher parts run faster. The depth that starts at $ξ$ stands at $x=ξ+c(ξ)t$ with $c$ from @simple. If $c$ falls somewhere in the direction of the motion, $x_ξ=1+c'(ξ)t$ vanishes for the first time at $t=1\/max(-c')$, and the front is vertical. In @fig-crests use units with $d=g=1$ and $A=0.3 exp(-(ξ\/10)^2)$. Differentiation gives $-c′=0.03 ξ A\/sqrt(1+A)$. The figure takes the largest value of $-c'(ξ)$ at points $0.001$ apart from zero to 30 and shows the positions $ξ+(c-1)t$. The true maximum can only be larger, so the time found in this way is an upper estimate. The model cannot describe the breaking that may follow.

#model("kdv")

*Why this equation.* Two effects change the speed $c_0=sqrt(g d)$ of a long low wave. By @simple an elevation $η$ without dispersion runs at $3sqrt(g(d+η))-2sqrt(g d)=c_0(1+3η\/(2d))+O(η^2)$. By @dispersion an infinitely low wave has $ω=c_0 k(1-(k d)^2\/6)+O(k^5)$. For $exp(i(k x-ω t))$ the second correction is the term $c_0 d^2 η_(x x x)\/6$ in the equation. When both corrections are small and of the same size their products are smaller still, and the two terms can be added. This is the argument of #cite(<Whitham1974>,supplement:[pp. 462–463]), recovering the unidirectional long-wave equation of #cite(<Boussinesq1877>,supplement:[p. 360]) and #cite(<Korteweg1895>,supplement:[pp. 428–429, Eqs. (12)–(17)]).

*The usual form.* With $x-c_0 t=d X$, $t=(6d\/c_0) τ$ and $η=(2d\/3) v$ the equation reads
$ v_τ+6v v_X+v_(X X X)=0. $

*What stays constant.* Write the equation as $η_t+c_0 η_x=-F_x$ with $F=3c_0 η^2\/(4d)+c_0 d^2 η_(x x)\/6$. The term $c_0 η_x$ only moves the wave and changes none of the integrals. The integral of $η$ is constant because the right side is a derivative. For the square,
$ (dif)/(dif t) integral η^2 dif x=2 integral η_x F dif x = integral ((c_0)/(2d) η^3+(c_0 d^2)/6 η_x^2)_x dif x=0. $
For the third integral use $integral η_x η_(x t) dif x=-integral η_(x x) η_t dif x$ and
$ 3η^2+(2d^3)/3 η_(x x)=(4d)/c_0 F, quad
 (dif)/(dif t) integral (η^3-d^3/3 η_x^2) dif x=-(4d)/c_0 integral F F_x dif x=0. $

*The solitary wave.* Insert $η(x-V t)$ and integrate once. The constant is zero in still water, and
$ (c_0-V)η+(3c_0)/(4d) η^2+(c_0 d^2)/6 η''=0. $
For $η=a sech^2(κ(x-V t))$ one has $η''=4κ^2 η-6κ^2 η^2\/a$. The factor of $η^2$ vanishes for $κ^2=3a\/(4d^3)$ and that of $η$ for $V=c_0(1+2κ^2 d^2\/3)=c_0(1+a\/(2d))$.

#model("serre")

*Why these equations.* Let every column stay upright and move with the velocity $u$. Water keeps its volume, so a particle at height $s=z+d$ above the bed rises at the speed $w=-s u_x$. Its acceleration upwards follows from $dif s\/dif t=w$,
$ (dif w)/(dif t) = -w u_x - s(u_(x t)+u u_(x x)) = -s A, quad A=u_(x t)+u u_(x x)-u_x^2. $
The pressure must carry the weight above and this acceleration, $p_z=-ρ(g-s A)$. Integrating down from the surface and then over the depth gives
$ p/ρ=g(H-s)-1/2 A(H^2-s^2), quad integral_0^H p/ρ dif s=1/2 g H^2-1/3 H^3 A. $
The balance of horizontal momentum in a slice is therefore
$ (H u)_t+(H u^2+1/2 g H^2-1/3 H^3 A)_x=0. $ <slice>
Subtract $u$ times the first equation and divide by $H$.

*The solitary wave.* Let the wave move at the speed $c$ into still water. The first equation gives $H(c-u)=c d$, hence $u=c η\/H$. With $u'=c d H'\/H^2$ one finds $A=-(c d)^2(H H''-H'^2)\/H^4$, and @slice integrates to
$ (c d)^2/H - c^2 d + 1/2 g H^2 + (c d)^2/3 (H H''-H'^2)/H = 1/2 g d^2. $
Multiply by $H'\/H^2$ and use $(H H''-H'^2)\/H^2=(H'\/H)'$ to integrate again. The constant follows from $H=d$ far away, and the result times $6H^2\/(c d)^2$ is
$ η'^2=3/(c d)^2 η^2 (c^2-g d-g η). $
The crest, where $η'=0$ and $η=a$, gives $c^2=g(d+a)$. Then $η'^2=4κ^2 η^2(1-η\/a)$ with $κ^2=3a\/(4d^2(d+a))$, which $η=a sech^2(κ(x-c t))$ satisfies.

#model("improved-serre")

*What is added.* In a long wave the second shallow water equation nearly holds, so $r=u_t+u u_x+g η_x$ is small. The variational modification of #cite(<Clamond2015c>,supplement:[p. 249, Eqs. (26)–(29)]) adds $β H^3 r_x\/12$ to the Lagrangian. Integration by parts in $x$ makes this $-β H^2 H_x (u_t+u u_x+g H_x)\/4$. The term with $u_t$ is $-β(H^3)_x u_t\/12$. Integrate it by parts in $x$ and in $t$ and use $H_t=-(H u)_x$. It becomes $-β(H^3)_t u_x\/12=β H^2 (H u)_x u_x\/4=β(H^3 u_x^2+H^2 H_x u u_x)\/4$. The terms in $u u_x$ cancel and $β(H^3 u_x^2-g H^2 H_x^2)\/4$ remains. Put $γ=1\/3+β\/2$. The momentum equation of the family is
$ u_t+u u_x+g η_x=γ/H (H^3 A)_x+(β g)/2 (H(H H_x)_x)_x. $ <family>
The choice $β=0$ gives back Serre, Green and Naghdi. For small waves $η_t=-d u_x$ and $u_t+g η_x=γ d^2 u_(x x t)+β g d^2 η_(x x x)\/2$, hence
$ c^2/(g d)=(1+β(k d)^2\/2)/(1+γ(k d)^2)=1-(k d)^2/3+γ/3 (k d)^4+O((k d)^6). $
The exact value $tanh(k d)\/(k d)$ has the coefficient $2\/15$ in front of $(k d)^4$. Thus $γ=2\/5$ and $β=2\/15$.

#proposition[Let $H>0$ and $q=u-γ(H^3 u_x)_x\/H$. For every $β ⩾ 0$ smooth waves of the family over a flat bed keep the integrals of $η$, $q$, $H u$ and
$ E=1/2(H u^2+γ H^3 u_x^2+g η^2+β/2 g H^2 H_x^2). $] <four-laws>
#proof[
Let $s=γ H^3 u_x$ and $D=∂_t+u ∂_x$. From $D H=-H u_x$ we obtain $s_t+(u s)_x=γ H^3(A-u_x^2)$. As $(u s)_x=u s_x+γ H^3 u_x^2$, one more derivative gives $s_(x t)+(u s_x)_x=(γ H^3 A)_x-2γ(H^3 u_x^2)_x$. Since $D(s_x\/H)=(s_(x t)+(u s_x)_x)\/H$, @family turns into
$ D q=-g η_x+(2γ)/H (H^3 u_x^2)_x+(β g)/2 (H^2 H_(x x)+H H_x^2)_x. $
On the other hand $(u-q)u_x=u_x s_x\/H=γ(3H H_x u_x^2+H^2 u_x u_(x x))$. Adding $(3γ\/2)(H^2 u_x^2)_x=3γ(H H_x u_x^2+H^2 u_x u_(x x))$ yields exactly $2γ(H^3 u_x^2)_x\/H$. Hence $q_t=-J_x$ with
$ J=q u+g η-1/2 u^2-(3γ)/2 H^2 u_x^2-(β g)/2 (H^2 H_(x x)+H H_x^2). $
With $η_t=-(H u)_x$ the first two integrals are constant.

Vary $η$ and $q$ by $δ η$ and $δ q$. The kinetic energy is the largest value over all $v$ of $integral (H q v-H v^2\/2-γ H^3 v_x^2\/2) dif x$. It is reached at $v=u$, since by the definition of $q$ another $v$ lowers it by $integral (H(v-u)^2+γ H^3(v_x-u_x)^2) dif x\/2$. The change of $u$ therefore does not count to first order, and
$ δ integral E dif x=integral (J δ η+H u δ q) dif x. $
The part of $J$ with $β$ comes from the last term of $E$, whose variation is $(β g\/2)(H H_x^2-(H^2 H_x)_x)$. Therefore
$ (dif)/(dif t) integral E dif x=-integral (J (H u)_x+H u J_x) dif x=-integral (J H u)_x dif x=0. $
The integral of $H u$ equals that of $H q$, as their difference is a derivative. It changes at the rate
$ -integral (q (H u)_x+H J_x) dif x=integral (H u q_x+J η_x) dif x. $
By the formula for the variation this is the change of the energy when the whole wave is shifted along the flat bed, which is zero.
]

*On a grid.* Let $Π$ keep the mean and the Fourier waves up to a highest wavenumber, each with its cosine and its sine, and let a solver compute every product exactly. If it holds $H>0$, $u$ and $q$ in this band, finds $u$ from $Π(H u-γ(H^3 u_x)_x)=Π(H q)$ and advances $η_t=-(Π(H u))_x$ and $q_t=-(Π J)_x$, the variations of the energy within the band are $Π J$ and $Π(H u)$. The last lines of the proof remain true, since a shift along the bed keeps the band. All four integrals stay constant until the time steps change them. A grid with an even number of points carries one cosine more, whose sine vanishes at all its points. A shift would lead out of a band with this wave, and the integral of $H u$ could then drift, so leave the wave out. For $β=0$ many solvers advance $G=H q$ with the flux $u G+g H^2\/2-2H^3 u_x^2\/3$. With $G$ and its flux projected in the same way they lose the energy law. Take $d=g=1$, the period $2π$ and a band of the mean and one harmonic. For $H=1+cos(x)\/2$ and $u=cos x+sin(x)\/3$ the mean energy changes at the rate $-49\/648$, and for the opposite velocity at $+49\/648$. The drift comes from the products that the band leaves out, as @grid-energy shows.

*The solitary wave.* Let a wave of fixed form run at the speed $c$ into still water. The two conservation laws give $H(c-u)=c d$ and $J=c q$. On one side of the crest regard $H'^2$ as a function of $H$, so that $2H''=dif(H'^2)\/dif H$. With $D=γ(c d)^2\/g-β H^3\/2$ the second relation becomes
$ (dif)/(dif H) (D H'^2)/H=c^2/g-2(H-d)-(c d)^2/(g H^2), quad D H'^2=(H-d)^2 (c^2/g-H). $
Indeed the integral of the right side from $d$ to $H$ is $(H-d)c^2\/g-(H-d)^2-(H-d)c^2 d\/(g H)=(H-d)^2(c^2\/g-H)\/H$. A smooth crest has $H'=0$ at $H=d+a$, so $c^2=g(d+a)$ and
$ η'^2=(η^2 (a-η))/(γ d^2(d+a)-β(d+η)^3\/2), $ <profile>
which is Equation (47) of #cite(<Clamond2015c>,supplement:[p. 250]). For $β=0$ the wave found above returns. The denominator is smallest at the crest and positive there if $(d+a)^2<2γ d^2\/β$, which is $6d^2$ for $β=2\/15$. At equality $η'^2$ tends to $2a^2\/(3β(d+a)^2)$ and the crest is sharp.

#model("deep")

Let $k d$ tend to infinity in @dispersion with $τ=0$. The potential of the wave is $(a ω\/k)e^(k z) sin θ$ with $θ=k x-ω t$, and the velocity of the water is $a ω e^(k z)(cos θ,sin θ)$. To first order a particle feels the velocity of its mean position. Integrating it over time gives the displacement $a e^(k z)(-sin θ,cos θ)$, a circle of radius $a e^(k z)$.

== How high may a crest be? <heights>

A model that moves low waves well can still fail for high ones. The solitary wave is a good test, because three of the models and the full equations each have one. For the full equations no formula is known, but the wave can be computed. Follow the crest and map the water conformally onto a strip of the depth $d$ with the coordinate $ξ$ along it. The elevation then solves a single equation. Babenko found it in 1987 for deep water, and over a flat bed it reads
$ c^2 C η-g η-g/2 C η^2-g η C η=0, quad C e^(i k ξ)=k coth(k d) e^(i k ξ), $ <strip>
and the point $ξ$ of the surface lies at $x=integral (1+C η) dif ξ$, see #cite(<Clamond2013>,supplement:[p. 36, Eqs. (2.3)–(2.5)]). The calculation in @crest-search gives the Euler waves of @height-table and @fig-crests.

#figure(kind:table,placement:none,numbers-table("heights",compact:true),caption:[Solitary waves of the models against the computed Euler wave of the same height. The errors of the speed and of the width at half the height are in per cent, positive when the wave of the model is too fast or too wide. The improved equations share the speed of Serre, Green and Naghdi. The last column gives the horizontal velocity of the water at the crest divided by that at the bed below it.]) <height-table>

*What the crest does to a column.* The speed $sqrt(g(d+a))$ stays within one per cent of the Euler value up to half the depth, but the wave of Serre, Green and Naghdi is too wide and the improved one less so. The last column shows what they leave out. They move a column of water in one piece, while under the Euler crest with $a=d\/2$ the water at the surface runs #number("crestShear") times as fast as at the bed.

*Where real crests end.* The highest solitary wave has $a=0.833 d$ and a crest with an angle of 120° (first deduced by Stokes in 1880, see #cite(<Craik2005>,supplement:[p. 37])), see #cite(<Williams1981>,supplement:[pp. 139–140]). The models do not know this limit. The equations of Korteweg and de Vries and of Serre, Green and Naghdi have a solitary wave for every height $a>0$, and the improved ones for every $a<(sqrt(6)-1)d ≈ 1.449 d$. A solver that runs on smoothly does not prove that such a wave exists, so compare the highest crest with the depth.

== How is the solitary crest found? <crest-search>

To compare waves of the same height one must find the speed as well as the profile. Measure length in depths and speed in units of $sqrt(g d)$, so $d=g=1$. Write $a$ for the height in these units. For each trial $c>1$ split @strip into
$ L_c η=c^2 C η-η, quad N(η)=η C η+1/2 C(η^2), quad L_c η=N(η). $
The mean multiplier of $C$ is one by continuity. The others are $k coth k ⩾ 1$ since $tanh k ⩽ k$. Thus $L_c$ is invertible mode by mode. A direct iteration $L_c^(-1)N$ amplifies small errors of scale. An exact solution multiplied by $λ$ returns multiplied by $λ^2$. Use instead
$ S=(⟨η,L_c η⟩)/(⟨η,N(η)⟩), quad η_"new"=S^2 L_c^(-1)N(η). $ <iteration>
The quotient scales as $1\/λ$ and equals one on a nonzero solution with a nonzero denominator. The factor therefore corrects a pure error of scale in one step. This is the stabilizing-factor iteration that Petviashvili proposed in 1976, analysed in #cite(<Pelinovsky2004>,supplement:[p. 1111, Eqs. (1.8)–(1.9)]), applied directly to @strip. In #cite(<Clamond2013>,supplement:[p. 36, Eqs. (2.6) and (3.2)]) both sides first undergo $C^(-1)$. That leaves the fixed equation unchanged but generally changes $S$. Neither argument proves convergence of the shape.

*How are the cosines normalised?* Take $l=25\/sqrt(3a)$ and $n=700$ intervals on $[0,l]$, with $ξ_j=j l\/n$, $k_m=m π\/l$ and endpoint weights $w_0=w_n=1\/2$, all others one. Use $⟨f,v⟩=sum_(j=0)^n w_j f_j v_j$ and
$ b_m=(2w_m)/n sum_(j=0)^n w_j η_j cos(k_m ξ_j), quad η_j=sum_(m=0)^n b_m cos(k_m ξ_j). $
Indeed the weighted sum of $cos(r π j\/n)$ is half the real part of the sum of the $2n$ geometric powers of $exp(i r π\/n)$. It vanishes except at multiples of $2n$, where it equals $n$. The product formula for two cosines now gives orthogonality and squared norm $n\/(2 w_m)$. Multiply the $b_m$ by the symbol of $C$ before synthesis to find $C η$. Multiply fields at the nodes. This folds unresolved harmonics back into the retained band.

Start with $η=a sech^2(sqrt(3a) ξ\/2)$ at $c=sqrt(1+a)$. Stop the inner iteration when the largest nodal change is below $10^(-14)$, or report failure after 5000 updates. Reuse the profile at each new speed. For the second speed subtract $0.01$. Thereafter the secant through the last two values of $f(c)=η(0)-a$ gives $c_"next"=c-f(c)(c-c_"old")\/(f(c)-f(c_"old"))$. Accept the last speed actually tried when $abs(f(c)) ⩽ 10^(-12)$. Equal residuals would leave the secant undefined.

== How wide is the crest and how fast is the water? <crest-width>

The conformal distance $ξ$ is not a distance along the tank. Let $v$ run from $-1$ at the bed to zero at the surface. The vertical displacement from the flat strip is harmonic. It vanishes at the bed and has trace $η$ above. Separation of variables therefore gives
$ z-v=b_0 (v+1)+sum_(m=1)^n b_m cos(k_m ξ) sinh(k_m (v+1))/sinh(k_m). $
By the Cauchy–Riemann relation $x_ξ=z_v$, integration at $v=0$ with $x(0)=0$ gives
$ x(ξ)=(1+b_0)ξ+sum_(m=1)^n b_m coth(k_m) sin(k_m ξ). $ <crest-position>
For the elevation $η_*$ bisect the falling side in $ξ$ and evaluate @crest-position there. The search starts on $[0,20]$ and treats $ξ ⩾ l$ as past the wave. It takes 200 halvings or repeats a rounded endpoint once no further change is possible. Use it only for levels reached on the resolved monotone part. Take $η_*=a\/2$ for the half-width.

The strip coordinate is the velocity potential in the moving frame divided by $-c$, up to a constant. On the symmetry line $z_ξ=0$, hence the horizontal velocity in that frame is $-c\/x_ξ$. Adding $c$ gives the laboratory velocity. The two values of $x_ξ$ under the crest follow by differentiating the strip solution above. Thus
$ U_"top"/U_"bed"=(1-1/(1+(C η)(0)))/(1-1/D), quad D=1+b_0+sum_(m=1)^n b_m k_m/sinh(k_m). $
This ratio compares two velocities at the same horizontal position.

*What are the other widths?* Put $η=a sech^2 s$ on the falling side. Since $dif η\/dif s=-2η sqrt(1-η\/a)$, division by the negative square root of @profile gives
$ x(s)=integral_0^s f(t) dif t, quad f(t)=2sqrt((γ(1+a)-β(1+a sech^2 t)^3\/2)/a). $ <width-integral>
The half-height occurs at $s=ln(1+sqrt(2))$. For classical Serre this gives $2s sqrt((1+a)\/(3a))$. The Korteweg–de Vries profile gives $2s\/sqrt(3a)$. For the improved equations integrate on 400 panels of length $δ=s\/400$. Each panel starting at $t$ contributes
$ δ/6 (f(t)+4 f(t+δ\/2)+f(t+δ)). $
These weights integrate the quadratic interpolant at the two ends and the midpoint. Symmetry also integrates the centred cubic exactly. Taylor expansion about the midpoint thus leaves an error of order $δ^5$ per panel and $δ^4$ overall for bounded fourth derivative. This estimate is not uniform as $a$ approaches $sqrt(6)-1$, where the radicand vanishes at the crest.

== Which digits belong to the wave? <crest-accuracy>

#figure(kind:table,placement:none,numbers-table("refine",compact:true),caption:[Outer speed changes after the first solve, updates at the last speed and maximum nodal residual of @strip. The last two columns give the absolute changes of the half-width, in units of the depth, for the full and for the improved equations.]) <crest-check>

@crest-check reports the computation of three waves. A small residual on the chosen nodes cannot detect the effect of the neighbouring periodic image. For the full equations increase $l$ by a quarter and use 1050 intervals. This moves the image away and refines the grid at the same time. The tallest wave shows why both checks matter. The width changes much more than the residual might suggest. A clipped tail or a poorly resolved crest can still give a converged iteration.

For @width-integral double the panel count at 256 bits to separate quadrature from rounding. On doubling again the changes fall by a factor close to sixteen, as the fourth-order estimate suggests. These differences test resolution. The discrepancies between the models in @height-table are far larger.

== Can a single harmonic lose energy? <grid-energy>

The choice of which field to advance matters even with exact time evolution. To check the example in the equations of Serre, keep the mean and the first harmonic. Write $[a,b]$ for the coefficients of $cos x$ and $sin x$, omitting the mean. Take $d=g=1$, $H=1+cos(x)\/2$ and $u=cos x+sin(x)\/3$. With $G=Π(H u-(H^3 u_x)_x\/3)$ the kinetic part of the mean energy is the maximum over the band of the mean of
$ G v-H v^2\/2-H^3 v_x^2\/6. $
Indeed integration by parts gives the defining equation for $u$ and the quadratic part is negative definite. Thus the change of the maximiser again drops out of the first variation. Including gravity, the rate is the mean of $u G_t+B H_t$ with $B=Π(H-1-u^2\/2-H^2 u_x^2\/2)$.

To multiply, write $cos x=(z+z^(-1))\/2$ and $sin x=(z-z^(-1))\/(2i)$ with $z=e^(i x)$. Keep powers $-1,0,1$ only after each complete product. This gives $G=1\/4+(67\/48)cos x+(73\/144)sin x$. Differentiating sends $[a,b]$ to $[b,-a]$, so
$ H_t=-(Π(H u))_x : [-1\/3,1], quad B : [1\/3,1\/12], $
$ G_t=-(Π(u G+H^2\/2-2H^3 u_x^2\/3))_x : [-37\/144,173\/432]. $
Both rates have zero mean. Take half the scalar product of each pair of coefficient vectors, since each squared harmonic has mean one half. The two contributions are $-5\/81$ and $-1\/72$, giving $-49\/648$. Reversing $u$ changes the signs of $G$ and $H_t$ but leaves $B$ and $G_t$ unchanged. The drift can thus have either sign.

