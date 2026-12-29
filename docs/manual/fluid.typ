// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= What do the two fields describe? <trace>

A surface movie gives the shape of the water. To continue the motion we also need the velocity. For irrotational flow we can specify it with one further scalar field on the moving surface. The distinction between a velocity and a flux matters as soon as the surface slopes.

== Coordinates, pressure and depth <geometry>

Write $X=x$ in a vertical section and $X=(x,y)$ above a horizontal plane. Let $Ω_h$ be the horizontal region of dimension $D in {1,2}$. The water occupies
$ Ω(t) = { (X,z) : X in Ω_h, -d(X,t) < z < η(X,t) }, quad H=d+η>0. $ <column>
The still-water plane is $z=0$ (@fig-geometry). The still-water depth $d(x,y,t)$ is positive in water. A raised bed has smaller $d$. At a moving bed $d$ means the depth relative to that same fixed datum at the current instant. We exclude dry points and assume a smooth graph until the end of the calculation. For $D=1$ report volume, momentum and energy per unit width in m², kg/s and J/m.

#notation()

Here $∇$ differentiates horizontally at fixed $z$ when it acts on a bulk field. Write $∇_3=(∇,∂_z)$ in either dimension. Consider a smooth incompressible fluid of constant density, inviscid and with a single-valued velocity potential $Φ$. The velocity is $U=∇_3 Φ$ and incompressibility gives $Δ_3 Φ=0$. Gravity acts downwards. The momentum equation for pressure $p$ relative to constant atmospheric pressure is
$ U_t+(U dot ∇_3) U = -∇_3 (p/ρ + g z). $
Symmetry of the second derivatives of $Φ$ turns the acceleration on the left into the gradient of $Φ_t + abs(U)^2 / 2$. On a connected domain a function of time added to $Φ$ sets the resulting spatial constant to zero. In this gauge
$ Φ_t + 1/2 abs(∇_3 Φ)^2 + g z + p/ρ = 0. $ <bernoulli>
Dynamic pressure in #name("subsurface_kinematics") is the excess over the hydrostatic value $-ρ g z$ relative to the same datum. The pressure used in @bernoulli includes that hydrostatic contribution.

== Which normal does the solver use? <normal>

Let $V=∇ Φ|_(z=η)$ and $W=Φ_z|_(z=η)$. Set $J=sqrt(1+abs(∇η)^2)$. The outward unit normal is $n=J^(-1)(-∇η,1)$ and surface area is $J dif X$. A particle on the surface stays there. Differentiating $z(t)-η(X(t),t)=0$ gives
$ η_t=W-V dot ∇η = J U dot n. $ <kinematic>
The function #name("normal_velocity") returns $U dot n$. The function #name("dirichlet_neumann") returns the flux on the left of @kinematic, per unit horizontal area. A slope of $3\/4$ gives $J=5\/4$. A unit normal velocity then moves the graph vertically at speed $5\/4$.

At the bottom, differentiating $z+d(X,t)=0$ instead gives
$ Φ_z + ∇ d dot ∇ Φ = -d_t quad "at" quad z=-d. $ <bottom>
Take a fixed bed first. On the sides use periodicity or vertical impermeable walls with $∂_n Φ=0$. In deep water replace the bed condition by decay of the velocity, finite energy per cell and vanishing boundary terms at depth. The constant part of the potential need not decay.

Give the surface trace $ψ(X,t)=Φ(X,η(X,t),t)$. The harmonic extension with these bottom and side conditions determines $Φ$. We assume a smooth solution exists. Uniqueness follows by integrating the squared gradient of the difference of two solutions. Its integral vanishes by the divergence theorem, since the difference vanishes at the top and has zero normal derivative elsewhere, with periodic faces cancelling. The difference is therefore constant in the connected fluid, and zero because it vanishes at the top. Write $G(η)ψ=J ∂_n Φ$ for the resulting flux. At a moving bed @bottom gives an additional solution with zero trace and prescribed bottom flux, so the surface flux need no longer be linear in $ψ$.

== How do we recover the velocity? <velocity>

The chain rule gives $∇ψ=V+W∇η$. Substituting in @kinematic yields
$ W=(G(η)ψ+∇η dot ∇ψ)/J^2, quad V=∇ψ-W∇η. $ <recover>
For example take $η_x=3\/4$, $ψ_x=5\/2$ and unit normal speed. Then $G(η)ψ=5\/4$, $W=(5\/4+15\/8) dot 16\/25=2$ and $V=5\/2-3\/2=1$. On a folded surface there may be several surface points at one $X$. Use #name("surface_nodes") in their original order and the unit normal at each node. A question for the elevation that has several answers raises #name("OverturningSurfaceError").

The example below shows why a depth field cannot be copied into a bed-elevation field. The same two-metre depth gives a negative bed coordinate and positive column lengths, even at the trough.
#example("depth")

== The evolution on the surface <surface>

Let $σ$ be constant and let the pressure above the surface exceed the atmospheric reference by $p_a (X,t)$. Our capillary pressure jump is
$ p|_(z=η)= p_a - σ κ, quad κ=∇ dot (J^(-1) ∇η). $ <jump>
In a section differentiation gives $κ=η_(x x)\/J^3$. At the previous slope, $η_(x x)=-125\/64$ gives $κ=-1$ and $p-p_a=σ$ in scaled units. The sign can be checked by lifting a patch vertically through a displacement $ζ$. The first variation of its area is $integral_(Ω_h) J^(-1) ∇η dot ∇ζ dif X = -integral_(Ω_h) κ ζ dif X$ for displacements supported inside the patch. Thus raising the crest locally increases surface energy. The excess pressure supplies exactly this work.

The time derivative of the trace is $ψ_t=Φ_t|_(z=η)+W η_t$. Inserting @bernoulli and @jump, the terms quadratic in velocity combine as
$ -1/2 (abs(V)^2 + W^2) + W(W-V dot ∇η)
  = -1/2 abs(∇ψ)^2 + 1/2 J^2 W^2. $
Thus the surface equations for a fixed bed read
$ η_t &= G(η)ψ, \
  ψ_t &= -g η - p_a/ρ + σ/ρ κ - 1/2 abs(∇ψ)^2
          + (G(η)ψ + ∇η dot ∇ψ)^2/(2(1+abs(∇η)^2)). $ <system>
In the first equation a positive upward velocity on a horizontal surface increases $η$.

For deep water, the canonical surface elevation and trace variables with gravity and surface tension were introduced in #cite(<Zakharov1968>,supplement:[p. 190, Eqs. (1.2), (1.4)–(1.6)]). Over a flat bed in one horizontal direction, the Dirichlet–Neumann operator $G(η)$ and surface system appear in #cite(<Craig1993>,supplement:[pp. 74–75, Eqs. (2.4)–(2.5)]), while #cite(<Lannes2013>,supplement:[pp. 4–5, Eqs. (1.1)–(1.4)]) treats a fixed uneven bottom without tension. We keep density in the integrals so that energy has mechanical units.

== What is measured at a fixed surface? <symmetry>

For traces $ψ_1,ψ_2$ with harmonic extensions $Φ_1,Φ_2$, integration of $∇_3 dot (Φ_1 ∇_3 Φ_2)$ gives
$ integral_(Ω_h) ψ_1 G(η) ψ_2 dif X = integral_Ω ∇_3 Φ_1 dot ∇_3 Φ_2 dif Ω
                         = integral_(Ω_h) ψ_2 G(η) ψ_1 dif X. $ <green>
Only the surface remains. In particular $G$ at a fixed shape is symmetric, nonnegative in this quadratic form and annihilates constants. The factor $J$ in its definition is essential to this symmetry with horizontal measure.

= What should survive a transfer? <balances>

An invariant tests a different part of the calculation from the phase at one gauge. Its usefulness depends on the forces at the boundaries. The following balances assume smooth solutions, with differentiation under the integrals permitted. Opposite periodic faces match. Fixed walls are vertical and impermeable. Whenever there is tension we take periodic sides or a right contact angle, $∇η dot ν=0$ at a wall of horizontal outward normal $ν$, so the contact line does no capillary work.

== Is the displaced water the total water? <volume-law>

For a finite bed define the horizontal transport $bold(Q)(X,t)=integral_(-d)^η ∇ Φ dif z$. Differentiation of its two limits, followed by incompressibility, gives
$ ∇ dot bold(Q) &= -W + Φ_z|_(-d) + V dot ∇η + ∇Φ|_(-d) dot ∇ d \
            &= -η_t - d_t. $ <continuity>
The material boundary conditions in @kinematic and @bottom hold even for a moving bed. Thus $H_t+∇ dot bold(Q)=0$. Across an open side the outward flux is $bold(Q) dot ν$. With periodic or closed sides it integrates to zero, and
$ cal(V)=integral_(Ω_h) H dif X, quad cal(V)'=0, quad
  cal(V)_e=integral_(Ω_h) η dif X, quad cal(V)'_e=-integral_(Ω_h) d_t dif X. $ <volumes>
In particular both integrals are conserved on a fixed bed. When the bed rises uniformly by a centimetre in a closed tank, the mean elevation rises by the same amount. Confusing #name("volume") with #name("excess_volume") would report a source of water. For infinite depth the volume is infinite. Integrate the divergence of the velocity down to a horizontal cutoff and let the downward flux tend to zero. The surface condition of @kinematic then gives $integral_(Ω_h) η_t dif X=0$ directly.

== Which energy? <energy-law>

Use a fixed bed and constant exterior pressure, set to zero. Write all energies relative to the same domain filled up to $z=0$. Integrating $ρ g z$ from zero to $η$ gives $ρ g η^2/2$ even in a depression. Subtract the area of a flat surface from the actual area. By @green the Hamiltonian is
$ cal(H) &= K + E, quad K=ρ/2 integral_(Ω_h) ψ G(η) ψ dif X, \
 E &= integral_(Ω_h) ((ρ g)/2 η^2 + σ(J-1)) dif X. $ <hamiltonian>
Each term is nonnegative. The function #name("energy") adds the two parts when the solver supplies them. A mean energy divides this result by the measure of $Ω_h$.

== Why does the energy stay constant? <variation>

The difficulty in differentiating $K$ is that both the potential and the region vary. Change the trace by $δ ψ$ and the surface by $δ η$. At the original surface the variation of the bulk field at fixed position is $δ Φ=δ ψ-W δ η$. The thin layer at the top contributes its thickness times the kinetic energy density there. Consequently
$ (δ K)/ρ &= integral_Ω ∇_3 Φ dot ∇_3 δ Φ dif Ω + 1/2 integral_(Ω_h) (abs(V)^2+W^2)δ η dif X \
 &= integral_(Ω_h) ( G(η)ψ δ ψ + (1/2(abs(V)^2+W^2)-W G(η)ψ)δ η ) dif X. $
The second line follows by integrating by parts with the same boundary conditions as in @green. The coefficient of $δ η$ is $(abs(∇ψ)^2 - J^2 W^2)/2$. The variation of $E$ is $integral_(Ω_h) (ρ g η-σ κ)δ η dif X$ by @jump and the contact condition. Reading the two coefficients in the sum and comparing with @system gives
$ (δ cal(H))/(δ ψ)=ρ η_t, quad (δ cal(H))/(δ η)=-ρ ψ_t. $ <canonical>
The variables $η,ρ ψ$ are therefore a canonical pair. Substitution in the chain rule gives $cal(H)'=integral_(Ω_h) (ρ η_t ψ_t -ρ ψ_t η_t) dif X=0$.

If $p_a$ varies, the second identity becomes $δ cal(H)\/δ η=-ρ ψ_t-p_a$. The rate of work on the water is then $-integral_(Ω_h) p_a η_t dif X$. An air load does positive work where the surface falls. A pressure constant over the surface contributes nothing when excess volume is conserved.

== What work can a bed do? <bed-work>

For a finite moving bed let $p_b$ be the pressure of the water at the bottom. Dotting the bulk momentum equation with $ρ U$ gives the local energy law for $cal(E)=ρ(abs(U)^2/2+g z)$,
$ cal(E)_t + ∇_3 dot ((cal(E)+p)U)=0. $
For a material volume the transport of $cal(E)$ cancels its moving-limit terms. The remaining rate is $-integral p U dot n dif S$ on its boundary. The top gives $-integral_(Ω_h) (p_a-σ κ)η_t dif X$, whose tension term cancels the rate of surface energy, $-σ integral_(Ω_h) κ η_t dif X$. The bottom outward area vector is $(-∇d,-1) dif X$, so @bottom gives a further $-integral_(Ω_h) p_b d_t dif X$. The gravitational energy before subtracting still water is $ρ g integral_(Ω_h) (η^2-d^2)/2 dif X$. Removing the still column adds $ρ g integral_(Ω_h) d^2/2 dif X$. Its derivative adds $ρ g d d_t$ per unit area to the pressure work. With $K$ taken in the bulk, the bed contribution becomes
$ -integral_(Ω_h) (p_b-ρ g d)d_t dif X. $
A fixed impermeable bed makes this term vanish, whatever its slope.

== Which component of momentum? <momentum-law>

With zero exterior pressure consider a periodic direction with unit vector $bold(e)$ and write $∂_bold(e)$ for its derivative. Assume the bed is fixed and independent of this coordinate, the fields are periodic including the potential, and any walls are parallel to $bold(e)$. The component of momentum is
$ P_bold(e)=ρ integral_Ω ∂_bold(e) Φ dif Ω
     =-ρ integral_(Ω_h) ψ ∂_bold(e) η dif X = ρ integral_(Ω_h) η ∂_bold(e) ψ dif X. $ <impulse>
Indeed, integrate the horizontal derivative through the column. The derivative of the column integral integrates to zero over one period. Its upper-limit term is $ψ ∂_bold(e) η$, and its lower-limit term vanishes by the bed hypothesis. Integrating by parts gives the last form. At infinite depth take the same argument on truncated columns with convergent momentum. A uniform current needs separate treatment since its potential need not be periodic.

Translate both fields by a small distance along $bold(e)$. The extension translates with them by uniqueness and invariance of the bed and sides. A change of variables leaves the energy integral unchanged. Differentiating this identity and applying @canonical yields
$ 0=ρ integral_(Ω_h) (-ψ_t ∂_bold(e) η+η_t ∂_bold(e) ψ) dif X = P'_bold(e). $
The last equality follows by differentiating @impulse and integrating by parts. Thus a channel can conserve its longitudinal momentum while its walls change the transverse one. For an exterior pressure the same calculation gives $P'_bold(e)=integral_(Ω_h) p_a ∂_bold(e) η dif X$. A bed slope in direction $bold(e)$ introduces a lower-limit term as well as destroying the translation symmetry.

== How do we send the wave back? <reverse>

Take a fixed bed, the closed or periodic boundaries above and zero exterior load. If $(η,ψ)$ solves @system up to time $T$, set
$ η^ast (X,t)=η(X,T-t), quad ψ^ast (X,t)=-ψ(X,T-t). $
The first right side in @system is odd in $ψ$ by linearity of the extension. The second is even since the velocity terms are quadratic. Differentiation verifies both equations for the starred fields. This proof needs neither a flat bed nor horizontal translation symmetry. For a moving bed or prescribed load one would have to reverse the forcing history too.

A model of waves travelling one way holds no velocity that could change sign. There the profile itself is mirrored. If $u$ solves the Korteweg–de Vries equation $u_t+c u_x+α u u_x+β u_(x x x)=0$ (see #cite(<Boussinesq1877>,supplement:[p. 360]) and #cite(<Korteweg1895>,supplement:[p. 428])), so does $u^ast (x,t)=u(-x,T-t)$, because each term contains an odd number of derivatives and all four change sign together. The equation does not change under a shift, so a mirror at any other point serves as well. For a real field the mirror at the first point $x_0$ of the grid, $x_0+y arrow.r.bar x_0-y$, conjugates every Fourier coefficient of @dft. A complex wave envelope solving the nonlinear Schrödinger equation $i A_t+α A_(x x)+γ abs(A)^2 A=0$ with real $α$ and $γ$, derived for deep water in #cite(<Zakharov1968>,supplement:[p. 192, Eqs. (2.8)–(2.9)]) and for finite depth in #cite(<Hasimoto1972>,supplement:[p. 807, Eq. (4.5)]), is conjugated itself, since the conjugate of this equation differs only in the sign of its time derivative.

Let $R$ denote the reversal and $S_T$ exact evolution through duration $T$. For a unique smooth flow the preceding construction gives $R S_T R S_T=I$. Advance, reverse, advance and reverse again before comparing *both* fields. A comparison before the last reversal should find the original elevation and the negative of the initial potential in the same gauge. The test detects some kinds of artificial damping. A solver with the wrong frequency can pass it, so use a known solution too.

= How large is one Fourier mode? <fourier>

Sample an interval of length $L$ at $x_j=x_0+j L/N$, for $j=0,…,N-1$. The basis uses distance from $x_0$. Write
$ hat(u)_m=1/N sum_(j=0)^(N-1) u_j e^(-2π i j m\/N), quad
  u_j=sum_(m=0)^(N-1) hat(u)_m e^(2π i j m\/N). $ <dft>
For two indices $m,n$ the mean of $e^(2π i j(m-n)/N)$ over $j$ is one if $m=n$ modulo $N$. Otherwise the geometric sum vanishes since its ratio differs from one but its $N$th power is one. This proves inversion by substitution. Multiplying the inverse by its conjugate, averaging and applying the same identity removes every cross term. Thus
$ 1/N sum_j abs(u_j)^2 = sum_m abs(hat(u)_m)^2. $ <parseval>
Multiplication by $L$ gives the rectangular quadrature for the integral. For a trigonometric polynomial with all frequencies strictly below the Nyquist limit this also gives the exact integral. Indeed, no nonzero difference of two mode numbers can be a multiple of $N$. In two dimensions apply the argument on each axis and divide the forward transform by the product of the grid sizes.

== A real field in half the space <half>

Use `fft(u)/N` and `ifft(N .* a)` for coefficients and samples. The first entry is the mean. Entry $N$ represents mode $-1$ for $N>2$. A real field gives $hat(u)_(N-m)=overline(hat(u)_m)$ for $0<m<N$. Thus both members of a pair contribute to @parseval. The mean is alone, as is mode $N\/2$ for even $N$. This direct calculation needs only Julia.

#example("modes")

Use signed wavenumbers $k_m=2π m/L$ after replacing indices above $N\/2$ by $m-N$. Differentiation multiplies by $i k_m$. On a grid with an even number of points the exponentials of the two wavenumbers $±π N\/L$ have the same samples. The real cosine through these samples has zero odd derivatives at the points, so set that multiplier to zero for odd derivatives. Keep its magnitude for even derivatives and for dispersion.

Away from the Nyquist mode a change of grid origin by $Δ x$ multiplies a retained mode by $e^(i k_m Δ x)$ when the physical field stays fixed. A change in $N$ alone leaves the coefficient of a resolved mode unchanged if there is no aliasing. Sending the raw transform instead would multiply the received amplitude by $N$, and its quadratic energy by $N^2$.
