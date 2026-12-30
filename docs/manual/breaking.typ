// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak:true)
= When does a wave start breaking? <breaking>

A crest can slow down while the water beneath it keeps moving at the same speed. A front already breaking can stay above a falling threshold even as the water rises more slowly (@fig-breaking). The solver still has to decide how much energy to dissipate.

Choose the test by what you can measure. Track a crest for the flux ratio, use a reference velocity for the Breaking Celerity Index (BCI), or measure local slope and rise rate for a breaking zone. We derive the three tests below and show where to attach a dissipation model.

#drawing("breaking",placement:none,width:98%,caption:[Two ways to cross a breaking threshold in scaled units. Read the left curve from right to left. At water speed $0.8$, slowing the crest from $1$ to $0.9$ takes the flux ratio $B_x$ across the shaded band from $0.85$ to $0.86$. The dashed midpoint must be exceeded. At right, age $a$ starts at detection. A rise rate of $0.4$ suffices at scaled age $2.5$ but cannot start the event on its own. Equality counts here.]) <fig-breaking>

== Read the flags at one gauge <breaking-example>

Use gravity $g = 1$ and total depth $H = 1$. The rise rate $η_t$ is the time derivative of the surface elevation at a fixed gauge. With a known depth, a gauge record alone lets you check the rate threshold. The other tests need a velocity or a spatial slope. Use metres and seconds for dimensional data, excess pressure in pascals and energy per volume in joules per cubic metre.

The first two tests require a positive margin. The first compares the horizontal particle velocity with two crest speeds. The second compares a rise rate of $0.4$ with the BCI for a reference velocity $u_α = 0.5$. The still-water depth $d = 0.81$ converts the BCI to a slope.

Follow four samples in the third test. The slope $0.2$ stays below $0.35$. A rise of $0.65$ starts the clock at age zero. The next two readings of $0.4$ meet and then exceed the falling limit. The last reading belongs to a new front. Resetting its age to zero restores the initial limit, so the same rise fails. A falling surface never triggers the signed rate test.

To couple a solver, return a closure from #raw("breaking_model(problem)") and its test from #raw("breaking_criterion(model)"). The closure calls #raw("breaking_onset") on that test. At age $2.5$ the flag is true while the viscosity in @breaking-closure is still zero.

#example("breaking")

== Why does the tracked crest speed matter? <breaking-crest>

The slowdown measured by #cite(<Banner2014>,supplement:[pp. 3–4]) explains why we track the crest instead of inferring its speed from a period. The detector #name("BarthelemyBannerCriterion") uses the local flux of #cite(<Barthelemy2018>,supplement:[pp. 473–476, formulas (5.1)–(5.9)]). Write $bold(v)$ for the full water velocity, $p$ for pressure in excess of the ambient pressure and $z_0$ for the energy datum. The energy density and flux are
$ E = ρ g (z - z_0) + 1/2 ρ norm(bold(v))^2, quad bold(F) = (E + p) bold(v). $ <breaking-flux>

#proposition[For positive $E$ and nonzero signed crest velocity $c_x$, the surface index is $B_x = u_x \/ c_x$, where $u_x$ is the horizontal water velocity. Changing units consistently leaves this index and the norm ratio unchanged.] <breaking-invariance>

#proof[
Take the horizontal component of @breaking-flux and divide by $E c_x$. Cancellation gives
$ B_x = F_x/(E c_x) = (u_x)/(c_x) (1 + p/E). $ <breaking-ratio>
Ambient pressure on the free surface sets $p = 0$, leaving the stated ratio. For two horizontal components let $bold(u)$ and $bold(c)$ be water and crest velocities. Taking the axis along $bold(c)$ gives $u_x = bold(u) dot bold(c) \/ norm(bold(c))$ and $c_x = norm(bold(c))$. Substitution gives the two choices
$ B_"along" = (bold(u) dot bold(c))/(bold(c) dot bold(c)) (1 + p/E), quad
   B_"norm" = norm(bold(u))/norm(bold(c)) abs(1 + p/E). $ <breaking-projection>
The norm follows by dividing the horizontal flux magnitude by $E norm(bold(c))$. A change of speed units multiplies both velocities by the same factor, which cancels once in a norm ratio and twice in a projection. Pressure and energy density have identical units, so their factor cancels too.
]

For $bold(u) = (0,1)$ and $bold(c) = (1,0)$ the surface projection is zero and the norm ratio is one. Choosing #raw("projection = :norm") therefore counts transverse motion. The strict test requires $B_x > B_"th"$ with $B_"th" = 0.855$ by default, the midpoint of the band observed in deep and intermediate water.

== Which slope corresponds to the rise rate? <breaking-bci>

For a shallow front moving in the positive direction, #cite(<DAlessandro2008>,supplement:[pp. 1176–1178, formulas (2), (8), (11)–(15)]) replace the trough velocity by a reference velocity $u_α$. They sample the horizontal velocity at $z_α = -0.531 d$ relative to still water (p. 1177). Write $C > 0$ for the critical relative trough Froude number. At criticality their trough relation reads $C = (c_"crest" - u_α) \/ c_"trough"$. Solving for the speed scale and inserting $c_"crest" = sqrt(g H)$ gives the threshold used by #name("DAlessandroCriterion"),
$ "BCI" = (sqrt(g H) - u_α)/C, quad H = d + η, quad C = 1.47 " by default". $ <breaking-index>
Here $d$ is the still-water depth and $η$ the elevation, identified with the crest amplitude in the paper. The test requires $η_t > "BCI"$ in metres per second.

#proposition[For $g,d,H,C > 0$ the equivalent slope threshold is $tan φ_b = "BCI" \/ sqrt(g d)$. At fixed $g,d,C$ both thresholds increase strictly with $H$ and decrease strictly with $u_α$.] <breaking-slope>

#proof[
For a front translating locally at speed $sqrt(g d)$, differentiating $η(x,t) = f(x - sqrt(g d)t)$ gives $η_t = -sqrt(g d) η_x$. The descending front face has $tan φ = -η_x$. Division by the positive speed preserves the inequality in both directions,
$ η_t > "BCI" quad <==> quad tan φ > "BCI"/sqrt(g d) = tan φ_b. $
The conversion uses the first equality in formula (15) on p. 1178, retaining $1\/C$ instead of the rounded $0.68$. Differentiating @breaking-index gives
$ (∂ "BCI")/(∂ H) = g/(2 C sqrt(g H)) > 0, quad
   (∂ "BCI")/(∂ u_α) = -1/C < 0. $
Division by the fixed positive $sqrt(g d)$ preserves both signs.
]

Supply #raw("depth = d") to obtain the equivalent slope. Without the translating-front assumption this number remains a conversion of the threshold. The rate test still works without measuring a slope. A reference velocity larger than $sqrt(g H)$ gives a negative threshold, which the function retains.

At the gauge in @breaking-example the threshold is $(1 - 0.5) \/ 1.47 approx 0.340$ and the equivalent slope is $0.340 \/ 0.9 approx 0.378$. A rise rate of $0.4$ passes the test. Its equivalent slope is $0.4 \/ 0.9 approx 0.444$, which also exceeds $0.378$. The slope $0.2$ in the zone test is a separate observation.

For a dimensional check, take a rise rate of $2.1$ m/s and a reference velocity of $0.9$ m/s in $1.5$ m of water. Keep the still-water depth of $1.25$ m separate.

#example("breaking_front")

#pagebreak(weak:true)
== How long does the lower threshold last? <breaking-age>

A front can keep breaking after its rise rate has fallen below the initiation threshold. The detector #name("KazoleaRicchiutoCriterion") combines a local slope test with an age-dependent rate test. The flagging rules in #cite(<Kazolea2018a>,supplement:[p. 20]) use $norm(nabla η) ⩾ tan φ_c$ or $abs(η_t) ⩾ γ sqrt(g H)$, with $φ_c$ from $15°$ to $30°$ and initial $γ$ from $0.3$ to $0.65$. The calculations of #cite(<Kazolea2024>,supplement:[§2.4]) typically use $30°$ and $0.6$.

WaterWaveBase takes a nonnegative slope magnitude, with default threshold $0.35$, and tests the signed rise rate $η_t$. Pass its absolute value for the two-sided convention. The linear transition of #cite(<Kennedy2000>,supplement:[p. 40, formulas (9)–(13)]) uses still-water depth. Here the solver supplies the total depth $H$ for both scales. For elapsed time $a ⩾ 0$ and duration factor $D > 0$, put
$ T^* = D sqrt(H/g), quad s = min(1,a/T^*), quad
  γ(a) = γ_I + s (γ_F - γ_I). $ <breaking-transition>
The rate flag tests $η_t ⩾ γ(a) sqrt(g H)$. The defaults are $γ_I = 0.65$, $γ_F = 0.15$ and $D = 5$.

#proposition[For fixed $H,g > 0$ and $0 ⩽ γ_F ⩽ γ_I$, the coefficient is continuous, piecewise linear and nonincreasing. Its exact range is $[γ_F,γ_I]$ and the rate threshold has range $[γ_F sqrt(g H),γ_I sqrt(g H)]$.] <breaking-bounds>

#proof[
Since $T^* > 0$, the weight $s$ lies in $[0,1]$. Expanding $(1-s)γ_I + s γ_F$ recovers @breaking-transition. Subtracting $γ_F$ gives $(1-s)(γ_I - γ_F) ⩾ 0$, and subtracting the coefficient from $γ_I$ gives $s(γ_I - γ_F) ⩾ 0$. Both bounds are attained, at zero and at $T^*$. On the first interval the slope is $(γ_F - γ_I)\/T^* ⩽ 0$. At the join the left limit is $γ_I + γ_F - γ_I = γ_F$, exactly the value on the constant branch. Thus every intermediate value occurs. Multiplication by $sqrt(g H)>0$ gives the asserted rate bounds.
]

The solver starts the clock on detection, advances it while tracking the event and resets it for a new front. A changed depth changes both scales. In @fig-breaking the threshold stays at $0.15$ after age $5$ at unit depth and gravity.

== What does a depth contrast measure? <breaking-froude>

After grouping flagged cells, use #name("zone_froude") with the largest and smallest total depths in a zone. The zone measure of #cite(<Kazolea2018a>,supplement:[p. 20]) uses both extrema. A pointwise velocity divided by $sqrt(g H)$ measures a different quantity.

#proposition[For $H_max ⩾ H_min > 0$, the zone Froude number satisfies $"Fr" ⩾ 1$, with equality only at uniform depth.] <breaking-zone-bound>

#proof[
Set $r = H_max \/ H_min ⩾ 1$. Dividing numerator and denominator by $H_min^2$ and subtracting one yields
$ "Fr"^2 = (H_max (H_max + H_min))/(2 H_min^2) = (r(r + 1))/2,
  quad "Fr"^2 - 1 = ((r-1)(r+2))/2 ⩾ 0. $ <breaking-zone>
The factor $r+2$ is positive, so equality requires $r = 1$. Taking the positive root gives the claim. For example, doubling the depth gives $"Fr" = sqrt(3)$.
]

A finite #raw("froude_onset") enables a third, inclusive test when the caller supplies #raw("froude"). Any one of the three flags suffices. The default infinite threshold leaves this optional trigger off. Grouping cells and deciding when to retire a breaking zone remain solver choices.

#pagebreak(weak:true)
== Where does the lost energy go? <breaking-closure>

A Layer 2 solver attaches an #name("AbstractBreakingModel") to a problem through #name("breaking_model"). The query #name("breaking_criterion") follows that link to an #name("AbstractBreakingCriterion"). Both queries return #raw("nothing") for an unconfigured problem.

Extend #name("breaking_onset") on the closure and call it on the criterion inside that method. The solver owns the history, fluxes and source terms. An unimplemented closure query or evaluation raises #name("NotImplementedError").

The example #raw("GaugeEddy") illustrates an #raw("EddyViscosityBreaking") closure with a unit mixing coefficient and positive rate limits. At equality Kennedy’s ramp in formula (12) is zero even though the flag is true. Multiplying the ramp by $H η_t$ gives viscosity in square metres per second.

#example("breaking_solver")

A #raw("RollerBreaking") closure can transport enstrophy $φ ⩾ 0$ in inverse seconds squared. Here $φ$ changes meaning from the earlier face angle. In one horizontal dimension #cite(<Kazakova2019>,supplement:[pp. 568–570 and 578, formulas (3.62), (4.2), (4.3), (5.1) and (5.12)]) give the production term $8 ν_T (∂_x u)^2 \/ H$ and the loss $2 ⟨ε⟩ \/ H$. Substituting $⟨ε⟩ = C_r H^2 φ^(3\/2) \/ 2$ cancels the two and one factor of $H$. The resulting balance, written with the solver's divergence in place of the one-dimensional derivative, is
$ ∂_t (H φ) + nabla dot (H bold(u) φ)
  = (8 ν_T)/H (nabla dot bold(u))^2 - C_r H φ^(3\/2). $ <breaking-enstrophy>
Here $bold(u)$ is the depth-averaged velocity, $ν_T = H^2 sqrt(φ) \/ R$ is the active eddy viscosity, $R > 0$ is a turbulent Reynolds number and $C_r ⩾ 0$ sets the decay. The divergence form in two horizontal dimensions is a solver extension. The paper's formula (5.12) evolves a separate virtual enstrophy with production in compression to decide when to activate the physical viscosity. The local tests above can supply alternative flags without advancing either field.

#pagebreak(weak:true)
