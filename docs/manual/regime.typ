// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which model fits the wave? <regime>

A swell of length 100 metres enters water ten metres deep. A program for shallow water moves its crests 6.2 per cent too fast. After sixteen wavelengths they stand a whole wavelength ahead of the sea. A program for deep water moves them 34 per cent too fast. Both programs run to the end without a complaint. One product tells in advance which of them to trust, the wavenumber times the depth.

== Shallow, intermediate and deep <depths>

Take gravity alone and put $ξ=k d$. By @dispersion the speed of a crest satisfies $c^2=g d tanh(ξ)/ξ$. Following #cite(<Dean1991>,supplement:[p. 64]) the water is *shallow* for $ξ ⩽ π\/10$, when the wave is at least twenty depths long, *deep* for $ξ ⩾ π$, when it is at most two depths long, and *intermediate* in between. At the first limit $sqrt(g d)$ is 1.6 per cent too large, at the second $sqrt(g\/k)$ is 0.2 per cent too large. The words belong to the wave as much as to the water. An ocean of four kilometres is shallow for a tsunami and deep for the wind sea above it.

== Five simple speeds <five>

A model of long waves replaces $tanh(ξ)/ξ$ by a simpler expression $r(ξ)$ and moves a small wave at $c_m=sqrt(g d r)$. The five rows below compare the shallow water equations (see #cite(<Craik2004>,supplement:[p. 19]) and #cite(<Whitham1974>,supplement:[pp. 456–459])), the Korteweg–de Vries equation (see #cite(<Boussinesq1877>,supplement:[p. 360]) and #cite(<Korteweg1895>,supplement:[p. 428]), written for the speed itself, $c_m=sqrt(g d)(1-ξ^2\/6)$, which can change its sign), the equations of Serre, Green and Naghdi (see #cite(<Serre1953a>,supplement:[p. 860]), #cite(<Su1969>,supplement:[p. 536]) and #cite(<Green1976>,supplement:[p. 244])), their improved-dispersion form (see #cite(<Clamond2015c>,supplement:[pp. 249–251])) and the deep-water limit (see #cite(<Whitham1974>,supplement:[p. 405])).

#table(columns:(1.5fr,1.05fr,.75fr), align:(left,center,center),
 table.header([*Model*],[$r=c_m^2/(g d)$],[*First error*]),
 [Shallow water equations],[$1$],[$ξ^2\/6$],
 [Korteweg and de Vries],[$(1-ξ^2\/6)^2$],[$-19ξ^4\/360$],
 [Serre, Green and Naghdi],[$1/(1+ξ^2\/3)$],[$-ξ^4\/90$],
 [Improved Serre, Green and Naghdi],[$(1+ξ^2\/15)/(1+2ξ^2\/5)$],[$ξ^6\/3150$],
 [Deep water],[$1\/ξ$],[$e^(-2ξ)$])

The last column gives the leading term of the relative error $e=c_m/c-1$, for small $ξ$ in the first four rows and for large $ξ$ in the last. It follows from the series of $tanh$ in @limits. For the fourth row the series of $r$ agrees with that of $tanh(ξ)/ξ$ up to $ξ^4$, and the difference of the next coefficients is $-4\/75+17\/315=1\/1575$. The square root halves it.

#proposition[For $ξ>0$ the errors of the shallow water equations and of the improved equations are positive and increase strictly. Those of the equations of Korteweg and de Vries and of Serre, Green and Naghdi are negative and decrease strictly. The error of the deep-water formula is positive and decreases strictly to zero.] <errors-grow>

A model therefore reaches a given level of error at one value of $k d$ at most. @limits-table turns an accuracy into a limit on $k d$, and the function #name("wave_regime") returns the five errors for a given wave.

#figure(kind:table,placement:none,numbers-table("limits",compact:true),caption:[The value of $k d$ at which the speed of a small wave is wrong by the given amount. The first four models hold below it, the last one above it.]) <limits-table>

#drawing("limits",placement:none,width:97%,caption:[Error of the speed of a crest in five simple models. Between the dotted lines the error is less than 2.5 per cent. The vertical lines separate shallow, intermediate and deep water.]) <fig-limits>

#proof[
Put $s=ξ/tanh(ξ)$. The ratio of speeds is $c_m/c=sqrt(s r)$, apart from the sign of $1-ξ^2\/6$ in the second row. Now
$ s'/s = 1/ξ - 2/sinh(2ξ) = (sinh(2ξ)-2ξ)/(ξ sinh(2ξ)) > 0. $ <growth>
As $s$ tends to one at zero, this settles the first row. In the last row $s r=1/tanh(ξ)$, which decreases strictly to one.

For the third row the logarithmic derivative of $s r$ is
$ 1/ξ-2/sinh(2ξ)-(2ξ)/(3+ξ^2) = (3-ξ^2)/(ξ(3+ξ^2)) - 2/sinh(2ξ). $
It has the sign of $(3-ξ^2)sinh(2ξ)-2ξ(3+ξ^2)$. In the first product the coefficient of $ξ^(2n+1)$ is
$ 2^(2n-1)/((2n+1)!) (12-2n(2n+1)). $
For $n=0,1$ it equals $6$ and $2$, which the second product removes. For $n ⩾ 2$ it is negative. Thus $s r$ decreases strictly from one.

For the fourth row the logarithmic derivative of $s r$ is
$ 1/ξ-2/sinh(2ξ)+(2ξ)/(15+ξ^2)-(4ξ)/(5+2ξ^2)
 = (75-15ξ^2+2ξ^4)/(ξ(15+ξ^2)(5+2ξ^2)) - 2/sinh(2ξ). $
It has the sign of $(75-15ξ^2+2ξ^4)sinh(2ξ)-2ξ(75+35ξ^2+2ξ^4)$. With $m=2n(2n+1)$ the coefficient of $ξ^(2n+1)$ in the first product is
$ 2^(2n-3)/((2n+1)!) (1200-60m+2m(2n-1)(2n-2)). $
For $n=0,1,2$ it equals $150$, $70$ and $4$, which the second product removes. For $n=3$ the bracket is $360$. For $n ⩾ 4$ we have $(2n-1)(2n-2) ⩾ 42$, so the bracket is at least $1200+24m$. Thus $s r$ increases strictly from one.

In the second row the ratio of speeds is $(1-ξ^2\/6)sqrt(s)$. Comparing the two series term by term gives $sinh x-x ⩽ (x^2\/6) sinh x$ for $x>0$, since $x^(2n+1)\/(2n+1)! ⩽ (x^2\/6)x^(2n-1)\/(2n-1)!$ for $n ⩾ 1$. With $x=2ξ$ in @growth this yields $s'\/(2s) ⩽ ξ\/3$. For $0<ξ<sqrt(6)$ the logarithmic derivative of the ratio is therefore at most $ξ\/3-2ξ\/(6-ξ^2)<0$. For $ξ ⩾ sqrt(6)$ the first factor is at most zero and decreases while $sqrt(s)$ is positive and increases, so the product decreases too. It starts from one at $ξ=0$.
]

To obtain @limits-table bisect $[0,20]$ for 200 steps at 256 bits, retaining the side where the absolute error crosses the chosen level. The errors bracket all four levels by substitution at the endpoints and @errors-grow gives uniqueness. The second row deserves a warning. Its speed vanishes at $k d=sqrt(6) ≈ 2.45$, and shorter waves run backwards, a short-wave defect analysed in #cite(<Benjamin1972a>,supplement:[p. 56, Eq. (2.23)]). An initial condition with a jump contains such waves whatever its length.

== What the amplitude adds <height>

The formulas above concern waves of vanishing height. An amplitude $a$ brings two more numbers, the steepness $k a$ and the relative amplitude $a\/d$. In a long wave the relative amplitude competes with dispersion, which enters through $(k d)^2$. Their quotient is the number of Ursell,
$ "Ur" = (a\/d)/(k d)^2 = a/(k^2 d^3). $ <ursell>
Compare values from different books with care. With the wavelength $λ$ in place of $1\/k$, as #cite(<Ursell1953>,supplement:[pp. 685–687]) wrote it, the number is $4π^2$ times larger, and with the height from trough to crest as well, as #cite(<Dean1991>,supplement:[pp. 303–304]) write it, $8π^2$ times. Its size can be read on a regular train of waves. The expansion of #cite(<Dean1991>,supplement:[p. 304, Eq. (11.39)]) to second order in the amplitude adds a harmonic of twice the wavenumber. Its height relative to the first is
$ (k a)/4 (cosh ξ (2+cosh 2ξ))/(sinh^3 ξ) ∼ 3/4 "Ur" quad "as" ξ → 0. $
When Ur is small a long train is close to a sine. As it grows the crests sharpen and the troughs flatten. In the long-wave limit at $"Ur"=1\/3$ the predicted harmonic is a quarter of the wave. The sum $cos θ+cos(2θ)\/4$ is flat at the trough $θ=π$, where its second derivative $1-4\/4$ vanishes, and a larger harmonic raises a second crest there that no real train has. The expansion in powers of the amplitude has then failed, however low the wave, see #cite(<Dean1991>,supplement:[p. 304, Eqs. (11.41)–(11.43)]). The equations of Korteweg and de Vries and of Serre, Green and Naghdi are made for that case. The number tells nothing about short waves, whose harmonic depends on the steepness $k a$ alone, nor about the time after which a front breaks.

#example("regime")

The tsunami is shallow and its number of Ursell is small. The swell needs dispersion. The formula above puts its next harmonic near a quarter of its amplitude, so its shape needs a nonlinear model as well. The deep-water formula suits only the wind wave. Every model listed under a wave moves a small wave of its length with an error below one per cent. The program takes amplitudes. For a sine the amplitude is half the height from trough to crest.

How high can a wave be? The highest waves over a flat bed end in a corner. Stokes showed in 1880 that its angle is 120 degrees (see #cite(<Craik2005>,supplement:[p. 37])), and #cite(<Williams1981>,supplement:[pp. 140, 155, 162–163]) computed the waves for all depths. From trough to crest they reach $0.141 λ$ in deep water, and a solitary wave reaches $0.833 d$. On the 22 tabulated pairs $(d\/λ,H_w\/d)$ from pp. 162–163, the largest relative excess of the estimate $0.141063 λ thin tanh(k d)$ over the height $H_w$ is #number("heightRule") per cent at a wavelength of #number("heightRuleLength") depths. Estimates of this form go back to Miche in 1944, see #cite(<Holthuijsen2007>,supplement:[p. 189, Eq. (6.4.19)]). Long before that height a wave is no longer a sine. Its harmonic of wavenumber $2k$ travels with the crests, and a model has to carry this shorter wave as well.

== What happens at the limits of depth? <ratio-limits>

The improved ratio poses a difficulty when $ξ=k d$ is large. For example, at $ξ=10^200$ its numerator and its denominator both overflow in `Float64`. Their quotient is still close to one sixth.

For the two Serre speeds set $b=0$ or $1\/15$. Divide numerator and denominator by $ξ^2$ only above one. This gives the same function,
$ r_b=cases((1+b y)/(1+(b+1\/3)y) & quad y=ξ^2 quad "for" ξ ⩽ 1, (y+b)/(y+b+1\/3) & quad y=(1\/ξ)\/ξ quad "for" ξ>1). $
The auxiliary value $y$ can round to zero but cannot overflow. With $s=ξ\/tanh(ξ)$ the squared speed ratio is $s r_b$. As $ξ$ grows, $s∼ξ$, so the classical ratio squared is asymptotic to $3\/ξ$ and the improved one to $ξ\/6$. In the other three models the ratios themselves behave as $sqrt(ξ)$, $-ξ^(5\/2)\/6$ and $1$, respectively. Thus at infinite depth the five errors in the order of @five are
$ (+∞, -∞, -1, +∞, 0). $
At finite depth and zero wavenumber take $s=1$. The four long-wave errors vanish and the deep-water error is infinite. If depth itself is infinite the deep limit takes priority, even at zero wavenumber.

In #name("wave_regime") the product $k d$, its comparison with the limits of @depths and the speed ratios use at least `Float64`. Only the results are converted back to the common floating-point type. Subtracting one can erase a small discrepancy altogether. In that case use the leading terms in @five or recompute at higher precision. A rounded ratio near a boundary need not reproduce the classification.

For @ursell first form $A=a\/d$. A zero ratio gives zero, including zero amplitude and infinite depth. Otherwise evaluate $(A\/ξ)\/ξ$. At finite depth with $a>0$ this gives infinity for $k=0$ if $A$ remains positive. For $k=10^(-200)$, $d=1$ and $a=10^(-300)$ the square of $ξ$ rounds to zero in `Float64` but the successive divisions give about $10^100$. They cannot restore an amplitude ratio already rounded to zero.

The answer of #name("wave_regime") holds the word `regime`, the numbers `kd`, `depth_ratio` for $d\/λ=k d\/(2π)$ and `tanh_kd`, the measures `steepness` for $k a$, `nonlinearity` for $a\/d$ and `ursell`, and the five `speed_errors`. Without an amplitude the three measures are `nothing`. In infinite depth `kd` is infinite, even at $k=0$.

== When should a solver refuse a sea? <refuse>

A model outside of its range gives smooth and wrong answers. A solver can prevent this before the first step. It must judge the waves that carry the sea and never the grid, because a fine grid holds short waves without energy, and refusing them would punish accuracy. The peak of the spectrum is not enough either. Take water one metre deep and two waves in it, one of amplitude ten millimetres with $k=1$ and one of nine millimetres with $k=4$ rad/m.

#example("share")

At the peak the equations of Serre, Green and Naghdi are nearly exact. They still move 45 per cent of the variance much too slowly. The function #name("check_regime") finds this. It adds up the variance of the waves whose speed the model misses and leaves the mean level out. One rule serves every model. If more than a tenth of the variance runs at a speed wrong by more than ten per cent, the sea is refused. If more than a tenth is wrong by more than 2.5 per cent, there is a warning.

A swell whose waves have nearly the same length passes up to the values of @limits-table. A wind sea has a long tail of short waves and stops earlier. Its fully developed spectrum in deep water, due to Pierson and Moskowitz, is proportional to $ω^(-5) exp(-5\/4 thin (ω_p\/ω)^4)$ with the frequency $ω_p$ of the peak, see #cite(<Holthuijsen2007>,supplement:[p. 158, Eq. (6.3.13)]). The integral of this function is elementary. The part of the variance above the frequency $ω$ is
$ 1-exp(-5/4 (ω_p/ω)^4). $
The quantiles derived in @shares give @seas-table with $ω^2=g k tanh(k d)$. It keeps the same form of the spectrum in water of any depth, which is a simplification. A sea with its peak at $k d=2$ is already too short for the equations of Serre, Green and Naghdi, though its peak alone would pass.

#figure(kind:table,placement:none,numbers-table("seas",compact:true),caption:[The value of $k d$ at the peak of a wind sea that the rule just accepts. The first four models carry seas with a smaller value, and the last one carries seas with a larger value.]) <seas-table>

Choose `regime_check = :strict` to stop, `:warn` to proceed with a warning or `:off` to proceed in silence. The answer holds the choice, `regime_check`, and two shares of the variance, `warn_share` and `stop_share`. Save them with the results. Later steepening can create short waves that the initial check cannot see.

== Which waves decide the warning? <shares>

A strong mean level should never hide a short wave. Let $v_j$ be the variance carried by the mode of wavenumber magnitude $k_j$. For a cosine of amplitude $a_j$ this is $a_j^2\/2$, since the mean square of a cosine is one half. Orthogonality adds these contributions for distinct modes. Count both signs when using a two-sided Fourier spectrum, or combine their powers once. With $I={j:k_j>0, v_j>0}$ the share is
$ W(ℓ)=(sum_(j in I) v_j bold(1)_(abs(e(k_j d))>ℓ))/(sum_(j in I) v_j). $ <share-law>
The indicator is one only for a strict excess. An empty sum gives share zero by convention. For the sea in @refuse the offending share is $9^2\/(10^2+9^2)$, whatever the common amplitude unit. Equality at either the error limit or the share limit passes that test.

The two shares use $ℓ=1\/40$ and $1\/10$. In strict mode a second share above a tenth stops the run. Otherwise a first share above a tenth gives a warning. Warning mode gives one warning for either excess. Silent mode still computes both shares. The message identifies the largest variance among the offending modes at the applicable level, keeping the first in a tie. It gives that wave's signed error. The advice lists all other models from @five that pass the tighter test, or, if none, those passing the looser one. With a user function all five are candidates. If none fits, use equations for arbitrary depth.

Use nonnegative finite weights on an array of the same shape as the wavenumbers. A common factor cancels in @share-law. If the sum overflows, the function divides all $n$ weights by $2n$ and adds again. Each is then at most the largest number of the machine divided by $2n$, so the second sum stays below half of that number. The sums and the comparisons use at least `Float64` and are rounded, so a sea very close to a boundary can change sides. For other equations supply a function of $k d$. It must return the same signed relative error on repeated calls. A value of `NaN` at any contributing mode stops the check with an `ArgumentError`, even in silent mode.

*What does the wind spectrum change?* Differentiating $exp(-5\/4 thin (ω_p\/ω)^4)$ gives a constant times the spectrum in @refuse. Its limits are zero and one, so it is the fraction below $ω$. The frequencies leaving a tenth above and below, respectively, are $r_+ ω_p$ and $r_- ω_p$, where
$ r_+ = (5/(4 ln(10\/9)))^(1\/4) ≈ #number("upper"), quad r_- = (5/(4 ln 10))^(1\/4) ≈ #number("lower"). $
For a limit $x$ in @limits-table use $r_+$ for long waves and $r_-$ for deep water. Squaring the frequency ratio in @dispersion gives $y thin tanh y=x thin tanh x\/r^2$ for $y=k_p d$. The left side increases from zero. The same 200 halvings on $[0,20]$ give @seas-table. The frequency factors and the limits enter in double precision. A calculation with 256 bits throughout prints the same table.
