// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Guided tutorials <tutorials>

The five tutorials in this chapter use `WaterWaveBase` alone. Each tutorial begins with a hand-checkable prediction, confronts intuition with exact computation, breaks one realistic assumption so that a guardrail catches it, recovers cleanly and closes with a boundary check and real-record checklist. Every program matches its online page line for line and runs inside one shared Julia session.

== Tutorial 1: Shoaling a swell from ocean to beach <tutorial-shoaling>

A coastal buoy in $200$ m of seawater records a $12$ s swell travelling shoreward across $40$ m, $15$ m and $2$ m depths. In deep water ($k d ⩾ π$, see #cite(<Dean1991>,supplement:[p. 64])), linear water-wave theory (going back to Laplace, Poisson and Airy, see #cite(<Craik2004>,supplement:[pp. 3, 6, 19]) and #cite(<Whitham1974>,supplement:[pp. 403–405])) predicts $λ_∞ = g T^2\/(2 π) approx 224.8$ m, $c_∞ approx 18.73$ m\/s and $c_(g,∞) = c_∞\/2 approx 9.37$ m\/s (@linear and @bracket). Step 1 builds a spherical #name("CoastalGridDomain") and inverts the buoy record.

#example("tut_shoaling-1")

#drawing("tut_shoaling_schematic",placement:none,width:98%,caption:[Left: vertical coastal shelf section showing a $12$ s swell shortening from $200$ m to $2$ m depth across the four stations. Right: linear shoaling amplitude factor $K_s = sqrt(c_(g,∞)\/c_g)$ showing the outer-shelf minimum near $35$ m before nearshore amplification.]) <fig-tut_shoaling_schematic>

Step 2 sweeps fixed frequency shoreward. Although the crest speed falls monotonically, the packet speed rises by nearly twenty per cent at $40$ m depth before slowing in shallow water (@bounds and #cite(<Lannes2013>,supplement:[pp. 15, 22])), while the naive shallow estimate $T sqrt(g d)$ misses the $15$ m wavelength by $7.5$ per cent.

#example("tut_shoaling-2")

#drawing("tut_shoaling",placement:none,width:98%,caption:[Left: crest speed $c$, packet speed $c_g$ and shallow-water speed $sqrt(g d)$ of a $12$ s swell shoaling from $250$ m to $1$ m depth, showing the intermediate-water group-speed peak near $40$ m. Right: relative wavelength errors of shallow-water and deep-water approximations across the shelf, with the shaded $plus.minus 5$ per cent accuracy band.]) <fig-tut_shoaling>

#animation("tut_shoaling_anim",placement:none,width:98%,caption:[Four key snapshots of a $12$ s swell packet shoaling from $200$ m to $2$ m depth, showing the dashed envelope accelerating through the outer-shelf group-speed peak near $40$ m while crests compress nearshore (animated on the online tutorial page).]) <fig-tut_shoaling_anim>

Step 3 tests a $1$ cm laboratory ripple on $5$ cm of fresh water (@minima), where capillary restoring forces follow Thomson's 1871 theory, see #cite(<Craik2005>,supplement:[p. 36]) and #cite(<Whitham1974>,supplement:[p. 403, formula (12.1)]). Omitting `density` with nonzero `surface_tension` triggers `ArgumentError`, while mistakenly passing `density = 1.0` with SI surface tension inflates $σ\/ρ$ by $1000$ and multiplies $ω$ by $27.3$.

#example("tut_shoaling-3")

Step 4 rescales to dimensionless solver units with length scale $L_0 = d$, speed scale $U_0 = sqrt(g d)$ and inverse Bond number $B = σ\/(ρ U_0^2 L_0)$, following @scales, @input-scale and #cite(<Lannes2013>,supplement:[p. 13, formula (1.17)]), reproducing the SI group speed to machine precision.

#example("tut_shoaling-4")

#drawing("tut_shoaling_capillary",placement:none,width:98%,caption:[Left: angular frequency of fresh-water waves on $5$ cm depth contrasting exact SI density against gravity-only dispersion and the $27.3$-fold inflation caused by unit density with SI surface tension. Right: dimensionless group-speed curves confirming exact Bond-number collapse of the $1$ cm ripple.]) <fig-tut_shoaling_capillary>

Step 5 verifies the $k = 0$ limits and round-trip inversion of #name("wavenumber") across `Float32`, `Float64` and `BigFloat`. For real records, keep all physical constants in one consistent unit system, convert spherical degrees to metres before computing wavenumbers, pass `density` whenever `surface_tension > 0` and inspect $c_g\/c$ on intermediate shelves.

#example("tut_shoaling-5")

== Tutorial 2: Choosing a model for a realistic sea <tutorial-regime>

A coastal buoy in $d = 10$ m depth records a wind sea with peak period $T_p = 7$ s and significant wave height $H_s = 1.6$ m. At the peak alone ($k_p d approx 1.05$, intermediate water under #cite(<Dean1991>,supplement:[p. 64])), the Serre–Green–Naghdi equations (derived in #cite(<Serre1953a>,supplement:[p. 860]), #cite(<Su1969>,supplement:[p. 536]) and #cite(<Green1976>,supplement:[p. 244])) sit inside their one-per-cent speed-error bound (@limits-table). Step 1 verifies that peak-only estimate alongside the parameter $"Ur"$ of #cite(<Ursell1953>,supplement:[pp. 685–687]) (@regime and @errors-grow).

#example("tut_regime-1")

Step 2 builds an $80$-mode discrete Pierson–Moskowitz spectrum, see #cite(<Holthuijsen2007>,supplement:[p. 158, formula (6.3.13)]), over $[0.5 ω_p, 4 ω_p]$ and submits it to #name("check_regime") for `:serre` (@refuse and @shares). Strict mode raises #name("RegimeValidityError") because $11.7$ per cent of total variance travels with more than $10$ per cent speed error, recommending `:improved_serre`, the improved-dispersion system of #cite(<Clamond2015c>,supplement:[pp. 249–251]).

#example("tut_regime-2")

#animation("tut_regime_anim",placement:none,width:98%,caption:[Four snapshots of the $80$-mode $7$ s Pierson–Moskowitz coastal sea in $10$ m depth comparing exact linear Airy propagation against classical Serre–Green–Naghdi and improved Serre–Green–Naghdi (animated on the online tutorial page).]) <fig-tut_regime_anim>

Step 3 compares all five built-in models and confirms that `:improved_serre` passes strict mode cleanly with $2.8$ per cent refusal share.

#example("tut_regime-3")

#drawing("tut_regime",placement:none,width:98%,caption:[Left: $80$-mode $7$ s Pierson–Moskowitz variance spectrum in $10$ m water shaded by Serre–Green–Naghdi speed error across the full band up to $k d approx 13.1$, showing the peak inside the safe band while $11.7$ per cent of variance lies in the refused tail. Right: warning and refusal variance shares across all five built-in models and custom BBM against the $10$ per cent threshold.]) <fig-tut_regime>

Step 4 passes a custom regularized Benjamin–Bona–Mahony (BBM) dispersion error function ($c\/c_0 = 1\/(1 + (k d)^2\/6)$, introduced in #cite(<Peregrine1966>,supplement:[p. 322, formula (3)]) and analysed in #cite(<Benjamin1972a>,supplement:[pp. 48, 54, 57, Eqs. (1.2), (2.19) and (2.25)]), giving $26.9$ per cent refusal and $63.5$ per cent warning compared with $51.7$ and $92.6$ per cent for the unidirectional long-wave equation of #cite(<Korteweg1895>,supplement:[p. 428])) directly into #name("check_regime"), checks Miche's limiting wave height (see #cite(<Holthuijsen2007>,supplement:[p. 189, formula (6.4.19)]), #cite(<Williams1981>,supplement:[pp. 140, 162–163]) and @height) and contrasts #name("ParametricSurface") on #name("BoundedBasinDomain") with #name("OverturningSurfaceError") on folded graphs.

#example("tut_regime-4")

#drawing("tut_regime_surfaces",placement:none,width:98%,caption:[Left: linear phase-speed ratios across relative depth comparing exact Airy dispersion against improved Serre, classical Serre, custom BBM, and KdV inside the $plus.minus 10$ per cent guard band. Right: single-valued #name("GraphSurface") compared with an overturning #name("ParametricSurface") whose folded overhang raises #name("OverturningSurfaceError").]) <fig-tut_regime_surfaces>

Step 5 checks exact invariance under a large $k = 0$ mean offset and shows that a bimodal swell-plus-chop sea causes `:improved_serre` to refuse and advise full-depth equations. For real coastal spectra, test the full variance distribution rather than $T_p$ alone, check Ursell and Miche limits separately and log the named tuple from #name("check_regime").

#example("tut_regime-5")

== Tutorial 3: Building a symmetric, differentiable solver <tutorial-solver>

Consider a $16$-site periodic focusing wave-envelope lattice $dif u_j\/dif t = i[(u_(j+1) - 2 u_j + u_(j-1))\/h^2 + γ |u_j|^2 u_j]$, a discrete counterpart of the cubic nonlinear Schrödinger envelope equation derived in #cite(<Zakharov1968>,supplement:[p. 192, Eqs. (2.8)–(2.9)]) and #cite(<Hasimoto1972>,supplement:[p. 807, formula (4.5)]). Step 1 wraps it in #name("AbstractWaveProblem"), #name("AbstractWaveState") and #name("EnvelopeSurface"), declares #name("PhaseRotation"), #name("SpatialReflection") and #name("TimeReversal"), and checks equivariance (@solver and @symmetries).

#example("tut_solver-1")

#drawing("tut_solver_symmetries",placement:none,width:98%,caption:[Three discrete symmetries of the $16$-site focusing envelope lattice: phase rotation with tangent Goldstone arrows in the complex plane, spatial reflection about the origin, and complex-conjugate time reversal.]) <fig-tut_solver_symmetries>

Step 2 implements the real-linear Fréchet derivative #name("jacobian_action") and exact real-paired #name("adjoint_action") under $chevron.l a, b chevron.r_RR = "Re" sum overline(a)_j b_j$, verifying both Goldstone equivariance (@goldstone, @Budanur2015 and #cite(<Beyn2014a>,supplement:[pp. 106–107, 114–115])) and adjoint pairing (@operators) to $10^(-14)$.

#example("tut_solver-2")

Step 3 demonstrates how treating $|u|^2 u$ as holomorphic breaks both inner-product pairing and Goldstone equivariance at order one, and verifies that unimplemented verbs raise #name("NotImplementedError").

#example("tut_solver-3")

Step 4 implements #name("taylor_jet") through cubic order (following asymptotic numerical path following in #cite(<Najah1998>,supplement:[pp. 31–33])), checks bilinear polarization (@polarization) and uses #name("CheckpointingPlan")`(64, 4)` with #name("checkpoint_schedule") (@binomial-optimal, #cite(<Griewank2000>,supplement:[pp. 19–35]) and #cite(<Griewank2003>,supplement:[pp. 350–359])) on an explicit Euler step (used solely as a simple discrete propagator for the gradient check, while the semidiscrete lattice conserves energy) to compute the exact $64$-step gradient in only $4$ stored slots ($200$ unrecorded forward steps), agreeing with central finite differences below $10^(-9)$.

#example("tut_solver-4")

#drawing("tut_solver",placement:none,width:98%,caption:[Left: finite-difference verification V-curve for the $64$-step $4$-slot checkpointed adjoint, separating the exact real-paired adjoint from a broken holomorphic Jacobian. Right: optimal recomputation ratio $p(m, s)\/m$ against slot count $s$ for $m = 10 thin 000$ steps, highlighting the logarithmic knee at $s = ceil(log_2 m) = 14$.]) <fig-tut_solver>

#animation("tut_solver_anim",placement:none,width:98%,caption:[Four stages of the $64$-step, $4$-slot Griewank–Walther binomial checkpointing sweep on the focusing discrete NLS lattice, showing forward envelope recomputation and backward adjoint sensitivity propagation (animated on the online tutorial page).]) <fig-tut_solver_anim>

Step 5 sweeps the $10 thin 000$-step memory–time Pareto frontier (see #cite(<Griewank2003>,supplement:[pp. 351, 358])) and validates the standardized interchange layouts (@schema, with `.vtu` cell identifiers following #cite(<Schroeder2000>,supplement:[p. 25])). Before shipping a solver, verify pairing and a finite-difference V-curve before trusting checkpointed gradients, qualify all extensions with `WaterWaveBase.` and record schema versions and units in exported files.

#example("tut_solver-5")

== Tutorial 4: Running fast in single precision safely <tutorial-precision>

Running a $500 thin 000$-cell grid in `Float32` saves bandwidth, yet $u("Float32")\/u("Float64") = 2^(29) = 536 thin 870 thin 912$ means naive single-precision sums drift rapidly (@roundoff and #cite(<Higham2002>,supplement:[pp. 37–38, 63–64])). Step 1 measures a $4.04 × 10^(-4)$ relative drift in a `Float32` energy sum (already triggering `:warn` in #name("assess_precision")), which #name("accumulator_precision") eliminates cleanly, matching the mixed-precision mitigation strategy of #cite(<Klower2020>,supplement:[pp. 1, 12–15]).

#example("tut_precision-1")

Step 2 monitors a `Float32` #name("PeriodicBoxDomain") with #name("spectral_tail_ratio") (@spectral-tail) and promotes it without mutation via #name("escalate_precision") once steepening pushes the upper-third tail energy past $0.01$.

#example("tut_precision-2")

#animation("tut_precision_anim",placement:none,width:98%,caption:[Four stages of spectral steepening as the decay parameter falls from $0.25$ to $0.04$: once the shaded upper-third spectral tail exceeds $1$ per cent, automatic escalation promotes `Float32` to `Float64` without mutating the original domain (animated on the online tutorial page).]) <fig-tut_precision_anim>

Step 3 solves an ill-conditioned $2 × 2$ linear system across $κ = 400$, $4 × 10^4$ and $4 × 10^6$ beside #name("conditioning_error_bound") (@conditioning and #cite(<Higham2002>,supplement:[pp. 120–121, Thm. 7.2])), then verifies that $κ = 10^(13)$ requires $58$ significand bits and jumps directly from `Float32` to `BigFloat`.

#example("tut_precision-3")

#drawing("tut_precision",placement:none,width:98%,caption:[Left: relative error of summing `Float32` wave energies over up to one million grid points in `Float32` versus a widened `Float64` accumulator, alongside the linear $N u("Float32")$ guide and $10^(-4)$ warning line. Right: measured forward error of an ill-conditioned $2 × 2$ solve in `Float32` and `Float64` beside the Higham envelope and the escalation cliffs at $κ = 838.8$ and $κ = 4.50 × 10^(11)$.]) <fig-tut_precision>

Step 4 extends `WaterWaveBase.escalate_precision` on a custom solver pair and runs calm, steep and ill-conditioned stages through `Float32`, `Float64` and `BigFloat`, confirming that `mode = :warn` returns `:warn` without promoting (@escalation-policy and @ladder-termination).

#example("tut_precision-4")

#drawing("tut_precision_ladder",placement:none,width:98%,caption:[Left: required significand bits against condition number showing the `Float32` and `Float64` ceilings and the $58$-bit jump at $κ = 10^(13)$. Right: active scalar precision across calm, steep, and ill-conditioned stages under automatic escalation, warning-only mode, and a GPU-only ladder.]) <fig-tut_precision_ladder>

Step 5 tests a GPU-only ladder `(Float32, Float64)` at $κ = 10^(13)$ (verifying `:exhausted`), confirms that #name("escalate_precision") refuses precision narrowing with `ArgumentError`, and promotes #name("BoundedBasinDomain") and #name("CoastalGridDomain"). In production runs, widen clocks and global invariants with #name("accumulator_precision"), calibrate `backward_factor` (see #cite(<Higham2002>,supplement:[pp. 120–121])), check `:exhausted` before trusting high-$κ$ solves and store perturbation elevation rather than total depth over deep water (see #cite(<Klower2020>,supplement:[pp. 12–15])).

#example("tut_precision-5")

#pagebreak(weak:true)
== Tutorial 5: When should a solver start dissipating energy? <tutorial-breaking>

A slope can signal breaking before the rise rate does. Decide when to start the clock and swap detectors in one solver. Run the five steps together. Both records use metres and seconds.

*Step 1. Catch a focusing crest.* Compare water speed $u_x = 4$ and crest speed $c_x = 4 - 0.65 t$ in one frame (@breaking-crest and #cite(<Banner2014>)). One second before equality, $4\/4.65 approx 0.860$ exceeds the midpoint $0.855$ of the deep and intermediate water band in #cite(<Barthelemy2018>,supplement:[pp. 475–476 and 483]). Predict the first flagged sample.

#example("tut_breaking-1")

The lead is a fifth of this five-second period. Speed equality alone cannot prove overturning. Excess pressure $p$ and energy per volume $E$ in Pa give $1 + p\/E = 1.1$. Transverse motion changes only the norm.

#drawing("tut_breaking",placement:none,width:81%,caption:[The crest flag leads speed equality by one second. On the beach the rise passes the Breaking Celerity Index (BCI) for a current of $+0.6$ m/s but stays below it for $-0.6$ m/s.]) <fig-tut_breaking>

#pagebreak(weak:true)
*Step 2. Reverse the current on a shoaling beach.* Prescribe a pulse with centre $X$, speed $c = X'$, amplitude $A$ and width $w$ over a slope. With $q = (x-X)\/w$, let
$ η = A exp(-q^2\/2), quad d = 2.3 - x\/10, quad H = d + η. $
At fixed $x$, differentiation gives $q_t = -(c + q w')\/w$ and $η_t = exp(-q^2\/2)(A' - A q q_t)$. The descending slope $-η_x = q η \/ w$ is largest at $q = 1$ because the derivative of $q exp(-q^2\/2)$ changes sign there. Only now substitute $x = X + w$. With $A' = 0.1$ and $w' = -0.18$, the rise is $exp(-1\/2)(0.1 + A(c - 0.18)\/w)$. Differentiating along the moving point would miss most of it.

Here $d$ is still-water depth and $H$ total depth. The code uses `ref` for the reference velocity $u_α$ and `u` for the horizontal particle speed at the crest. The index of #cite(<DAlessandro2008>,supplement:[pp. 1177–1178]) uses $H$ in $"BCI" = (sqrt(g H)-u_α)\/1.47$ and $d$ in $tan φ_b = "BCI"\/sqrt(g d)$ (@breaking-bci). Reversing the reference velocity raises the threshold by $1.2\/1.47$ m/s for the same wave.

#example("tut_breaking-2")

#pagebreak(weak:true)
*Step 3. Start the clock only after detection.* Every rise falls short of the fresh threshold $0.65 sqrt(g H)$. The slope first reaches $0.35$ at $1.55$ s. Start the clock there. At fixed depth the coefficient $γ$ falls linearly toward $0.15$ over $5 sqrt(H\/g)$. Each sample uses its current total depth in place of the still-water depth of #cite(<Kennedy2000>,supplement:[p. 40]). Both tests count equality. Pass $abs(η_t)$ to recover the two-sided convention of #cite(<Kazolea2018a>,supplement:[p. 20]) and #cite(<Kazolea2024>,supplement:[§2.4]) in place of the signed rise (@breaking-age).

#example("tut_breaking-3")

After grouping adjacent flagged cells, #name("zone_froude") compares the largest and smallest total depths (@breaking-froude). For a possible turbulent roller, retain the stronger of two example zones when $"Fr" gt.eq.slant 1.3$ and set aside the weak, nearly uniform front. This cutoff is a solver choice. The optional `froude_onset` adds a trigger and cannot veto a flag.

#drawing("tut_breaking_criteria",placement:none,width:98%,caption:[The falling limit meets the scaled rise after the slope starts the clock. The bars mark the active samples. The tracked rate joins at $2.60$ s, followed by the crest ratio at $3.35$ s and the following-current BCI at $3.75$ s.]) <fig-tut_breaking_criteria>

#pagebreak(weak:true)
*Read the moving front.* The animation assigns the crest a particle speed of $2$ m/s. Each forward cell uses its own slope and signed rise, with one clock shared across the front. The prescribed pulse compares the tests under controlled inputs. It does not solve the free-surface equations or validate a deep-water threshold on a sloping bed.

#animation("tut_breaking_anim",placement:none,width:98%,caption:[The circle marks the crest and the square the steepest front point. The red segment marks active cells. The four frames show the initial profile, the first slope flag, the first tracked rate flag and the final sample. The online animation traces the crest ratio, rise divided by the following-current BCI and the ageing rate coefficient.]) <fig-tut_breaking_anim>

*Why is the middle ratio still below one?* At $2.60$ s the rise is about $0.69$ times the BCI, so the BCI test still fails. The rate test compares $η_t \/ sqrt(g H)$ with $γ$ instead. Its falling limit has just met the scaled rise. The two flags refer to the same observation and answer different questions.

The clock belongs to the tracked front. Cells that enter it share its age. In this record the slope stays high until the final frame. A solver decides when a front ends and starts a new clock for its successor. The last step tests that reset.

*Check the moving section with a fixed gauge.* Hold $x$ fixed at the current value of $X + w$ and take the difference of the elevations at $t + h$ and $t - h$, divided by $2 h$. Repeat at the next station. Taking the difference between the two moving squares would give only $A' exp(-1\/2)$.

#pagebreak(weak:true)
*Step 4. Swap detectors in one solver.* Wrap an #name("AbstractBreakingCriterion") in an #name("AbstractBreakingModel"). The query #name("breaking_model") returns the closure and #name("breaking_criterion") retrieves its rule. The method for #name("breaking_onset") selects the inputs by dispatch. To compare first detections, start each sample at age zero. For continuation the solver passes `age` through `options`.

#example("tut_breaking-4")

All three precisions agree. Sample $i$ occurs at $(i - 1)\/20$ seconds. The loss of one per cent at a flagged sample is a test of the connection. A physical closure must supply its own dissipation law (@breaking-closure).

#pagebreak(weak:true)
*Step 5. Reject bad data and check a field.* At unit gravity and depth, a slope of $0.2$ leaves only the rate test. A rise of $0.4$ sustains the old front, $0.1$ fails and $0.4$ cannot start a fresh front. Then reject four bad inputs. Each row samples one time on the moving transect. The columns reverse the reference current.

#example("tut_breaking-5")

Before enabling breaking in a solver, check four things. First, match units, velocity frames and the sign of the rate. Second, exclude dry cells and distinguish total from still-water depth. Third, check the equality rules and reset the age for each new front. Fourth, compare scalar and field masks and check the energy removed by the chosen closure independently.

Use the $81$ rows of `tut_breaking.csv` to find the first disagreement. A late first flag changes every later age.
