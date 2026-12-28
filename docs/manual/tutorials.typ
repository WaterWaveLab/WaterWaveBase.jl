// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Guided tutorials <tutorials>

The four tutorials in this chapter walk through complete scientific and computational decisions using `WaterWaveBase` alone. Each tutorial begins with a hand-checkable prediction, confronts intuition with exact computation, breaks one realistic assumption so that a guardrail catches it, recovers cleanly and closes with a boundary check and real-record checklist. Every program matches its online page line for line and runs inside one shared Julia session.

== Tutorial 1: Shoaling a swell from ocean to beach <tutorial-shoaling>

A coastal buoy in $200$ m of seawater records a $12$ s swell travelling shoreward across $40$ m, $15$ m and $2$ m depths. In deep water, linear theory predicts $λ_∞ = g T^2\/(2 π) approx 224.8$ m, $c_∞ approx 18.73$ m\/s and $c_(g,∞) = c_∞\/2 approx 9.37$ m\/s (@linear and @bracket). Step 1 builds a spherical #name("CoastalGridDomain") and inverts the buoy record.

#example("tut_shoaling-1")

Step 2 sweeps fixed frequency shoreward. Although the crest speed falls monotonically, the packet speed rises by nearly twenty per cent at $40$ m depth before slowing in shallow water (@bounds), while the naive shallow estimate $T sqrt(g d)$ misses the $15$ m wavelength by $7.5$ per cent.

#example("tut_shoaling-2")

#drawing("tut_shoaling",placement:none,width:98%,caption:[Left: crest speed $c$, packet speed $c_g$ and shallow-water speed $sqrt(g d)$ of a $12$ s swell shoaling from $250$ m to $1$ m depth, showing the intermediate-water group-speed peak near $40$ m. Right: relative wavelength errors of shallow-water and deep-water approximations across the shelf, with the shaded $plus.minus 5$ per cent accuracy band.]) <fig-tut_shoaling>

Step 3 tests a $1$ cm laboratory ripple on $5$ cm of fresh water (@minima). Omitting `density` with nonzero `surface_tension` triggers `ArgumentError`, while mistakenly passing `density = 1.0` with SI surface tension inflates $σ\/ρ$ by $1000$ and multiplies $ω$ by $27.3$.

#example("tut_shoaling-3")

Step 4 rescales to dimensionless solver units with length scale $L_0 = d$, speed scale $U_0 = sqrt(g d)$ and inverse Bond number $B = σ\/(ρ U_0^2 L_0)$ (@scales and @input-scale), reproducing the SI group speed to machine precision.

#example("tut_shoaling-4")

Step 5 verifies the $k = 0$ limits and round-trip inversion of #name("wavenumber") across `Float32`, `Float64` and `BigFloat`. For real records, keep all physical constants in one consistent unit system, convert spherical degrees to metres before computing wavenumbers, pass `density` whenever `surface_tension > 0` and inspect $c_g\/c$ on intermediate shelves.

#example("tut_shoaling-5")

== Tutorial 2: Choosing a model for a realistic sea <tutorial-regime>

A coastal buoy in $d = 10$ m depth records a wind sea with peak period $T_p = 7$ s and significant wave height $H_s = 1.6$ m. At the peak alone ($k_p d approx 1.05$), the Serre–Green–Naghdi equations sit inside their one-per-cent speed-error bound (@limits-table). Step 1 verifies that peak-only estimate (@regime and @errors-grow).

#example("tut_regime-1")

Step 2 builds an $80$-mode discrete Pierson–Moskowitz spectrum over $[0.5 ω_p, 4 ω_p]$ and submits it to #name("check_regime") for `:serre` (@refuse and @shares). Strict mode raises #name("RegimeValidityError") because $11.7$ per cent of total variance travels with more than $10$ per cent speed error, recommending `:improved_serre`.

#example("tut_regime-2")

Step 3 compares all five built-in models and confirms that `:improved_serre` passes strict mode cleanly with $2.8$ per cent refusal share.

#example("tut_regime-3")

#drawing("tut_regime",placement:none,width:98%,caption:[Left: $80$-mode $7$ s Pierson–Moskowitz variance spectrum in $10$ m water shaded by Serre–Green–Naghdi speed error across the full band up to $k d approx 13.1$, showing the peak inside the safe band while $11.7$ per cent of variance lies in the refused tail. Right: warning and refusal variance shares across all five built-in models and custom BBM against the $10$ per cent threshold.]) <fig-tut_regime>

Step 4 passes a custom BBM dispersion error function ($c\/c_0 = 1\/(1 + (k d)^2\/6)$, giving $26.9$ per cent refusal and $63.5$ per cent warning) directly into #name("check_regime"), checks Miche's limiting wave height (@height) and contrasts #name("ParametricSurface") on #name("BoundedBasinDomain") with #name("OverturningSurfaceError") on folded graphs.

#example("tut_regime-4")

Step 5 checks exact invariance under a large $k = 0$ mean offset and shows that a bimodal swell-plus-chop sea causes `:improved_serre` to refuse and advise full-depth equations. For real coastal spectra, test the full variance distribution rather than $T_p$ alone, check Ursell and Miche limits separately and log the named tuple from #name("check_regime").

#example("tut_regime-5")

== Tutorial 3: Building a symmetric, differentiable solver <tutorial-solver>

Consider a $16$-site periodic focusing wave-envelope lattice $dif u_j\/dif t = i[(u_(j+1) - 2 u_j + u_(j-1))\/h^2 + γ |u_j|^2 u_j]$. Step 1 wraps it in #name("AbstractWaveProblem"), #name("AbstractWaveState") and #name("EnvelopeSurface"), declares #name("PhaseRotation"), #name("SpatialReflection") and #name("TimeReversal"), and checks equivariance (@solver and @symmetries).

#example("tut_solver-1")

Step 2 implements the real-linear Fréchet derivative #name("jacobian_action") and exact real-paired #name("adjoint_action") under $chevron.l a, b chevron.r_RR = "Re" sum overline(a)_j b_j$, verifying both Goldstone equivariance (@goldstone) and adjoint pairing (@operators) to $10^(-14)$.

#example("tut_solver-2")

Step 3 demonstrates how treating $|u|^2 u$ as holomorphic breaks both inner-product pairing and Goldstone equivariance at order one, and verifies that unimplemented verbs raise #name("NotImplementedError").

#example("tut_solver-3")

Step 4 implements #name("taylor_jet") through cubic order, checks bilinear polarization (@polarization) and uses #name("CheckpointingPlan")`(64, 4)` with #name("checkpoint_schedule") (@binomial-optimal) on an explicit Euler step (used solely as a simple discrete propagator for the gradient check, while the semidiscrete lattice conserves energy) to compute the exact $64$-step gradient in only $4$ stored slots ($200$ unrecorded forward steps), agreeing with central finite differences below $10^(-9)$.

#example("tut_solver-4")

#drawing("tut_solver",placement:none,width:98%,caption:[Left: finite-difference verification V-curve for the $64$-step $4$-slot checkpointed adjoint, separating the exact real-paired adjoint from a broken holomorphic Jacobian. Right: optimal recomputation ratio $p(m, s)\/m$ against slot count $s$ for $m = 10 thin 000$ steps, highlighting the logarithmic knee at $s = ceil(log_2 m) = 14$.]) <fig-tut_solver>

Step 5 sweeps the $10 thin 000$-step memory–time Pareto frontier and validates the standardized interchange layouts (@schema). Before shipping a solver, verify pairing and a finite-difference V-curve before trusting checkpointed gradients, qualify all extensions with `WaterWaveBase.` and record schema versions and units in exported files.

#example("tut_solver-5")

== Tutorial 4: Running fast in single precision safely <tutorial-precision>

Running a $500 thin 000$-cell grid in `Float32` saves bandwidth, yet $u("Float32")\/u("Float64") = 2^(29) = 536 thin 870 thin 912$ means naive single-precision sums drift rapidly (@roundoff). Step 1 measures a $4.04 × 10^(-4)$ relative drift in a `Float32` energy sum (already triggering `:warn` in #name("assess_precision")), which #name("accumulator_precision") eliminates cleanly.

#example("tut_precision-1")

Step 2 monitors a `Float32` #name("PeriodicBoxDomain") with #name("spectral_tail_ratio") (@spectral-tail) and promotes it without mutation via #name("escalate_precision") once steepening pushes the upper-third tail energy past $0.01$.

#example("tut_precision-2")

Step 3 solves an ill-conditioned $2 × 2$ linear system across $κ = 400$, $4 × 10^4$ and $4 × 10^6$ beside #name("conditioning_error_bound") (@conditioning), then verifies that $κ = 10^(13)$ requires $58$ significand bits and jumps directly from `Float32` to `BigFloat`.

#example("tut_precision-3")

#drawing("tut_precision",placement:none,width:98%,caption:[Left: relative error of summing `Float32` wave energies over up to one million grid points in `Float32` versus a widened `Float64` accumulator, alongside the linear $N u("Float32")$ guide and $10^(-4)$ warning line. Right: measured forward error of an ill-conditioned $2 × 2$ solve in `Float32` and `Float64` beside the Higham envelope and the escalation cliffs at $κ = 838.8$ and $κ = 4.50 × 10^(11)$.]) <fig-tut_precision>

Step 4 extends `WaterWaveBase.escalate_precision` on a custom solver pair and runs calm, steep and ill-conditioned stages through `Float32`, `Float64` and `BigFloat`, confirming that `mode = :warn` returns `:warn` without promoting (@escalation-policy and @ladder-termination).

#example("tut_precision-4")

Step 5 tests a GPU-only ladder `(Float32, Float64)` at $κ = 10^(13)$ (verifying `:exhausted`), confirms that #name("escalate_precision") refuses precision narrowing with `ArgumentError`, and promotes #name("BoundedBasinDomain") and #name("CoastalGridDomain"). In production runs, widen clocks and global invariants with #name("accumulator_precision"), calibrate `backward_factor`, check `:exhausted` before trusting high-$κ$ solves and store perturbation elevation rather than total depth over deep water.

#example("tut_precision-5")
