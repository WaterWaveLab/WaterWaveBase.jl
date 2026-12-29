<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Read the surface

Recover the bed elevation and the total depth from a wave measured relative to still water. Measure elevation η upwards from zero and depth d(x, y, t) downwards. The bed is at `z = −d` and the total depth is `H = d + η`. A rise of the bed decreases d.

[The depth and elevation use the same datum. At a trough the elevation is negative.](@drawing:geometry)

[depth](@example)

## Ask for the right field

Call [`domain`](@ref) for geometry and [`bathymetry`](@ref) for depth. For a moving bed, specify the instant of the depth measurement. For example, a solver can implement `bathymetry(problem, x, y, t)` with time as its last argument. Agree on that convention before exchanging fields. On a graph, [`surface_elevation`](@ref) returns η and [`surface_potential`](@ref) returns the trace ψ of the fluid potential Φ. The horizontal gradient of ψ includes the change of height. For the fluid velocity ask for [`subsurface_velocity`](@ref) at interior points. For velocity, acceleration and dynamic pressure together see the uniform current in [`subsurface_kinematics`](@ref).

On the grid of a rectangle x runs along the first axis of an array and y along the second, so that `size(η) == domain(problem).sizes`. Return the two components of [`momentum`](@ref) as a pair.

For a folded surface read [`surface_nodes`](@ref) in order along the curve. A question for the elevation that has several answers should throw [`OverturningSurfaceError`](@ref). An envelope needs its carrier, phase and reconstruction rule before it gives an elevation, as in the nonlinear Schrödinger modulation equations of [Zakharov1968](@cite), p. 192, and [Hasimoto1972](@cite), p. 807.

## Compare fluxes

The outward unit normal gives [`normal_velocity`](@ref). On a graph multiply this by `√(1 + |∇η|²)` to obtain [`dirichlet_neumann`](@ref), the flux per horizontal area. It equals `η_t` on a material surface. The usual linear operator `G(η)` on the canonical surface potential `ψ` assumes an impermeable fixed bed, see [Zakharov1968](@cite), p. 190, [Craig1993](@cite), pp. 74–75, Eqs. (2.4)–(2.5), and [Lannes2013](@cite), pp. 4–5, Eqs. (1.1)–(1.4). A moving bed contributes its own forcing. See [trace](@manual).

## Which velocity does the trace give?

Let `U` be the velocity of the fluid at the surface, with the horizontal part `V` and the upward part `W`, and `n` the outward unit normal. Write `J² = 1 + |∇η|²` and `Gψ = J U·n`. Solve `∇ψ = V + W∇η` and `Gψ = W − V·∇η` to obtain `W = (Gψ + ∇η·∇ψ)/J²` and `V = ∇ψ − W∇η`. In a vertical section with `ηₓ = 3/4`, `ψₓ = 5/2` and the normal speed `U·n = 1` this gives `J = 5/4`, `W = 2` and `V = 1`. At that slope `ηₓₓ = −125/64` gives the curvature `κ = ηₓₓ/J³ = −1`. With the surface tension `σ` in N/m and lengths in metres the pressure in the water exceeds the applied pressure by `−σκ`, here by 0.0728 Pa for water in air. Both checks assume a smooth graph. See [velocity](@manual) and [surface](@manual).

## Compare integrals

On a fixed impermeable bed with periodic sides or fixed impermeable walls, both [`volume`](@ref) and [`excess_volume`](@ref) are constant. In deep water the first is infinite. At a moving bed the second can change even in a sealed tank. For an unforced potential flow, [`energy`](@ref) gives the canonical Hamiltonian including surface energy when tension is present, see [Zakharov1968](@cite), p. 190, Eq. (1.6), and [Lannes2013](@cite), p. 5. A wall or a sloping bed can take horizontal [`momentum`](@ref) from the water. See [balances](@manual) for the boundary assumptions.

For a potential flow without a current over a flat bed the momentum along a periodic direction x is `P = ρ ∫ η ψₓ dX = −ρ ∫ ψ ηₓ dX`, with `X` the horizontal coordinates. A small wave `η = a cos(kx − ωt)` with positive `k` and `ω` travels towards positive x and has positive momentum, its energy divided by its phase speed `ω/k`. See [momentum-law](@manual) for the proof.

## Read a periodic field

The coefficient of mode j is entry `j+1` for nonnegative j in the stored band. Use `ifft(N .* a)` to recover the field. This direct sum checks the signs without a transform package.

[modes](@example)

On an even real grid double only the interior half-spectrum weights. The mean and the last mode occur once. Set the last multiplier to zero for an odd derivative.

Over a rectangle divide `fft(u)` by `length(u)`, the number of all points. The wavenumbers follow the axes of the grid. The half spectrum then contains every coefficient with `k_x = 0`, so all of them count once, and on an even grid so do those with the last `k_x`.
