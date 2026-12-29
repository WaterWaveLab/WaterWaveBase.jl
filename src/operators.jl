# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    residual(problem, state; kwargs...)

Return the operator value `F(u)` for `problem` at `state`. For a time-dependent
equation `∂u/∂t = F(u)` this is the instantaneous time derivative (in state
units per second); for a steady or boundary-value problem `F(u) = 0` it is the
algebraic residual. Define this method without mutating `state`. Passing an
unsupported keyword argument falls back to [`NotImplementedError`](@ref).

```jldoctest
using WaterWaveBase
struct Cubic end
WaterWaveBase.residual(::Cubic, u) = u^3 - u
residual(Cubic(), 2.0)

# output
6.0
```
"""
residual(problem, state; kwargs...) = throw(NotImplementedError(:residual, typeof(problem)))

"""
    jacobian_action(problem, state, tangent; kwargs...)

Return the directional Fréchet derivative `J(u) v = d/dε F(u + ε v)` evaluated
at `ε = 0` for [`residual`](@ref) at `state` along `tangent`, without forming a
matrix or mutating `state` or `tangent`. For equivariant problems the
linearisation obeys Goldstone equivariance `J(u) T u = T F(u)`, see
[Beyn et al. (2014)](@cite:Beyn2014a), pp. 114–115. When `tangent` carries the
same units as `state`, the result carries the same units as `residual`. Passing
an unsupported keyword argument falls back to [`NotImplementedError`](@ref).

```jldoctest
using WaterWaveBase
struct Cubic end
WaterWaveBase.jacobian_action(::Cubic, u, v) = (3u^2 - 1) * v
jacobian_action(Cubic(), 2.0, 0.5)

# output
5.5
```
"""
jacobian_action(problem, state, tangent; kwargs...) =
    throw(NotImplementedError(:jacobian_action, typeof(problem)))

"""
    adjoint_action(problem, state, cotangent; kwargs...)

Return the adjoint Jacobian action `J(u)* w` at `state` applied to `cotangent`,
without forming a matrix or mutating its inputs. The adjoint is defined with
respect to the solver's declared inner product `⟨·, ·⟩` by the pairing identity
`⟨jacobian_action(problem, state, v), w⟩ = ⟨v, adjoint_action(problem, state, w)⟩`
for every tangent `v` and cotangent `w`, supporting reverse-mode sensitivity
propagation as in [Griewank (2003)](@cite:Griewank2003), pp. 350–359. Passing
an unsupported keyword argument falls back to [`NotImplementedError`](@ref).

```jldoctest
using WaterWaveBase
struct Skew end
WaterWaveBase.jacobian_action(::Skew, _, v) = (-v[2], v[1])
WaterWaveBase.adjoint_action(::Skew, _, w) = (w[2], -w[1])
v, w = (3.0, -1.0), (2.0, 5.0)
sum(jacobian_action(Skew(), nothing, v) .* w) == sum(v .* adjoint_action(Skew(), nothing, w))

# output
true
```
"""
adjoint_action(problem, state, cotangent; kwargs...) =
    throw(NotImplementedError(:adjoint_action, typeof(problem)))

"""
    taylor_jet(problem, state, direction, order; kwargs...)
    taylor_jet(problem, series; kwargs...)

Return the Taylor coefficients `(F₀, F₁, …, F_p)` of [`residual`](@ref) along
a straight ray `u + ε v` up to `order = p ⩾ 0`, or along a truncated power
series `U(ε) = U₀ + ε U₁ + ⋯ + ε^p U_p` given as `series = (U₀, …, U_p)`, as
used in asymptotic numerical path following, see
[Najah et al. (1998)](@cite:Najah1998), pp. 31–33.
Along a ray the `k`-th coefficient satisfies `F_k = (1/k!) D^k F(u)[v, …, v]`,
so `F₀ = residual(problem, u)`, `F₁ = jacobian_action(problem, u, v)` and
`D^k F(u)[v, …, v] = k! F_k`. Passing an unsupported keyword argument falls back
to [`NotImplementedError`](@ref).

```jldoctest
using WaterWaveBase
struct Cubic end
function WaterWaveBase.taylor_jet(::Cubic, u, v, order)
    all_terms = (u^3 - u, (3u^2 - 1) * v, 3u * v^2, v^3)
    return ntuple(k -> k <= 4 ? all_terms[k] : zero(u), order + 1)
end
taylor_jet(Cubic(), 2.0, 0.5, 3)

# output
(6.0, 5.5, 1.5, 0.125)
```
"""
taylor_jet(problem, series; kwargs...) = throw(NotImplementedError(:taylor_jet, typeof(problem)))
function taylor_jet(problem, state, direction, order; kwargs...)
    order isa Integer && !(order isa Bool) ||
        throw(ArgumentError(lazy"Got order = $order. Give a whole number ⩾ 0."))
    whole_number("order", order, 0)
    throw(NotImplementedError(:taylor_jet, typeof(problem)))
end
