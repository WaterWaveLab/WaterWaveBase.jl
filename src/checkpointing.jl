# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    binomial_capacity(checkpoints, repetitions)

Return the binomial capacity `β(s, t) = C(s + t, s)`, the largest number of
time steps that an optimal reverse-adjoint schedule can reverse using at most
`s = checkpoints` stored states and at most `t = repetitions` extra forward
evaluations per step, see [Griewank and Walther (2000)](@cite:Griewank2000),
pp. 19–35, and [Griewank (2003)](@cite:Griewank2003), pp. 350–359. Return `0`
whenever `checkpoints < 0` or `repetitions < 0`. Arithmetic uses the promoted
integer type of the inputs (widening `Bool` to `Int`); pass `Int` or `BigInt`
when narrower types such as `Int8` would overflow.

```jldoctest
using WaterWaveBase
binomial_capacity(3, 2), binomial_capacity(10, 10)

# output
(10, 184756)
```
"""
function binomial_capacity(checkpoints::Integer, repetitions::Integer)
    T0 = promote_type(typeof(checkpoints), typeof(repetitions))
    T = T0 === Bool ? Int : T0
    (checkpoints < 0 || repetitions < 0) && return zero(T)
    s, t = T(checkpoints), T(repetitions)
    (iszero(s) || iszero(t)) && return one(T)
    s == 1 && return Base.Checked.checked_add(t, one(T))
    t == 1 && return Base.Checked.checked_add(s, one(T))
    return binomial(Base.Checked.checked_add(s, t), s)
end

# Evaluate β(s, t) in Int128, returning typemax(Int128) on saturation for monotone search.
@inline function beta_sat(s::Int, t::Int)::Int128
    (s < 0 || t < 0) && return Int128(0)
    (s == 0 || t == 0) && return Int128(1)
    s == 1 && return Int128(t) + Int128(1)
    t == 1 && return Int128(s) + Int128(1)
    k = min(s, t)
    n = Int128(s) + Int128(t)
    val = Int128(1)
    lim = typemax(Int128)
    @inbounds for j in 1:k
        num = n - Int128(k - j)
        g = gcd(val, Int128(j))
        q = div(val, g)
        r = div(Int128(j), g)
        num_r = div(num, r)
        q > div(lim, num_r) && return lim
        val = q * num_r
    end
    return val
end

# Exact β(s, t) in Int128 for inputs guaranteed not to overflow Int128.
@inline function beta_exact(s::Int, t::Int)::Int128
    (s < 0 || t < 0) && return Int128(0)
    (s == 0 || t == 0) && return Int128(1)
    s == 1 && return Int128(t) + Int128(1)
    t == 1 && return Int128(s) + Int128(1)
    k = min(s, t)
    n = Int128(s) + Int128(t)
    val = Int128(1)
    @inbounds for j in 1:k
        num = n - Int128(k - j)
        g = gcd(val, Int128(j))
        val = div(val, g) * div(num, div(Int128(j), g))
    end
    return val
end

# Find the unique nonnegative integer t satisfying β(s, t - 1) < m <= β(s, t).
function optimal_repetitions(m::Int, s::Int)::Int
    m >= 1 || throw(ArgumentError(lazy"Got m = $m. Give steps ⩾ 1."))
    m == 1 && return 0
    s >= 1 || throw(ArgumentError(lazy"Got s = $s. Reversing $m steps requires checkpoints ⩾ 1."))
    s >= m - 1 && return 1
    s == 1 && return m - 1
    if s == 2
        # β(2, t) = (t + 2)(t + 1)/2 >= m
        t = Int(isqrt(Int128(2) * Int128(m))) - 1
        t < 1 && (t = 1)
        while beta_exact(2, t) < m
            t += 1
        end
        while t > 1 && beta_exact(2, t - 1) >= m
            t -= 1
        end
        return t
    end
    lo = 1
    hi = 2
    while beta_sat(s, hi) < m
        lo = hi
        hi = hi <= div(typemax(Int), 2) ? 2 * hi : typemax(Int)
    end
    while lo + 1 < hi
        mid = lo + ((hi - lo) >> 1)
        if beta_sat(s, mid) < m
            lo = mid
        else
            hi = mid
        end
    end
    return hi
end

"""
    CheckpointingPlan(steps, checkpoints)

Compute the exact optimal binomial checkpointing metadata of
[Griewank and Walther (2000)](@cite:Griewank2000), pp. 25–34, and
[Griewank (2003)](@cite:Griewank2003), p. 353, Lemma 4.1, for reversing
`steps ⩾ 1` forward steps using at most `checkpoints` stored state slots
(`checkpoints ⩾ 1` whenever `steps ⩾ 2`, and `checkpoints ⩾ 0` when
`steps == 1`). The fields are `steps`, `checkpoints`, `repetitions` (the unique
`t` with `β(s, t − 1) < steps ⩽ β(s, t)`), `forward_steps` (the minimal count
`p(steps, checkpoints)` of extra unrecorded forward steps), `writes` (the
minimal count of checkpoint saves among schedules achieving `forward_steps`,
with `0` when `steps == 1`) and `reads` (the count `steps − 1` of checkpoint
restores). Build the explicit sequence of actions with
[`checkpoint_schedule`](@ref).

```jldoctest
using WaterWaveBase
plan = CheckpointingPlan(10, 3)
(plan.repetitions, plan.forward_steps, plan.writes, plan.reads)

# output
(2, 15, 6, 9)
```
"""
struct CheckpointingPlan
    steps::Int
    checkpoints::Int
    repetitions::Int
    forward_steps::Int
    writes::Int
    reads::Int

    function CheckpointingPlan(steps::Integer, checkpoints::Integer)
        m = whole_number("steps", steps, 1)
        s = whole_number("checkpoints", checkpoints, m == 1 ? 0 : 1)
        if m == 1
            return new(1, s, 0, 0, 0, 0)
        end
        if s >= m - 1
            return new(m, s, 1, m - 1, m - 1, m - 1)
        end
        t = optimal_repetitions(m, s)
        # Proposition 1 of Griewank and Walther (2000): p(m, s) = t * m - β(s + 1, t - 1).
        p128 = Int128(t) * Int128(m) - beta_exact(s + 1, t - 1)
        p128 <= Int128(typemax(Int)) || throw(ArgumentError(
            lazy"Got steps = $m with checkpoints = $s: the minimal forward-step count $p128 exceeds typemax(Int). Increase checkpoints."))
        # Proposition 2 of Griewank and Walther (2000): minimal checkpoint writes q(m, s)
        # among schedules achieving p(m, s).
        b_s = beta_exact(s, t - 1)
        b_sm1 = beta_exact(s - 1, t - 1)
        q128 = Int128(m) <= b_s + b_sm1 ? b_sm1 : Int128(m) - b_s
        return new(m, s, t, Int(p128), Int(q128), m - 1)
    end
end

"""
    CheckpointAction(kind, step, target, slot)

Represent one operation in a binomial checkpointing schedule returned by
[`checkpoint_schedule`](@ref). The symbol `kind` is one of `:advance` (advance
forward without recording from `step` to `target > step`, `slot == 0`),
`:store` (save the state at `step` into `1`-based checkpoint `slot`,
`target == step`), `:restore` (reload the state at `step` from `slot`,
`target == step`) or `:reverse` (perform one recorded forward step from `step`
to `target == step + 1` followed by its adjoint reverse step, `slot == 0`).

```jldoctest
using WaterWaveBase
a = CheckpointAction(:advance, 0, 4, 0)
a.kind, a.target - a.step

# output
(:advance, 4)
```
"""
struct CheckpointAction
    kind::Symbol
    step::Int
    target::Int
    slot::Int

    function CheckpointAction(kind::Symbol, step::Integer, target::Integer, slot::Integer)
        kind in (:advance, :store, :restore, :reverse) || throw(ArgumentError(
            lazy"Got kind = :$kind. Choose :advance, :store, :restore or :reverse."))
        st = whole_number("step", step, 0)
        tg = whole_number("target", target, 0)
        sl = whole_number("slot", slot, 0)
        if kind === :advance
            tg > st || throw(ArgumentError(lazy"An :advance action requires target > step; got step = $st, target = $tg."))
            sl == 0 || throw(ArgumentError(lazy"An :advance action takes slot = 0; got slot = $sl."))
        elseif kind === :reverse
            st < typemax(Int) && tg == st + 1 ||
                throw(ArgumentError(lazy"A :reverse action requires target == step + 1; got step = $st, target = $tg."))
            sl == 0 || throw(ArgumentError(lazy"A :reverse action takes slot = 0; got slot = $sl."))
        else
            tg == st || throw(ArgumentError(lazy"A :$kind action requires target == step; got step = $st, target = $tg."))
            sl >= 1 || throw(ArgumentError(lazy"A :$kind action requires a positive 1-based slot; got slot = $sl."))
        end
        return new(kind, st, tg, sl)
    end
end

# Optimal split point m̂ for m > 2 and s > 1 (Griewank and Walther 2000, p. 34).
function revolve_split(m::Int, s::Int)::Int
    s >= m - 1 && return 1
    t = optimal_repetitions(m, s)
    m128 = Int128(m)
    if m128 <= beta_exact(s, t - 1) + beta_exact(s - 2, t - 1)
        return Int(beta_exact(s, t - 2))
    elseif m128 >= beta_exact(s, t) - beta_exact(s - 3, t)
        return Int(beta_exact(s, t - 1))
    else
        return Int(m128 - beta_exact(s - 1, t - 1) - beta_exact(s - 2, t - 1))
    end
end

# Emit optimal actions iteratively using an explicit work stack so arbitrarily large
# checkpoint budgets (including s >= m - 1) never overflow the Julia call stack.
# Stack frame encoding:
#   tag == 0 : solve subinterval [lo, hi] with s slots starting at slot_base (stored != 0 means lo is already in slot_base)
#   tag == 1 : emit restore(lo, slot_base)
function emit_revolve!(actions::Vector{CheckpointAction}, n_steps::Int, n_checkpoints::Int)
    stack = NTuple{6, Int}[(0, 0, n_steps, n_checkpoints, 1, 0)]
    while !isempty(stack)
        tag, lo, hi, s, slot_base, stored = pop!(stack)
        if tag == 1
            push!(actions, CheckpointAction(:restore, lo, lo, slot_base))
            continue
        end
        m = hi - lo
        if m == 1
            push!(actions, CheckpointAction(:reverse, lo, lo + 1, 0))
            continue
        end
        if stored == 0
            push!(actions, CheckpointAction(:store, lo, lo, slot_base))
        end
        if s == 1 || m == 2
            for k in (hi - 1):-1:lo
                if k > lo
                    push!(actions, CheckpointAction(:advance, lo, k, 0))
                end
                push!(actions, CheckpointAction(:reverse, k, k + 1, 0))
                if k > lo
                    push!(actions, CheckpointAction(:restore, lo, lo, slot_base))
                end
            end
            continue
        end
        if s >= m - 1
            # Single-pass optimal schedule (t = 1): store lo..hi-2, then reverse hi-1..lo.
            for k in lo:(hi - 2)
                if k > lo
                    push!(actions, CheckpointAction(:store, k, k, slot_base + (k - lo)))
                end
                push!(actions, CheckpointAction(:advance, k, k + 1, 0))
            end
            push!(actions, CheckpointAction(:reverse, hi - 1, hi, 0))
            for k in (hi - 2):-1:lo
                push!(actions, CheckpointAction(:restore, k, k, slot_base + (k - lo)))
                push!(actions, CheckpointAction(:reverse, k, k + 1, 0))
            end
            continue
        end
        mhat = revolve_split(m, s)
        mid = lo + mhat
        push!(actions, CheckpointAction(:advance, lo, mid, 0))
        # LIFO order: execute right subinterval [mid, hi], then restore lo, then left subinterval [lo, mid].
        push!(stack, (0, lo, mid, s, slot_base, 1))
        push!(stack, (1, lo, lo, 0, slot_base, 0))
        push!(stack, (0, mid, hi, s - 1, slot_base + 1, 0))
    end
    return actions
end

"""
    checkpoint_schedule(plan::CheckpointingPlan)
    checkpoint_schedule(steps, checkpoints)

Return the `Vector{CheckpointAction}` realizing the optimal binomial
checkpointing schedule for `plan` (or for `steps` forward steps and
`checkpoints` storage slots), using the Revolve split rule of
[Griewank and Walther (2000)](@cite:Griewank2000), p. 34. The schedule reverses
every step from `steps − 1` down to `0` in strictly descending order while
using at most `checkpoints` simultaneously occupied slots and matching
`plan.forward_steps`, `plan.writes` and `plan.reads` exactly. Materializing the
schedule allocates a vector of length `1` for `steps == 1` and
`3 * steps + writes − 2` for `steps ⩾ 2`.

```jldoctest
using WaterWaveBase
actions = checkpoint_schedule(10, 3)
reverses = [a.step for a in actions if a.kind === :reverse]
reverses == collect(9:-1:0)

# output
true
```
"""
function checkpoint_schedule(plan::CheckpointingPlan)
    n_actions = plan.steps == 1 ? Int128(1) :
        Int128(3) * Int128(plan.steps) + Int128(plan.writes) - Int128(2)
    n_actions <= Int128(typemax(Int)) || throw(ArgumentError(
        lazy"Materializing the schedule for steps = $(plan.steps) requires $n_actions actions, exceeding typemax(Int)."))
    actions = CheckpointAction[]
    sizehint!(actions, Int(n_actions))
    return emit_revolve!(actions, plan.steps, plan.checkpoints)
end

checkpoint_schedule(steps::Integer, checkpoints::Integer) =
    checkpoint_schedule(CheckpointingPlan(steps, checkpoints))
