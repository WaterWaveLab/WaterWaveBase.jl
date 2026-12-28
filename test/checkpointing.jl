# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module CheckpointingTests

using Test, WaterWaveBase
import WaterWaveBase as W

function alloc_bytes(f::F, args::Vararg{Any, N}) where {F, N}
    f(args...)
    return @allocated f(args...)
end

# Execute a schedule on an abstract state-step machine and verify every invariant.
function verify_schedule(plan::CheckpointingPlan)
    actions = checkpoint_schedule(plan)
    slots = fill(-1, plan.checkpoints)
    cur = 0
    fwd = 0
    writes = 0
    reads = 0
    max_slot = 0
    reversed = Int[]
    for a in actions
        if a.kind === :advance
            @test cur == a.step
            @test a.target > a.step
            @test a.slot == 0
            fwd += a.target - a.step
            cur = a.target
        elseif a.kind === :store
            @test cur == a.step
            @test a.target == a.step
            @test 1 <= a.slot <= plan.checkpoints
            slots[a.slot] = cur
            writes += 1
            max_slot = max(max_slot, a.slot)
        elseif a.kind === :restore
            @test a.target == a.step
            @test 1 <= a.slot <= plan.checkpoints
            @test slots[a.slot] == a.step
            cur = slots[a.slot]
            reads += 1
        elseif a.kind === :reverse
            @test cur == a.step
            @test a.target == a.step + 1
            @test a.slot == 0
            push!(reversed, a.step)
            cur = a.step
        else
            error("Unexpected action kind $(a.kind)")
        end
    end
    @test reversed == collect((plan.steps - 1):-1:0)
    @test fwd == plan.forward_steps
    @test writes == plan.writes
    @test reads == plan.reads
    @test max_slot <= plan.checkpoints
    return actions
end

# Independent brute-force dynamic programming solver for the Bellman recurrences of
# Griewank and Walther (2000), Propositions 1 and 2, using zero closed-form formulas.
function dp_optimal(M::Int, S::Int)
    P = zeros(Int, M, S)
    Qsub = ones(Int, M, S) # minimum writes when initial state is saved once (m >= 1)
    for m in 1:M
        P[m, 1] = m * (m - 1) ÷ 2
        Qsub[m, 1] = 1
    end
    for s in 2:S
        P[1, s] = 0
        Qsub[1, s] = 1
        if M >= 2
            # For m = 2, one initial checkpoint suffices with 1 unrecorded forward step (Griewank & Walther 2000, p. 31).
            P[2, s] = 1
            Qsub[2, s] = 1
        end
        for m in 3:M
            best_p = typemax(Int)
            best_q = typemax(Int)
            for k in 1:m-1
                cand_p = k + P[k, s] + P[m - k, s - 1]
                cand_q = Qsub[k, s] + Qsub[m - k, s - 1]
                if cand_p < best_p
                    best_p = cand_p
                    best_q = cand_q
                elseif cand_p == best_p && cand_q < best_q
                    best_q = cand_q
                end
            end
            P[m, s] = best_p
            Qsub[m, s] = best_q
        end
    end
    return P, Qsub
end

# Concrete nonlinear 2-component map u_{k+1} = u_k + h F(u_k) exercising adjoint_action with checkpoint_schedule.
struct AnharmonicStep{T <: AbstractFloat}
    h::T
    ω²::T
    β::T
end

function W.residual(p::AnharmonicStep, u)
    q, v = u
    return (v, -p.ω² * q - p.β * q^3)
end

function W.jacobian_action(p::AnharmonicStep, u, δ)
    q, _ = u
    δq, δv = δ
    return (δv, -(p.ω² + 3 * p.β * q^2) * δq)
end

function W.adjoint_action(p::AnharmonicStep, u, λ)
    q, _ = u
    λq, λv = λ
    return (-(p.ω² + 3 * p.β * q^2) * λv, λq)
end

function step_map(p::AnharmonicStep, u)
    f = residual(p, u)
    return (u[1] + p.h * f[1], u[2] + p.h * f[2])
end

function step_adjoint(p::AnharmonicStep, u, λ)
    a = adjoint_action(p, u, λ)
    return (λ[1] + p.h * a[1], λ[2] + p.h * a[2])
end

@testset "Binomial capacity" begin
    @test binomial_capacity(-1, 5) == 0
    @test binomial_capacity(5, -1) == 0
    @test binomial_capacity(-2, -3) == 0
    # Mixed signed/unsigned negative inputs return 0 in the promoted type without InexactError.
    @test binomial_capacity(-1, UInt64(5)) === UInt64(0)
    @test binomial_capacity(UInt64(5), -1) === UInt64(0)
    @test binomial_capacity(Int8(-1), UInt8(3)) === UInt8(0)
    @test binomial_capacity(UInt128(4), Int128(-2)) === UInt128(0)
    # Bool inputs widen cleanly to Int for type stability.
    @test binomial_capacity(false, false) === 1
    @test binomial_capacity(true, false) === 1
    @test binomial_capacity(true, true) === 2
    @test binomial_capacity(0, 0) == 1
    @test binomial_capacity(0, 7) == 1
    @test binomial_capacity(7, 0) == 1
    @test binomial_capacity(typemax(Int), 0) == 1
    @test binomial_capacity(0, typemax(Int)) == 1
    @test binomial_capacity(3, 2) == 10
    @test binomial_capacity(10, 10) == 184_756
    @test binomial_capacity(Int32(4), Int32(3)) === Int32(35)
    @test binomial_capacity(big(100), big(100)) == binomial(big(200), big(100))

    # Pascal recurrence β(s, t) = β(s - 1, t) + β(s, t - 1)
    for s in 0:12, t in 0:12
        if s > 0 || t > 0
            @test binomial_capacity(s, t) == binomial_capacity(s - 1, t) + binomial_capacity(s, t - 1)
        end
    end

    @test_throws OverflowError binomial_capacity(100, 100)
    @test alloc_bytes(binomial_capacity, 10, 10) == 0
end

@testset "CheckpointingPlan and CheckpointAction invariants" begin
    p10 = CheckpointingPlan(10, 3)
    @test isbitstype(CheckpointingPlan)
    @test !ismutabletype(CheckpointAction)
    @test (p10.steps, p10.checkpoints, p10.repetitions, p10.forward_steps, p10.writes, p10.reads) == (10, 3, 2, 15, 6, 9)
    @test !occursin('\n', sprint(show, p10))
    @test occursin("forward_steps=15", sprint(show, p10))

    # Single-step edge cases need zero checkpoints and zero extra steps.
    for s in (0, 1, 5)
        p1 = CheckpointingPlan(1, s)
        @test (p1.repetitions, p1.forward_steps, p1.writes, p1.reads) == (0, 0, 0, 0)
        acts = verify_schedule(p1)
        @test acts == [CheckpointAction(:reverse, 0, 1, 0)]
    end

    # Generous checkpoints (s >= m - 1): single forward pass, zero recomputation.
    p_full = CheckpointingPlan(10, 25)
    @test (p_full.repetitions, p_full.forward_steps, p_full.writes, p_full.reads) == (1, 9, 9, 9)
    verify_schedule(p_full)

    # Large horizons run in O(log t) with zero heap allocations and no intermediate overflow.
    p_big = CheckpointingPlan(184_756, 10)
    @test p_big.repetitions == 10
    @test p_big.reads == 184_755
    p_huge = CheckpointingPlan(10^15, 25)
    @test p_huge.repetitions > 0 && p_huge.forward_steps > 0
    @test alloc_bytes(CheckpointingPlan, 10_000, 15) == 0

    # Validation errors.
    @test_throws ["steps = 0", "from 1 to"] CheckpointingPlan(0, 3)
    @test_throws ["steps = -2", "from 1 to"] CheckpointingPlan(-2, 3)
    @test_throws ["steps = true", "Bool"] CheckpointingPlan(true, 1)
    @test_throws ["checkpoints = false", "Bool"] CheckpointingPlan(1, false)
    @test_throws ["checkpoints = 0", "from 1 to"] CheckpointingPlan(2, 0)
    @test_throws ["checkpoints = -1", "from 0 to"] CheckpointingPlan(1, -1)
    @test_throws ["exceeds typemax(Int)", "Increase checkpoints"] CheckpointingPlan(10^12, 1)

    # Exact 64-bit boundary plans (s = 1, s = 2, and m = typemax(Int)).
    if Int === Int64
        M = typemax(Int)
        @test CheckpointingPlan(M, M).forward_steps == M - 1
        @test CheckpointingPlan(M, M - 1).forward_steps == M - 1
        @test (p_m2 = CheckpointingPlan(M, M - 2); (p_m2.repetitions, p_m2.forward_steps, p_m2.writes) == (2, M, M - 2))
        @test_throws ["exceeds typemax(Int)"] CheckpointingPlan(M, M - 3)
        @test CheckpointingPlan(2^32, 1).forward_steps == 9_223_372_034_707_292_160
        @test_throws ["exceeds typemax(Int)"] CheckpointingPlan(2^32 + 1, 1)
        @test_throws ["Materializing the schedule", "exceeding typemax(Int)"] checkpoint_schedule(CheckpointingPlan(M, M))
    end
    @test checkpoint_schedule(1, 0) == [CheckpointAction(:reverse, 0, 1, 0)]

    # Large t = 1 and t = 2 schedules run iteratively with zero stack overflow.
    p_large = CheckpointingPlan(100_000, 99_999)
    acts_large = checkpoint_schedule(p_large)
    @test length(acts_large) == 3 * p_large.steps + p_large.writes - 2
    @test count(a -> a.kind === :reverse, acts_large) == 100_000
    @test count(a -> a.kind === :store, acts_large) == p_large.writes
    @test count(a -> a.kind === :restore, acts_large) == p_large.reads
    @test sum(a.target - a.step for a in acts_large if a.kind === :advance) == p_large.forward_steps

    # CheckpointAction validation and display (including typemax(Int) wraparound guard).
    @test_throws ["target == step + 1"] CheckpointAction(:reverse, typemax(Int), 0, 0)
    a_adv = CheckpointAction(:advance, 0, 4, 0)
    a_sto = CheckpointAction(:store, 4, 4, 2)
    a_res = CheckpointAction(:restore, 4, 4, 2)
    a_rev = CheckpointAction(:reverse, 9, 10, 0)
    for a in (a_adv, a_sto, a_res, a_rev)
        @test !occursin('\n', sprint(show, a))
    end
    @test_throws ["kind = :jump", ":advance"] CheckpointAction(:jump, 0, 1, 0)
    @test_throws ["target > step"] CheckpointAction(:advance, 3, 3, 0)
    @test_throws ["slot = 0"] CheckpointAction(:advance, 0, 3, 1)
    @test_throws ["target == step + 1"] CheckpointAction(:reverse, 3, 5, 0)
    @test_throws ["slot = 0"] CheckpointAction(:reverse, 3, 4, 1)
    @test_throws ["target == step"] CheckpointAction(:store, 3, 4, 1)
    @test_throws ["positive 1-based slot"] CheckpointAction(:store, 3, 3, 0)
    @test_throws ["positive 1-based slot"] CheckpointAction(:restore, 3, 3, 0)
end

@testset "Exhaustive dynamic-programming optimality and schedule simulation" begin
    P_dp, Qsub_dp = dp_optimal(80, 10)
    for m in 1:80, s in 1:10
        plan = CheckpointingPlan(m, s)
        @test plan.forward_steps == P_dp[m, s]
        expected_writes = m == 1 ? 0 : Qsub_dp[m, s]
        @test plan.writes == expected_writes
        @test plan.reads == m - 1
        # Simulate every schedule for m <= 50 and s <= 10.
        if m <= 50
            verify_schedule(plan)
        end
    end

    # Larger realistic simulation horizons.
    for (m, s) in ((128, 4), (500, 6), (1000, 8))
        verify_schedule(CheckpointingPlan(m, s))
    end
end

@testset "Exact checkpointed reverse-mode adjoint gradient" begin
    for T in (Float64, BigFloat)
        p = AnharmonicStep(T(1)/20, T(7)/5, T(3)/4)
        u0 = (T(4)/5, -T(3)/10)
        target = (T(1)/2, T(1)/4)
        m, s = 37, 4
        actions = checkpoint_schedule(m, s)

        # Full-storage reference trajectory and uncheckpointed reverse sweep.
        traj = Vector{Tuple{T, T}}(undef, m + 1)
        traj[1] = u0
        for k in 1:m
            traj[k + 1] = step_map(p, traj[k])
        end
        u_end = traj[m + 1]
        λ_ref = (u_end[1] - target[1], u_end[2] - target[2])
        for k in m:-1:1
            λ_ref = step_adjoint(p, traj[k], λ_ref)
        end

        # Checkpointed reverse sweep using only s = 4 storage slots.
        slots = Vector{Tuple{T, T}}(undef, s)
        u = u0
        λ = (zero(T), zero(T))
        first_reverse = true
        for a in actions
            if a.kind === :advance
                for _ in a.step:(a.target - 1)
                    u = step_map(p, u)
                end
            elseif a.kind === :store
                slots[a.slot] = u
            elseif a.kind === :restore
                u = slots[a.slot]
            elseif a.kind === :reverse
                u_next = step_map(p, u)
                if first_reverse
                    λ = (u_next[1] - target[1], u_next[2] - target[2])
                    first_reverse = false
                end
                λ = step_adjoint(p, u, λ)
            end
        end

        # Bit-for-bit identical to full-trajectory reverse mode!
        @test λ == λ_ref

        # Also compare against central finite differences of J(u_0) = 1/2 ||u_m - target||².
        function objective(z0)
            z = z0
            for _ in 1:m
                z = step_map(p, z)
            end
            return ((z[1] - target[1])^2 + (z[2] - target[2])^2) / 2
        end
        ε = T === Float64 ? T(1e-7) : T(1e-25)
        g1 = (objective((u0[1] + ε, u0[2])) - objective((u0[1] - ε, u0[2]))) / (2ε)
        g2 = (objective((u0[1], u0[2] + ε)) - objective((u0[1], u0[2] - ε))) / (2ε)
        fd_tol = T === Float64 ? T(1e-8) : T(1e-35)
        @test isapprox(λ[1], g1; atol = fd_tol, rtol = fd_tol)
        @test isapprox(λ[2], g2; atol = fd_tol, rtol = fd_tol)
    end
end

end
