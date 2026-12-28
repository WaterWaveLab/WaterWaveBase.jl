# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBase, Printf
import WaterWaveBase as W

struct WaveChain
    dt::Float64
    beta::Float64
end
W.symmetries(::WaveChain) = (TimeReversal(),)
W.apply_symmetry(::WaveChain, ::TimeReversal, z) = (z[1], -z[2])
W.residual(p::WaveChain, z) = (z[2], -z[1] - p.beta * z[1]^3)
W.jacobian_action(p::WaveChain, z, dz) =
    (dz[2], -(1 + 3 * p.beta * z[1]^2) * dz[1])
W.adjoint_action(p::WaveChain, z, w) =
    (-(1 + 3 * p.beta * z[1]^2) * w[2], w[1])
function W.taylor_jet(p::WaveChain, z, dz, order)
    terms = (residual(p, z), jacobian_action(p, z, dz),
             (0.0, -3 * p.beta * z[1] * dz[1]^2), (0.0, -p.beta * dz[1]^3))
    ntuple(k -> k <= 4 ? terms[k] : (0.0, 0.0), order + 1)
end

function adjoint_gradient(p, z0, target, plan)
    fwd(z) = z .+ p.dt .* residual(p, z)
    adj(z, w) = w .+ p.dt .* adjoint_action(p, z, w)
    slots = Vector{typeof(z0)}(undef, plan.checkpoints)
    cur, w, first = z0, (0.0, 0.0), true
    for act in checkpoint_schedule(plan)
        if act.kind === :advance
            for _ in act.step:(act.target - 1); cur = fwd(cur); end
        elseif act.kind === :store
            slots[act.slot] = cur
        elseif act.kind === :restore
            cur = slots[act.slot]
        else
            nxt = fwd(cur)
            first && ((w, first) = (nxt .- target, false))
            w = adj(cur, w)
        end
    end
    return w
end

chain, z0 = WaveChain(0.05, 0.75), (0.8, -0.3)
rev = only(symmetries(chain))
@assert is_reversing(rev) && residual(chain, apply_symmetry(chain, rev, z0)) ==
        .-apply_symmetry(chain, rev, residual(chain, z0))
plan = CheckpointingPlan(32, 4)
grad = adjoint_gradient(chain, z0, (0.5, 0.25), plan)
jet = taylor_jet(chain, z0, (0.2, -0.1), 3)
@printf("plan: %d steps, %d slots, %d forward, %d writes\n",
        plan.steps, plan.checkpoints, plan.forward_steps, plan.writes)
@printf("gradient: (%.6f, %.6f)   cubic term: %.6f\n",
        grad[1], grad[2], 6 * jet[4][2])
